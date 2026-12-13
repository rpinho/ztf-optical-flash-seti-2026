"""Swarm >=2,000 synthetic repeating optical beacon injections + >=2,000 null controls BEFORE unblinding."""

from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from src.detector_c_veto import PALOMAR_GEO_DEC_DEG, sun_ra_dec_deg
from src.models import AlertEpoch, ExternalCatalogInfo, TransientLocus
from src.pipeline import PipelineResult, score_locus


def _generate_ztf_cadence(rng: np.random.Generator, n_epochs: int = 35, mjd_start: float = 60000.0, baseline: float = 180.0) -> np.ndarray:
    """Generate realistic irregular ZTF-like night cadence with weather gaps and occasional intra-night visits."""
    n_nights = max(8, int(n_epochs * 0.72))
    night_offsets = np.sort(rng.uniform(0.0, baseline, size=n_nights))
    # Quantize to night + Palomar dark-time fractional MJD (0.15 to 0.50 UTC)
    mjds: List[float] = []
    for off in night_offsets:
        day = math.floor(mjd_start + off)
        frac = float(rng.uniform(0.15, 0.48))
        mjds.append(day + frac)
        # 35% chance of second visit same night (15 min to 3 hr later)
        if rng.random() < 0.35 and len(mjds) < n_epochs:
            mjds.append(day + frac + float(rng.uniform(0.01, 0.12)))
    while len(mjds) < n_epochs:
        day = math.floor(mjd_start + float(rng.uniform(0.0, baseline)))
        mjds.append(day + float(rng.uniform(0.15, 0.48)))
    arr = np.sort(np.array(mjds[:n_epochs], dtype=float))
    # Ensure strictly increasing
    for i in range(1, len(arr)):
        if arr[i] <= arr[i - 1] + 1e-4:
            arr[i] = arr[i - 1] + 0.002
    return arr


def _random_non_geo_sky(rng: np.random.Generator) -> Tuple[float, float]:
    """Sample a random ZTF-visible sky coordinate (dec > -28 deg) outside the Palomar GEO core belt."""
    while True:
        ra = float(rng.uniform(0.0, 360.0))
        # Uniform in sin(dec) between -28 deg and +75 deg
        u = float(rng.uniform(math.sin(math.radians(-28.0)), math.sin(math.radians(75.0))))
        dec = math.degrees(math.asin(u))
        if abs(dec - PALOMAR_GEO_DEC_DEG) > 3.0:
            return ra, dec


def make_injection_beacon(idx: int, rng: np.random.Generator) -> TransientLocus:
    """Synthesize a repeating sharp optical beacon (periodic or aperiodic) with realistic ZTF noise."""
    ra, dec = _random_non_geo_sky(rng)
    baseline = float(rng.uniform(40.0, 300.0))
    n_epochs = int(rng.integers(24, 55))
    mjds = _generate_ztf_cadence(rng, n_epochs=n_epochs, mjd_start=float(rng.uniform(60000.0, 60250.0)), baseline=baseline)

    # Duty cycle 1% to 20%
    duty_cycle = float(rng.uniform(0.01, 0.20))
    peak_mag_base = float(rng.uniform(15.2, 19.3))
    periodic = rng.random() < 0.55

    if periodic:
        # Non-aliased period in [0.35, 45.0] days
        while True:
            period = float(10.0 ** rng.uniform(math.log10(0.35), math.log10(45.0)))
            if abs(period - 1.0) > 0.05 and abs(period - 0.5) > 0.03 and abs(period - 29.53) > 1.5:
                break
        phase0 = float(rng.uniform(0.0, 1.0))
        phases = ((mjds - mjds[0]) / period + phase0) % 1.0
        # Sharp pulse active window = min(duty_cycle, 0.15)
        active_mask = phases < min(duty_cycle, 0.12)
        # Ensure at least 3-6 active epochs in the detectable beacon test bed
        if np.sum(active_mask) < 3:
            # Plant 3 to 6 distinct night flashes at period-compatible or random distinct nights
            distinct_nights = np.unique(np.floor(mjds))
            n_pick = min(len(distinct_nights), int(rng.integers(3, 7)))
            picked_nights = rng.choice(distinct_nights, size=n_pick, replace=False)
            active_mask = np.zeros(len(mjds), dtype=bool)
            for pn in picked_nights:
                cands = np.where(np.floor(mjds) == pn)[0]
                active_mask[cands[0]] = True
    else:
        # Aperiodic Poisson-like repeating unresolved flashes (single-exposure bursts)
        distinct_nights = np.unique(np.floor(mjds))
        n_flashes = max(3, min(int(round(len(distinct_nights) * duty_cycle)), 9))
        n_flashes = min(n_flashes, len(distinct_nights) - 2)
        picked_nights = rng.choice(distinct_nights, size=max(3, n_flashes), replace=False)
        active_mask = np.zeros(len(mjds), dtype=bool)
        for pn in picked_nights:
            cands = np.where(np.floor(mjds) == pn)[0]
            active_mask[cands[0]] = True

    # Ensure detections are not accidentally all in anti-solar GEO corridor
    epochs: List[AlertEpoch] = []
    cos_dec = max(0.1, math.cos(math.radians(dec)))
    for mjd, is_on in zip(mjds, active_mask):
        maglim = float(rng.normal(20.4, 0.35))
        maglim = max(19.4, min(21.5, maglim))
        pb = "g" if rng.random() < 0.45 else "R"
        if is_on:
            # Sharp optical flash (neutral/blue laser or broadband pulse, g-R in [-0.4, 0.4])
            band_off = float(rng.uniform(-0.25, 0.25)) if pb == "g" else 0.0
            mag = peak_mag_base + float(rng.normal(0.0, 0.35)) + band_off
            if mag < maglim - 0.3:
                dra = float(rng.normal(0.0, 0.14)) / (3600.0 * cos_dec)
                ddec = float(rng.normal(0.0, 0.14)) / 3600.0
                epochs.append(
                    AlertEpoch(
                        mjd=float(mjd),
                        ra=(ra + dra) % 360.0,
                        dec=dec + ddec,
                        is_detection=True,
                        mag=mag,
                        magerr=float(rng.uniform(0.02, 0.12)),
                        maglim=maglim,
                        passband=pb,
                        rb=float(rng.uniform(0.82, 0.99)),
                        drb=float(rng.uniform(0.90, 0.999)),
                        fwhm=float(rng.normal(2.1, 0.35)),
                        elong=float(rng.uniform(1.01, 1.25)),
                        isdiffpos="t",
                    )
                )
            else:
                epochs.append(AlertEpoch(mjd=float(mjd), ra=ra, dec=dec, is_detection=False, maglim=maglim, passband=pb))
        else:
            epochs.append(AlertEpoch(mjd=float(mjd), ra=ra, dec=dec, is_detection=False, maglim=maglim, passband=pb))

    # 70% true orphan, 30% solar-type non-M-dwarf host star
    if rng.random() < 0.70:
        cat = ExternalCatalogInfo()
    else:
        cat = ExternalCatalogInfo(
            gaia_match_sep_arcsec=float(rng.uniform(0.1, 0.8)),
            gaia_g_mag=float(rng.uniform(15.5, 19.5)),
            gaia_bp_rp=float(rng.uniform(0.6, 1.3)),
            gaia_pm_mas_yr=float(rng.uniform(0.5, 5.0)),
            gaia_abs_g=float(rng.uniform(3.5, 6.0)),
            ps1_match_sep_arcsec=float(rng.uniform(0.1, 0.8)),
            ps1_r_minus_i=float(rng.uniform(0.1, 0.35)),
            ps1_sgscore=0.95,
        )

    return TransientLocus(
        locus_id=f"INJ_{idx:05d}",
        ra=ra,
        dec=dec,
        epochs=epochs,
        catalog=cat,
        source_tag="injection",
        metadata={"periodic": periodic, "duty_cycle": duty_cycle, "peak_mag_base": peak_mag_base},
    )


def make_null_persistent_scrambled(idx: int, rng: np.random.Generator) -> TransientLocus:
    """Null 1: Time-scrambled / persistent variable star (sinusoidal or red-noise variable)."""
    ra, dec = _random_non_geo_sky(rng)
    mjds = _generate_ztf_cadence(rng, n_epochs=int(rng.integers(20, 45)), baseline=float(rng.uniform(60.0, 250.0)))
    base_mag = float(rng.uniform(17.0, 19.6))
    amp = float(rng.uniform(0.3, 1.0))
    period = float(rng.uniform(1.5, 60.0))
    phase = float(rng.uniform(0.0, 2.0 * math.pi))
    mags = base_mag + amp * np.sin(2.0 * np.pi * (mjds - mjds[0]) / period + phase) + rng.normal(0.0, 0.1, len(mjds))
    # Time-scramble magnitudes across epochs
    rng.shuffle(mags)

    epochs: List[AlertEpoch] = []
    cos_dec = max(0.1, math.cos(math.radians(dec)))
    for mjd, mag in zip(mjds, mags):
        maglim = float(rng.normal(20.3, 0.35))
        pb = "g" if rng.random() < 0.5 else "R"
        if mag < maglim - 0.1:
            epochs.append(
                AlertEpoch(
                    mjd=float(mjd),
                    ra=(ra + float(rng.normal(0.0, 0.15)) / (3600.0 * cos_dec)) % 360.0,
                    dec=dec + float(rng.normal(0.0, 0.15)) / 3600.0,
                    is_detection=True,
                    mag=float(mag),
                    magerr=0.05,
                    maglim=maglim,
                    passband=pb,
                    rb=0.92,
                    drb=0.98,
                    fwhm=2.1,
                    elong=1.08,
                    isdiffpos="t",
                )
            )
        else:
            epochs.append(AlertEpoch(mjd=float(mjd), ra=ra, dec=dec, is_detection=False, maglim=maglim, passband=pb))

    return TransientLocus(
        locus_id=f"NULL_PERS_{idx:05d}",
        ra=ra,
        dec=dec,
        epochs=epochs,
        catalog=ExternalCatalogInfo(gaia_match_sep_arcsec=0.3, gaia_g_mag=base_mag, gaia_bp_rp=1.1, gaia_pm_mas_yr=3.0),
        source_tag="null_persistent_scrambled",
    )


def make_null_mdwarf_fred(idx: int, rng: np.random.Generator) -> TransientLocus:
    """Null 2: M-dwarf FRED flare star (red host + red/FRED asymmetric flare tails)."""
    ra, dec = _random_non_geo_sky(rng)
    mjds = _generate_ztf_cadence(rng, n_epochs=int(rng.integers(25, 45)), baseline=float(rng.uniform(60.0, 220.0)))
    # Pick 3-5 flare nights with intra-night exponential decay tail
    distinct_nights = np.unique(np.floor(mjds))
    n_flares = min(len(distinct_nights) - 2, int(rng.integers(3, 6)))
    flare_nights = rng.choice(distinct_nights, size=max(3, n_flares), replace=False)

    epochs: List[AlertEpoch] = []
    cos_dec = max(0.1, math.cos(math.radians(dec)))
    flare_night_set = set(int(x) for x in flare_nights)

    for mjd in mjds:
        maglim = float(rng.normal(20.4, 0.3))
        day = int(math.floor(mjd))
        pb = "g" if rng.random() < 0.5 else "R"
        if day in flare_night_set:
            # Peak + exponential tail detection 0.08-0.18 days later
            peak_r = float(rng.uniform(16.5, 18.5))
            mag_peak = peak_r + (float(rng.uniform(0.9, 1.4)) if pb == "g" else 0.0)
            epochs.append(
                AlertEpoch(
                    mjd=float(mjd),
                    ra=(ra + float(rng.normal(0.0, 0.14)) / (3600.0 * cos_dec)) % 360.0,
                    dec=dec + float(rng.normal(0.0, 0.14)) / 3600.0,
                    is_detection=True,
                    mag=mag_peak,
                    magerr=0.05,
                    maglim=maglim,
                    passband=pb,
                    rb=0.92,
                    drb=0.97,
                    fwhm=2.0,
                    elong=1.08,
                    isdiffpos="t",
                )
            )
            # Add exponential decay tail point on same night
            dt_tail = float(rng.uniform(0.07, 0.18))
            epochs.append(
                AlertEpoch(
                    mjd=float(mjd + dt_tail),
                    ra=(ra + float(rng.normal(0.0, 0.14)) / (3600.0 * cos_dec)) % 360.0,
                    dec=dec + float(rng.normal(0.0, 0.14)) / 3600.0,
                    is_detection=True,
                    mag=mag_peak + float(rng.uniform(0.6, 1.3)),
                    magerr=0.08,
                    maglim=maglim,
                    passband=pb,
                    rb=0.88,
                    drb=0.94,
                    fwhm=2.1,
                    elong=1.10,
                    isdiffpos="t",
                )
            )
            flare_night_set.remove(day)
        else:
            epochs.append(AlertEpoch(mjd=float(mjd), ra=ra, dec=dec, is_detection=False, maglim=maglim, passband=pb))

    cat = ExternalCatalogInfo(
        gaia_match_sep_arcsec=float(rng.uniform(0.05, 0.6)),
        gaia_g_mag=float(rng.uniform(16.0, 20.0)),
        gaia_bp_rp=float(rng.uniform(2.0, 3.4)),
        gaia_pm_mas_yr=float(rng.uniform(12.0, 120.0)),
        gaia_abs_g=float(rng.uniform(9.0, 13.5)),
        ps1_match_sep_arcsec=float(rng.uniform(0.05, 0.6)),
        ps1_r_minus_i=float(rng.uniform(0.8, 1.8)),
        ps1_sgscore=0.98,
    )
    return TransientLocus(locus_id=f"NULL_MDW_{idx:05d}", ra=ra, dec=dec, epochs=epochs, catalog=cat, source_tag="null_mdwarf_fred")


def make_null_cv_outburst(idx: int, rng: np.random.Generator) -> TransientLocus:
    """Null 3: Cataclysmic Variable / Dwarf Nova (multi-day outburst plateaus of 2-10 days)."""
    ra, dec = _random_non_geo_sky(rng)
    mjds = _generate_ztf_cadence(rng, n_epochs=int(rng.integers(30, 50)), baseline=180.0)
    # 2 outbursts each lasting 3-8 days
    t0 = mjds[0]
    outburst_starts = [t0 + float(rng.uniform(15.0, 60.0)), t0 + float(rng.uniform(95.0, 145.0))]
    outburst_durs = [float(rng.uniform(3.0, 8.0)), float(rng.uniform(3.0, 8.0))]
    # Ensure at least 2 epochs fall inside each outburst
    extra_mjds: List[float] = []
    for s, dur in zip(outburst_starts, outburst_durs):
        extra_mjds.extend([s + 0.2, s + 1.2, s + min(2.4, dur - 0.3)])
    mjds = np.sort(np.concatenate([mjds, np.array(extra_mjds)]))

    epochs: List[AlertEpoch] = []
    cos_dec = max(0.1, math.cos(math.radians(dec)))
    for mjd in mjds:
        maglim = float(rng.normal(20.4, 0.3))
        pb = "g" if rng.random() < 0.5 else "R"
        in_ob = False
        mag = 22.0
        for s, dur in zip(outburst_starts, outburst_durs):
            if s <= mjd <= s + dur:
                in_ob = True
                mag = float(rng.uniform(16.0, 17.5)) + 0.35 * (mjd - s)
                break
        if in_ob and mag < maglim - 0.3:
            epochs.append(
                AlertEpoch(
                    mjd=float(mjd),
                    ra=(ra + float(rng.normal(0.0, 0.14)) / (3600.0 * cos_dec)) % 360.0,
                    dec=dec + float(rng.normal(0.0, 0.14)) / 3600.0,
                    is_detection=True,
                    mag=mag,
                    magerr=0.04,
                    maglim=maglim,
                    passband=pb,
                    rb=0.95,
                    drb=0.99,
                    fwhm=2.0,
                    elong=1.06,
                    isdiffpos="t",
                )
            )
        else:
            epochs.append(AlertEpoch(mjd=float(mjd), ra=ra, dec=dec, is_detection=False, maglim=maglim, passband=pb))

    cat = ExternalCatalogInfo(
        ps1_match_sep_arcsec=0.3,
        ps1_r_minus_i=0.1,
        ps1_sgscore=0.92,
    )
    return TransientLocus(locus_id=f"NULL_CV_{idx:05d}", ra=ra, dec=dec, epochs=epochs, catalog=cat, source_tag="null_cv_outburst")


def make_null_asteroid(idx: int, rng: np.random.Generator) -> TransientLocus:
    """Null 4: Moving solar-system asteroid (sky motion 2-40 arcsec/hr + MPC match)."""
    ra = float(rng.uniform(0.0, 360.0))
    dec = float(rng.uniform(-20.0, 25.0))
    t0 = float(rng.uniform(60000.0, 60300.0))
    # 3-5 detections across 1-3 nights moving linearly
    n_det = int(rng.integers(3, 6))
    dt_hrs = np.sort(rng.uniform(0.0, 3.0, size=n_det))
    mjds_det = t0 + dt_hrs / 24.0
    speed_arcsec_hr = float(rng.uniform(2.0, 35.0))
    angle = float(rng.uniform(0.0, 2.0 * math.pi))
    cos_dec = max(0.2, math.cos(math.radians(dec)))
    has_mpc = rng.random() < 0.75

    epochs: List[AlertEpoch] = []
    for k, mjd in enumerate(mjds_det):
        dt_h = (mjd - t0) * 24.0
        dra = (speed_arcsec_hr * dt_h * math.cos(angle)) / (3600.0 * cos_dec)
        ddec = (speed_arcsec_hr * dt_h * math.sin(angle)) / 3600.0
        epochs.append(
            AlertEpoch(
                mjd=float(mjd),
                ra=(ra + dra) % 360.0,
                dec=dec + ddec,
                is_detection=True,
                mag=float(rng.uniform(17.5, 19.5)),
                magerr=0.06,
                maglim=20.4,
                passband="R",
                rb=0.90,
                drb=0.98,
                fwhm=2.1,
                elong=1.15,
                isdiffpos="t",
                ssnamenr=str(100000 + idx) if has_mpc else None,
                ssdistnr=float(rng.uniform(0.5, 6.0)) if has_mpc else None,
            )
        )
    # Add non-detections on other nights at the nominal position
    for off in rng.uniform(2.0, 40.0, size=10):
        epochs.append(AlertEpoch(mjd=float(t0 + off), ra=ra, dec=dec, is_detection=False, maglim=20.4, passband="R"))

    return TransientLocus(locus_id=f"NULL_AST_{idx:05d}", ra=ra, dec=dec, epochs=epochs, catalog=ExternalCatalogInfo(), source_tag="null_asteroid")


def make_null_geo_bogus(idx: int, rng: np.random.Generator) -> TransientLocus:
    """Null 5: Half GEO/GSO satellite glints, half cosmic-ray / optical ghost / bogus artifacts."""
    if idx % 2 == 0:
        # GEO / inclined-GSO satellite glint
        t0 = float(rng.uniform(60000.0, 60300.0))
        mjds = _generate_ztf_cadence(rng, n_epochs=28, mjd_start=t0, baseline=20.0)
        s_ra, s_dec = sun_ra_dec_deg(float(np.median(mjds)))
        if rng.random() < 0.6:
            # Core GEO belt from Palomar
            dec = PALOMAR_GEO_DEC_DEG + float(rng.uniform(-2.0, 2.0))
            ra = float(rng.uniform(0.0, 360.0))
        else:
            # Inclined GSO glint near anti-solar point
            ra = (s_ra + 180.0 + float(rng.uniform(-12.0, 12.0))) % 360.0
            dec = max(-18.0, min(8.0, -s_dec + float(rng.uniform(-6.0, 6.0))))
            # Clamp within 14 deg of Palomar GEO dec
            dec = PALOMAR_GEO_DEC_DEG + max(-13.0, min(13.0, dec - PALOMAR_GEO_DEC_DEG))

        distinct_nights = np.unique(np.floor(mjds))
        picked = set(int(x) for x in rng.choice(distinct_nights, size=min(4, len(distinct_nights)), replace=False))
        epochs: List[AlertEpoch] = []
        cos_dec = max(0.2, math.cos(math.radians(dec)))
        for mjd in mjds:
            day = int(math.floor(mjd))
            if day in picked:
                epochs.append(
                    AlertEpoch(
                        mjd=float(mjd),
                        ra=(ra + float(rng.normal(0.0, 0.25)) / (3600.0 * cos_dec)) % 360.0,
                        dec=dec + float(rng.normal(0.0, 0.25)) / 3600.0,
                        is_detection=True,
                        mag=float(rng.uniform(15.5, 18.5)),
                        magerr=0.05,
                        maglim=20.4,
                        passband="R",
                        rb=0.85,
                        drb=0.92,
                        fwhm=2.2,
                        elong=float(rng.uniform(1.1, 1.9)),
                        isdiffpos="t",
                    )
                )
                picked.remove(day)
            else:
                epochs.append(AlertEpoch(mjd=float(mjd), ra=ra, dec=dec, is_detection=False, maglim=20.4, passband="R"))
        return TransientLocus(locus_id=f"NULL_GEO_{idx:05d}", ra=ra, dec=dec, epochs=epochs, catalog=ExternalCatalogInfo(), source_tag="null_geo_bogus")
    else:
        # Cosmic ray / bad subtraction / bright-star optical ghost
        ra, dec = _random_non_geo_sky(rng)
        mjds = _generate_ztf_cadence(rng, n_epochs=26, baseline=120.0)
        distinct_nights = np.unique(np.floor(mjds))
        picked = set(int(x) for x in rng.choice(distinct_nights, size=min(4, len(distinct_nights)), replace=False))
        is_ghost = rng.random() < 0.45
        epochs = []
        cos_dec = max(0.2, math.cos(math.radians(dec)))
        for mjd in mjds:
            day = int(math.floor(mjd))
            if day in picked:
                epochs.append(
                    AlertEpoch(
                        mjd=float(mjd),
                        ra=(ra + float(rng.normal(0.0, 0.2)) / (3600.0 * cos_dec)) % 360.0,
                        dec=dec + float(rng.normal(0.0, 0.2)) / 3600.0,
                        is_detection=True,
                        mag=float(rng.uniform(16.0, 19.0)),
                        magerr=0.09,
                        maglim=20.4,
                        passband="R",
                        rb=float(rng.uniform(0.2, 0.6)) if not is_ghost else 0.85,
                        drb=float(rng.uniform(0.05, 0.65)) if not is_ghost else 0.90,
                        fwhm=float(rng.uniform(0.5, 0.75)) if not is_ghost else 2.4,
                        elong=float(rng.uniform(1.6, 3.0)) if not is_ghost else 1.2,
                        isdiffpos="f" if (not is_ghost and rng.random() < 0.4) else "t",
                    )
                )
                picked.remove(day)
            else:
                epochs.append(AlertEpoch(mjd=float(mjd), ra=ra, dec=dec, is_detection=False, maglim=20.4, passband="R"))
        cat = (
            ExternalCatalogInfo(bright_star_within_30arcsec=True, bright_star_min_g=float(rng.uniform(8.5, 11.8)), bright_star_min_sep_arcsec=float(rng.uniform(5.0, 25.0)))
            if is_ghost
            else ExternalCatalogInfo()
        )
        return TransientLocus(locus_id=f"NULL_BOG_{idx:05d}", ra=ra, dec=dec, epochs=epochs, catalog=cat, source_tag="null_geo_bogus")


def run_control_swarm(
    n_injections: int = 2500,
    n_per_null: int = 500,
    seed: int = 20261213,
    output_path: str = "results/control_metrics.json",
) -> Dict:
    """Run full pre-unblinding injection + null-control swarm and evaluate FREEZE.md gates."""
    rng = np.random.default_rng(seed)

    # 1. Injections
    inj_results: List[Tuple[TransientLocus, PipelineResult]] = []
    for i in range(n_injections):
        loc = make_injection_beacon(i, rng)
        inj_results.append((loc, score_locus(loc)))

    # 2. Null families (5 * n_per_null = 2,500 nulls)
    null_builders = [
        ("null_persistent_scrambled", make_null_persistent_scrambled),
        ("null_mdwarf_fred", make_null_mdwarf_fred),
        ("null_cv_outburst", make_null_cv_outburst),
        ("null_asteroid", make_null_asteroid),
        ("null_geo_bogus", make_null_geo_bogus),
    ]
    null_results: Dict[str, List[PipelineResult]] = {}
    for name, fn in null_builders:
        null_results[name] = [score_locus(fn(i, rng)) for i in range(n_per_null)]

    # Compute injection metrics
    detectable_inj = [
        r for loc, r in inj_results
        if r.det_a.n_det >= 3 and r.det_a.n_nights >= 3
        and min((d.mag for d in loc.detections if d.mag is not None), default=99.0) <= 19.5
    ]
    high_snr_inj = [
        r for loc, r in inj_results
        if r.det_a.n_det >= 4 and r.det_a.n_nights >= 3
        and min((d.mag for d in loc.detections if d.mag is not None), default=99.0) <= 18.5
    ]

    def _rates(res_list: List[PipelineResult]) -> Dict[str, float]:
        n = max(1, len(res_list))
        return {
            "n": len(res_list),
            "A_only": sum(r.det_a.pass_a for r in res_list) / n,
            "B_only": sum(r.det_b.pass_b for r in res_list) / n,
            "C_only": sum(r.det_c.pass_c for r in res_list) / n,
            "A_and_B": sum(r.pass_ab for r in res_list) / n,
            "A_and_C": sum(r.pass_ac for r in res_list) / n,
            "B_and_C": sum(r.pass_bc for r in res_list) / n,
            "A_B_C": sum(r.pass_all for r in res_list) / n,
        }

    all_nulls = [r for lst in null_results.values() for r in lst]

    summary = {
        "seed": seed,
        "n_injections_total": n_injections,
        "n_nulls_total": len(all_nulls),
        "injections_all": _rates([r for _, r in inj_results]),
        "injections_detectable": _rates(detectable_inj),
        "injections_high_snr": _rates(high_snr_inj),
        "nulls_combined": _rates(all_nulls),
        "nulls_by_family": {name: _rates(lst) for name, lst in null_results.items()},
    }

    # Evaluate FREEZE.md mandatory gates
    gates = {
        "gate1_detectable_tpr_ge_0.80": summary["injections_detectable"]["A_B_C"] >= 0.80,
        "gate1_high_snr_tpr_ge_0.90": summary["injections_high_snr"]["A_B_C"] >= 0.90,
        "gate2_combined_null_fpr_le_0.01": summary["nulls_combined"]["A_B_C"] <= 0.01,
        "gate2_persistent_fpr_le_0.01": summary["nulls_by_family"]["null_persistent_scrambled"]["A_B_C"] <= 0.01,
        "gate2_mdwarf_fpr_le_0.005": summary["nulls_by_family"]["null_mdwarf_fred"]["A_B_C"] <= 0.005,
        "gate2_cv_fpr_le_0.005": summary["nulls_by_family"]["null_cv_outburst"]["A_B_C"] <= 0.005,
        "gate2_asteroid_fpr_le_0.005": summary["nulls_by_family"]["null_asteroid"]["A_B_C"] <= 0.005,
        "gate2_geo_bogus_fpr_le_0.005": summary["nulls_by_family"]["null_geo_bogus"]["A_B_C"] <= 0.005,
    }
    summary["gates"] = gates
    summary["all_gates_passed"] = all(gates.values())

    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    return summary


if __name__ == "__main__":
    out = run_control_swarm()
    print(json.dumps(out, indent=2))
    if not out["all_gates_passed"]:
        print("ERROR: Pre-unblinding control gates FAILED!", file=sys.stderr)
        sys.exit(1)
