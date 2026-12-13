"""Detector A: Spatial-clustering + repeating-epoch Poisson/intermittency & periodicity scorer."""

from __future__ import annotations

import math
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.signal import lombscargle
from scipy.stats import norm

from src.models import AlertEpoch, TransientLocus

SIDEREAL_DAY = 0.9972695663
LUNAR_SYNODIC_MONTH = 29.530588


@dataclass
class DetectorAResult:
    pass_a: bool
    score_a: float
    n_det: int
    n_ul: int
    n_nights: int
    baseline_days: float
    sigma_pos_arcsec: float
    max_intranight_speed_arcsec_hr: float
    multiday_speed_arcsec_day: float
    n_interleaved_ul: int
    duty_cycle: float
    delta_mag_contrast: float
    runs_z: float
    runs_p_value: float
    best_period_days: Optional[float]
    period_power: float
    is_alias_period: bool
    fail_reasons: List[str]

    def to_dict(self) -> Dict:
        return asdict(self)


def _tangent_offsets_arcsec(ras: np.ndarray, decs: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Compute local tangent-plane (dRA*cos(dec), dDec) offsets in arcsec with RA wraparound handling."""
    # Circular mean for RA
    ra_rad = np.deg2rad(ras)
    dec_rad = np.deg2rad(decs)
    mean_ra = math.atan2(float(np.mean(np.sin(ra_rad))), float(np.mean(np.cos(ra_rad))))
    mean_dec = float(np.mean(dec_rad))
    dra = np.arctan2(np.sin(ra_rad - mean_ra), np.cos(ra_rad - mean_ra))
    dx_arcsec = np.rad2deg(dra) * math.cos(mean_dec) * 3600.0
    dy_arcsec = np.rad2deg(dec_rad - mean_dec) * 3600.0
    return dx_arcsec, dy_arcsec


def _compute_sky_motion(dets: List[AlertEpoch]) -> Tuple[float, float, float]:
    """Return (sigma_pos_arcsec, max_intranight_speed_arcsec_hr, multiday_speed_arcsec_day)."""
    if len(dets) < 2:
        return 0.0, 0.0, 0.0
    ras = np.array([d.ra for d in dets], dtype=float)
    decs = np.array([d.dec for d in dets], dtype=float)
    mjds = np.array([d.mjd for d in dets], dtype=float)
    dx, dy = _tangent_offsets_arcsec(ras, decs)
    r = np.hypot(dx, dy)
    sigma_pos = float(np.sqrt(np.mean(r**2)))

    # Intra-night motion (pairs within 0.5 day with statistically significant displacement > 0.9 arcsec)
    max_intra = 0.0
    n = len(dets)
    for i in range(n):
        for j in range(i + 1, n):
            dt_days = abs(mjds[j] - mjds[i])
            if 0.0005 <= dt_days <= 0.5:
                sep = math.hypot(dx[j] - dx[i], dy[j] - dy[i])
                if sep > 0.9:
                    speed_hr = sep / (dt_days * 24.0)
                    if speed_hr > max_intra:
                        max_intra = speed_hr

    # Multi-day linear drift via OLS on dx(t), dy(t)
    dt_span = float(mjds[-1] - mjds[0])
    if dt_span >= 1.0 and n >= 3:
        t0 = mjds - np.mean(mjds)
        denom = float(np.sum(t0**2))
        if denom > 0:
            vx = float(np.sum(t0 * dx) / denom)
            vy = float(np.sum(t0 * dy) / denom)
            multiday_speed = math.hypot(vx, vy)
        else:
            multiday_speed = 0.0
    else:
        multiday_speed = 0.0

    return sigma_pos, max_intra, multiday_speed


def _wald_wolfowitz_runs(binary_seq: List[int]) -> Tuple[float, float]:
    """Wald-Wolfowitz runs test on detection(1)/non-detection(0) sequence.

    A single contiguous outburst produces very few runs (z << 0).
    Intermittent repeating flashes produce moderate-to-high runs (z >= -1.0).
    """
    n1 = sum(binary_seq)
    n0 = len(binary_seq) - n1
    if n1 == 0 or n0 == 0:
        return -5.0, 0.0
    runs = 1 + sum(1 for a, b in zip(binary_seq[:-1], binary_seq[1:]) if a != b)
    n = n1 + n0
    mu = 1.0 + (2.0 * n1 * n0) / n
    denom = (n**2) * (n - 1.0)
    if denom <= 0:
        return 0.0, 0.5
    var = (2.0 * n1 * n0 * (2.0 * n1 * n0 - n)) / denom
    if var <= 1e-12:
        return 0.0, 0.5
    z = (runs - mu) / math.sqrt(var)
    # One-sided p-value for NOT being overly clustered (or two-sided)
    p_val = float(2.0 * (1.0 - norm.cdf(abs(z))))
    return float(z), p_val


def _is_ztf_alias(period_days: float) -> bool:
    """Check whether period falls in ZTF sidereal-day harmonic or lunar synodic alias notch."""
    for k in (1, 2, 3, 4):
        if abs(period_days - SIDEREAL_DAY / k) <= 0.02 / k:
            return True
    if abs(period_days - 1.0) <= 0.02:
        return True
    if abs(period_days - LUNAR_SYNODIC_MONTH) <= 1.0:
        return True
    return False


def _lomb_scargle_search(epochs: List[AlertEpoch]) -> Tuple[Optional[float], float, bool]:
    """Search for periodic pulse repetition in binary detection indicator (1=det, 0=ul)."""
    if len(epochs) < 6:
        return None, 0.0, False
    t = np.array([e.mjd for e in epochs], dtype=float)
    y = np.array([1.0 if e.is_detection else 0.0 for e in epochs], dtype=float)
    if np.std(y) < 1e-9 or (t.max() - t.min()) < 2.0:
        return None, 0.0, False
    y_centered = y - np.mean(y)
    # Frequency grid from 1/100 d^-1 to 1/0.05 d^-1 (20 d^-1)
    freqs = np.linspace(0.01, 20.0, 4000)
    ang_freqs = 2.0 * np.pi * freqs
    pgram = lombscargle(t, y_centered, ang_freqs, normalize=True)
    best_idx = int(np.argmax(pgram))
    best_period = float(1.0 / freqs[best_idx])
    best_power = float(pgram[best_idx])
    return best_period, best_power, _is_ztf_alias(best_period)


def run_detector_a(locus: TransientLocus) -> DetectorAResult:
    """Run Detector A (spatial clustering + repeating-epoch intermittency/periodicity) on a locus."""
    dets = [d for d in locus.detections if d.isdiffpos != "f"]
    uls = locus.upper_limits
    all_epochs = sorted(dets + uls, key=lambda e: e.mjd)

    n_det = len(dets)
    n_ul = len(uls)
    fail_reasons: List[str] = []

    if n_det < 3:
        fail_reasons.append(f"n_det={n_det}<3")

    nights = sorted({int(math.floor(d.mjd)) for d in dets})
    n_nights = len(nights)
    if n_nights < 3:
        fail_reasons.append(f"n_nights={n_nights}<3")

    baseline_days = float(dets[-1].mjd - dets[0].mjd) if n_det >= 2 else 0.0
    if baseline_days < 5.0:
        fail_reasons.append(f"baseline={baseline_days:.2f}<5.0d")

    sigma_pos, max_intra_speed, multiday_speed = _compute_sky_motion(dets)
    if sigma_pos > 0.8:
        fail_reasons.append(f"sigma_pos={sigma_pos:.2f}>0.8arcsec")
    if max_intra_speed > 0.5:
        fail_reasons.append(f"intra_speed={max_intra_speed:.2f}>0.50arcsec/hr")
    if multiday_speed > 0.05:
        fail_reasons.append(f"multiday_speed={multiday_speed:.3f}>0.05arcsec/d")

    peak_mag = min((d.mag for d in dets if d.mag is not None), default=99.0)
    if n_det >= 2:
        t_min, t_max = dets[0].mjd, dets[-1].mjd
        interleaved_uls = [
            u for u in uls if t_min < u.mjd < t_max and u.maglim is not None and u.maglim >= peak_mag + 1.0
        ]
    else:
        interleaved_uls = []
    n_interleaved_ul = len(interleaved_uls)
    if n_interleaved_ul < 1:
        fail_reasons.append("n_interleaved_ul<1")

    n_total = n_det + n_ul
    duty_cycle = float(n_det / n_total) if n_total > 0 else 1.0
    if duty_cycle > 0.55:
        fail_reasons.append(f"duty_cycle={duty_cycle:.2f}>0.55")

    ul_lims = [u.maglim for u in uls if u.maglim is not None]
    if ul_lims:
        med_ul = float(np.median(ul_lims))
        delta_mag_contrast = med_ul - peak_mag
    else:
        delta_mag_contrast = 0.0
    if delta_mag_contrast < 1.2:
        fail_reasons.append(f"delta_mag={delta_mag_contrast:.2f}<1.2")

    # Runs test on chronologically ordered epochs
    bin_seq = [1 if e.is_detection else 0 for e in all_epochs]
    runs_z, runs_p = _wald_wolfowitz_runs(bin_seq)

    # Count separated active clusters (separated by at least one deep interleaved UL)
    n_separated_clusters = 0
    in_det = False
    for e in all_epochs:
        if e.is_detection:
            if not in_det:
                n_separated_clusters += 1
                in_det = True
        elif e.maglim is not None and e.maglim >= peak_mag + 1.0:
            in_det = False

    if runs_z < -1.0 and n_separated_clusters < 2:
        fail_reasons.append(f"contiguous_outburst(runs_z={runs_z:.2f},clusters={n_separated_clusters})")

    best_period, period_power, is_alias = _lomb_scargle_search(all_epochs)

    pass_a = len(fail_reasons) == 0

    # Continuous diagnostic score in [0, 1]
    score_components = [
        min(1.0, n_nights / 5.0),
        max(0.0, 1.0 - sigma_pos / 0.8),
        min(1.0, n_interleaved_ul / 3.0),
        min(1.0, max(0.0, delta_mag_contrast / 3.0)),
        max(0.0, 1.0 - duty_cycle),
    ]
    score_a = float(np.mean(score_components)) if pass_a else float(0.4 * np.mean(score_components))

    return DetectorAResult(
        pass_a=pass_a,
        score_a=score_a,
        n_det=n_det,
        n_ul=n_ul,
        n_nights=n_nights,
        baseline_days=baseline_days,
        sigma_pos_arcsec=sigma_pos,
        max_intranight_speed_arcsec_hr=max_intra_speed,
        multiday_speed_arcsec_day=multiday_speed,
        n_interleaved_ul=n_interleaved_ul,
        duty_cycle=duty_cycle,
        delta_mag_contrast=delta_mag_contrast,
        runs_z=runs_z,
        runs_p_value=runs_p,
        best_period_days=best_period,
        period_power=period_power,
        is_alias_period=is_alias,
        fail_reasons=fail_reasons,
    )
