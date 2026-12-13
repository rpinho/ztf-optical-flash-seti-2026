"""Numerical proofs and explicit counterexamples for ASSUMPTIONS.md."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict

import numpy as np

from src.detector_a_recurrence import SIDEREAL_DAY, run_detector_a
from src.detector_b_morphology import run_detector_b
from src.detector_c_veto import PALOMAR_GEO_DEC_DEG, angular_separation_deg, run_detector_c, sun_ra_dec_deg
from src.models import AlertEpoch, ExternalCatalogInfo, TransientLocus
from src.pipeline import score_locus


def verify_all_assumptions() -> Dict:
    results: Dict = {}

    # ------------------------------------------------------------------
    # Assumption 1: GEO / Inclined-GSO Satellite Glint Mimicry
    # ------------------------------------------------------------------
    # Mathematical check: Palomar topocentric GEO belt declination
    # Counterexample: High-inclination GSO / Molniya satellite at dec = +15 deg,
    # solar elongation ~ 115 deg (outside 155 deg anti-solar cone), glinting at
    # the same RA/Dec on 3 nights -> evades Detector C's GEO cut!
    mjd_base = 60100.25
    s_ra, s_dec = sun_ra_dec_deg(mjd_base)
    ce_ra = (s_ra + 115.0) % 360.0
    ce_dec = 15.0  # 20.4 deg north of Palomar GEO belt (-5.39 deg)
    ce_epochs = []
    for k in range(20):
        t = mjd_base + k * 2.0
        if k in (2, 8, 15):
            ce_epochs.append(
                AlertEpoch(
                    mjd=t, ra=ce_ra, dec=ce_dec, is_detection=True,
                    mag=16.8, magerr=0.04, maglim=20.4, passband="R",
                    rb=0.92, drb=0.96, fwhm=2.0, elong=1.15, isdiffpos="t",
                )
            )
        else:
            ce_epochs.append(AlertEpoch(mjd=t, ra=ce_ra, dec=ce_dec, is_detection=False, maglim=20.4, passband="R"))
    ce_geo_locus = TransientLocus(locus_id="CE_MOLNIYA_GLINT", ra=ce_ra, dec=ce_dec, epochs=ce_epochs)
    ce_geo_res = score_locus(ce_geo_locus)

    # Compare with standard Palomar GEO-belt glint at dec = -5.4 deg
    geo_std_epochs = [
        AlertEpoch(
            mjd=e.mjd, ra=e.ra, dec=PALOMAR_GEO_DEC_DEG, is_detection=e.is_detection,
            mag=e.mag, magerr=e.magerr, maglim=e.maglim, passband=e.passband,
            rb=e.rb, drb=e.drb, fwhm=e.fwhm, elong=e.elong, isdiffpos=e.isdiffpos,
        )
        for e in ce_epochs
    ]
    geo_std_res = score_locus(TransientLocus(locus_id="STD_GEO_GLINT", ra=ce_ra, dec=PALOMAR_GEO_DEC_DEG, epochs=geo_std_epochs))

    # Probability that 3 random non-stationary glints in a 1 deg^2 patch align within 0.8 arcsec
    p_coinc_3 = (math.pi * (0.8 / 3600.0) ** 2) ** 2  # ~ 2.4e-14 per 1 deg^2

    results["assumption_1_geo_glint"] = {
        "palomar_geo_dec_deg": round(PALOMAR_GEO_DEC_DEG, 4),
        "std_geo_glint_pass_all": geo_std_res.pass_all,
        "std_geo_glint_veto_flags": geo_std_res.det_c.veto_flags,
        "counterexample_high_incl_glint_dec_deg": ce_dec,
        "counterexample_solar_elong_deg": round(ce_geo_res.det_c.median_solar_elong_deg or 0.0, 2),
        "counterexample_evades_pipeline": ce_geo_res.pass_all,
        "random_3_epoch_subarcsec_coincidence_prob_per_deg2": p_coinc_3,
    }

    # ------------------------------------------------------------------
    # Assumption 2: Cosmic-Ray vs Optical-Ghost Reflection Clustering
    # ------------------------------------------------------------------
    # Random cosmic rays over a ZTF quadrant (1.5 deg x 1.5 deg = 2.25 deg^2):
    # probability 3 independent CRs fall within 0.8" of the first CR:
    quad_area_arcsec2 = (1.5 * 3600.0) ** 2
    circle_area_arcsec2 = math.pi * (0.8 ** 2)
    p_3cr_same_pixel = (circle_area_arcsec2 / quad_area_arcsec2) ** 2

    # Concrete counterexample: stationary optical ghost 18" from a G=10.2 star
    # clusters within 0.2" on 4 nights with high drb=0.91 -> evades A+B, caught ONLY by C!
    ghost_epochs = []
    for k in range(20):
        t = 60120.2 + k * 2.5
        if k in (1, 6, 12, 17):
            ghost_epochs.append(
                AlertEpoch(
                    mjd=t, ra=150.0, dec=30.0, is_detection=True,
                    mag=17.5, magerr=0.05, maglim=20.4, passband="R",
                    rb=0.88, drb=0.91, fwhm=2.3, elong=1.18, isdiffpos="t",
                )
            )
        else:
            ghost_epochs.append(AlertEpoch(mjd=t, ra=150.0, dec=30.0, is_detection=False, maglim=20.4, passband="R"))
    ghost_no_cat = score_locus(TransientLocus(locus_id="CE_GHOST_NOCAT", ra=150.0, dec=30.0, epochs=ghost_epochs))
    ghost_with_cat = score_locus(
        TransientLocus(
            locus_id="CE_GHOST_WITHCAT", ra=150.0, dec=30.0, epochs=ghost_epochs,
            catalog=ExternalCatalogInfo(bright_star_within_30arcsec=True, bright_star_min_g=10.2, bright_star_min_sep_arcsec=18.0),
        )
    )
    results["assumption_2_cr_and_ghost"] = {
        "random_3_cr_cluster_prob_per_ztf_quadrant": p_3cr_same_pixel,
        "ghost_without_gaia_veto_pass_ab": ghost_no_cat.pass_ab,
        "ghost_without_gaia_veto_pass_all": ghost_no_cat.pass_all,
        "ghost_with_gaia_veto_pass_all": ghost_with_cat.pass_all,
        "ghost_veto_flags": ghost_with_cat.det_c.veto_flags,
    }

    # ------------------------------------------------------------------
    # Assumption 3: ZTF Cadence Aliasing (Sidereal Day & Beat Frequencies)
    # ------------------------------------------------------------------
    # Construct a periodic beacon with P_true = 3.70 days sampled strictly at
    # Palomar midnight (exact 1.0 sidereal day intervals + small jitter)
    rng = np.random.default_rng(42)
    p_true = 3.70
    t_alias = 60000.25 + np.arange(0, 60) * SIDEREAL_DAY + rng.normal(0.0, 0.01, 60)
    phases = ((t_alias - t_alias[0]) / p_true) % 1.0
    alias_epochs = []
    for t, ph in zip(t_alias, phases):
        if ph < 0.12:
            alias_epochs.append(
                AlertEpoch(
                    mjd=float(t), ra=210.0, dec=35.0, is_detection=True,
                    mag=17.2, magerr=0.04, maglim=20.4, passband="R",
                    rb=0.95, drb=0.99, fwhm=2.0, elong=1.05, isdiffpos="t",
                )
            )
        else:
            alias_epochs.append(AlertEpoch(mjd=float(t), ra=210.0, dec=35.0, is_detection=False, maglim=20.4, passband="R"))
    res_alias = run_detector_a(TransientLocus(locus_id="CE_ALIAS", ra=210.0, dec=35.0, epochs=alias_epochs))
    # Expected 1-day beat alias: 1 / (1/SIDEREAL_DAY - 1/p_true) or 1 / (1/SIDEREAL_DAY + 1/p_true)
    beat_plus = 1.0 / (1.0 / SIDEREAL_DAY + 1.0 / p_true)
    beat_minus = 1.0 / (1.0 / SIDEREAL_DAY - 1.0 / p_true)
    results["assumption_3_cadence_aliasing"] = {
        "true_period_days": p_true,
        "recovered_best_period_days": round(res_alias.best_period_days or 0.0, 4),
        "expected_beat_alias_plus_days": round(beat_plus, 4),
        "expected_beat_alias_minus_days": round(beat_minus, 4),
        "period_power": round(res_alias.period_power, 4),
        "detector_a_still_passes_despite_alias": res_alias.pass_a,
    }

    # ------------------------------------------------------------------
    # Assumption 4: Fluctuating Limiting-Magnitude Depth Mimicry
    # ------------------------------------------------------------------
    # A constant-brightness faint star at m=19.5 observed under lunar-modulated
    # limiting mag (oscillating between 19.0 at full moon and 20.4 at new moon)
    # produces alternating detections and shallow non-detections!
    lunar_epochs = []
    for k in range(30):
        t = 60000.25 + k * 2.0
        maglim = 19.7 + 0.7 * math.sin(2.0 * math.pi * k / 15.0)  # 19.0 to 20.4
        star_mag = 19.55 + float(rng.normal(0.0, 0.08))
        if star_mag < maglim - 0.15:
            lunar_epochs.append(
                AlertEpoch(
                    mjd=t, ra=120.0, dec=40.0, is_detection=True,
                    mag=star_mag, magerr=0.12, maglim=maglim, passband="R",
                    rb=0.90, drb=0.95, fwhm=2.0, elong=1.08, isdiffpos="t",
                )
            )
        else:
            lunar_epochs.append(AlertEpoch(mjd=t, ra=120.0, dec=40.0, is_detection=False, maglim=maglim, passband="R"))
    lunar_res = score_locus(TransientLocus(locus_id="CE_LUNAR_DEPTH", ra=120.0, dec=40.0, epochs=lunar_epochs))
    results["assumption_4_lunar_depth_mimicry"] = {
        "constant_star_mag": 19.55,
        "n_det": lunar_res.det_a.n_det,
        "n_ul": lunar_res.det_a.n_ul,
        "n_interleaved_deep_ul": lunar_res.det_a.n_interleaved_ul,
        "delta_mag_contrast": round(lunar_res.det_a.delta_mag_contrast, 3),
        "rejected_by_detector_a": not lunar_res.det_a.pass_a,
        "pass_all": lunar_res.pass_all,
    }

    # ------------------------------------------------------------------
    # Assumption 5: Distant TNO near Stationary Point vs Opposition
    # ------------------------------------------------------------------
    # TNO at 50 AU at opposition moves ~2.5"/hr; at quadrature stationary point ~0.04"/hr
    # Over 10-day baseline, even a slow TNO drifts > 1.0"/day >> 0.05"/day threshold.
    tno_quad_epochs = []
    for k in range(15):
        t = 60150.25 + k * 2.0
        if k in (1, 5, 10):
            # Slow quadrature drift of 0.12"/day
            dra = (0.12 * (t - 60150.25)) / 3600.0
            tno_quad_epochs.append(
                AlertEpoch(
                    mjd=t, ra=200.0 + dra, dec=0.0, is_detection=True,
                    mag=19.0, magerr=0.08, maglim=20.5, passband="R",
                    rb=0.90, drb=0.96, fwhm=2.0, elong=1.06, isdiffpos="t",
                )
            )
        else:
            tno_quad_epochs.append(AlertEpoch(mjd=t, ra=200.0, dec=0.0, is_detection=False, maglim=20.5, passband="R"))
    tno_res = score_locus(TransientLocus(locus_id="CE_TNO_QUAD", ra=200.0, dec=0.0, epochs=tno_quad_epochs))
    results["assumption_5_tno_stationary_point"] = {
        "tno_drift_arcsec_day": 0.12,
        "measured_multiday_speed_arcsec_day": round(tno_res.det_a.multiday_speed_arcsec_day, 4),
        "sigma_pos_arcsec": round(tno_res.det_a.sigma_pos_arcsec, 4),
        "rejected_by_detector_a": not tno_res.det_a.pass_a,
        "fail_reasons": tno_res.det_a.fail_reasons,
    }

    Path("results").mkdir(parents=True, exist_ok=True)
    with open("results/assumptions_verification.json", "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    return results


if __name__ == "__main__":
    print(json.dumps(verify_all_assumptions(), indent=2))
