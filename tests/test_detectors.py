"""Permanent unit and regression tests for the blind optical flash search pipeline."""

from __future__ import annotations

import math

import numpy as np
import pytest
from astropy.coordinates import get_sun
from astropy.time import Time

from src.assumptions_verify import verify_all_assumptions
from src.detector_a_recurrence import run_detector_a
from src.detector_b_morphology import run_detector_b
from src.detector_c_veto import PALOMAR_GEO_DEC_DEG, angular_separation_deg, run_detector_c, sun_ra_dec_deg
from src.models import AlertEpoch, ExternalCatalogInfo, TransientLocus
from src.pipeline import score_locus
from src.swarm_controls import (
    make_injection_beacon,
    make_null_asteroid,
    make_null_cv_outburst,
    make_null_geo_bogus,
    make_null_mdwarf_fred,
    make_null_persistent_scrambled,
)


def test_bug1_cv_consecutive_nights_not_split():
    """Regression test (Bug 1): Consecutive-night CV outburst (dt=1.0-1.2d, no intervening UL)
    must NOT be split into separate sharp-pulse episodes; must be rejected as CV_OUTBURST.
    """
    epochs = [
        AlertEpoch(mjd=60000.2, ra=180.0, dec=30.0, is_detection=False, maglim=20.4),
        # Outburst 1: 3 consecutive nights (span 2.2 d)
        AlertEpoch(mjd=60010.2, ra=180.0, dec=30.0, is_detection=True, mag=16.5, magerr=0.04, maglim=20.4, drb=0.99, elong=1.05, fwhm=2.0),
        AlertEpoch(mjd=60011.2, ra=180.0, dec=30.0, is_detection=True, mag=16.8, magerr=0.04, maglim=20.4, drb=0.99, elong=1.05, fwhm=2.0),
        AlertEpoch(mjd=60012.4, ra=180.0, dec=30.0, is_detection=True, mag=17.2, magerr=0.04, maglim=20.4, drb=0.99, elong=1.05, fwhm=2.0),
        AlertEpoch(mjd=60020.2, ra=180.0, dec=30.0, is_detection=False, maglim=20.4),
        # Outburst 2: 3 consecutive nights (span 2.2 d)
        AlertEpoch(mjd=60060.2, ra=180.0, dec=30.0, is_detection=True, mag=16.4, magerr=0.04, maglim=20.4, drb=0.99, elong=1.05, fwhm=2.0),
        AlertEpoch(mjd=60061.2, ra=180.0, dec=30.0, is_detection=True, mag=16.7, magerr=0.04, maglim=20.4, drb=0.99, elong=1.05, fwhm=2.0),
        AlertEpoch(mjd=60062.4, ra=180.0, dec=30.0, is_detection=True, mag=17.1, magerr=0.04, maglim=20.4, drb=0.99, elong=1.05, fwhm=2.0),
        AlertEpoch(mjd=60070.2, ra=180.0, dec=30.0, is_detection=False, maglim=20.4),
    ]
    res_b = run_detector_b(TransientLocus(locus_id="REG_BUG1_CV", ra=180.0, dec=30.0, epochs=epochs))
    assert not res_b.pass_b
    assert res_b.morphology_class == "CV_OUTBURST"
    assert res_b.max_episode_span_days >= 2.0


def test_bug2_intranight_astrometric_jitter_not_asteroid():
    """Regression test (Bug 2): Two stationary detections 15 min apart with 0.25" ZTF astrometric
    jitter must NOT be falsely rejected as a moving asteroid, whereas a real 5"/hr asteroid MUST be rejected.
    """
    # Stationary beacon with 0.25" jitter over 15 min (0.0104 d)
    epochs_stat = [
        AlertEpoch(mjd=60000.20, ra=150.0, dec=25.0, is_detection=True, mag=17.5, maglim=20.4, drb=0.98, elong=1.05, fwhm=2.0),
        AlertEpoch(mjd=60000.2104, ra=150.0 + 0.25 / (3600.0 * math.cos(math.radians(25.0))), dec=25.0, is_detection=True, mag=17.6, maglim=20.4, drb=0.98, elong=1.05, fwhm=2.0),
        AlertEpoch(mjd=60005.20, ra=150.0, dec=25.0, is_detection=False, maglim=20.4),
        AlertEpoch(mjd=60010.20, ra=150.0, dec=25.0, is_detection=True, mag=17.4, maglim=20.4, drb=0.98, elong=1.05, fwhm=2.0),
        AlertEpoch(mjd=60015.20, ra=150.0, dec=25.0, is_detection=False, maglim=20.4),
        AlertEpoch(mjd=60020.20, ra=150.0, dec=25.0, is_detection=True, mag=17.5, maglim=20.4, drb=0.98, elong=1.05, fwhm=2.0),
        AlertEpoch(mjd=60025.20, ra=150.0, dec=25.0, is_detection=False, maglim=20.4),
        AlertEpoch(mjd=60030.20, ra=150.0, dec=25.0, is_detection=False, maglim=20.4),
        AlertEpoch(mjd=60035.20, ra=150.0, dec=25.0, is_detection=False, maglim=20.4),
    ]
    res_stat = run_detector_a(TransientLocus(locus_id="REG_BUG2_STAT", ra=150.0, dec=25.0, epochs=epochs_stat))
    assert res_stat.pass_a, f"Stationary beacon falsely rejected: {res_stat.fail_reasons}"
    assert res_stat.max_intranight_speed_arcsec_hr == 0.0

    # Real asteroid moving 3.0" in 0.5 hr (6.0"/hr)
    epochs_ast = list(epochs_stat)
    epochs_ast[1] = AlertEpoch(
        mjd=60000.2208,
        ra=150.0 + 3.0 / (3600.0 * math.cos(math.radians(25.0))),
        dec=25.0,
        is_detection=True,
        mag=17.6,
        maglim=20.4,
        drb=0.98,
        elong=1.05,
        fwhm=2.0,
    )
    res_ast = run_detector_a(TransientLocus(locus_id="REG_BUG2_AST", ra=150.0, dec=25.0, epochs=epochs_ast))
    assert not res_ast.pass_a
    assert res_ast.max_intranight_speed_arcsec_hr > 5.0


def test_ra_wraparound_stationarity():
    """Verify RA=359.99995 / 0.00005 deg straddling 0h does not produce 360-deg scatter."""
    epochs = [
        AlertEpoch(mjd=60000.2, ra=359.99995, dec=10.0, is_detection=True, mag=17.2, maglim=20.4, drb=0.98),
        AlertEpoch(mjd=60005.2, ra=0.00000, dec=10.0, is_detection=False, maglim=20.4),
        AlertEpoch(mjd=60010.2, ra=0.00005, dec=10.0, is_detection=True, mag=17.1, maglim=20.4, drb=0.98),
        AlertEpoch(mjd=60015.2, ra=0.00000, dec=10.0, is_detection=False, maglim=20.4),
        AlertEpoch(mjd=60020.2, ra=359.99998, dec=10.0, is_detection=True, mag=17.3, maglim=20.4, drb=0.98),
        AlertEpoch(mjd=60025.2, ra=0.00000, dec=10.0, is_detection=False, maglim=20.4),
        AlertEpoch(mjd=60030.2, ra=0.00000, dec=10.0, is_detection=False, maglim=20.4),
    ]
    res = run_detector_a(TransientLocus(locus_id="WRAP_RA0", ra=0.0, dec=10.0, epochs=epochs))
    assert res.sigma_pos_arcsec < 0.3
    assert res.pass_a


def test_palomar_geo_and_sun_vs_astropy():
    """Cross-check analytic Palomar GEO declination and Sun ephemeris against astropy.

    Note: USNO low-precision Sun uses equinox-of-date while astropy get_sun uses GCRS (~0.33 deg
    precession from J2000 to 2023), negligible relative to the 25 deg anti-solar glint cone.
    """
    assert -5.50 < PALOMAR_GEO_DEC_DEG < -5.35
    for mjd in (60000.0, 60150.5, 60320.25, 60500.75):
        s_ra, s_dec = sun_ra_dec_deg(mjd)
        ast_sun = get_sun(Time(mjd, format="mjd"))
        sep = angular_separation_deg(s_ra, s_dec, float(ast_sun.ra.deg), float(ast_sun.dec.deg))
        assert sep < 0.5, f"Sun ephemeris error {sep:.3f} deg at MJD {mjd}"


def test_assumptions_verification_reproducible():
    """Verify all 5 ASSUMPTIONS.md proofs and counterexamples hold deterministically."""
    res = verify_all_assumptions()
    assert res["assumption_1_geo_glint"]["std_geo_glint_pass_all"] is False
    assert res["assumption_1_geo_glint"]["counterexample_evades_pipeline"] is True
    assert res["assumption_2_cr_and_ghost"]["ghost_without_gaia_veto_pass_ab"] is True
    assert res["assumption_2_cr_and_ghost"]["ghost_with_gaia_veto_pass_all"] is False
    assert res["assumption_3_cadence_aliasing"]["detector_a_still_passes_despite_alias"] is True
    assert res["assumption_4_lunar_depth_mimicry"]["rejected_by_detector_a"] is True
    assert res["assumption_5_tno_stationary_point"]["rejected_by_detector_a"] is True


def test_pipeline_recovers_clean_beacons_and_rejects_null_families():
    """Mini end-to-end check across 40 injections and 20 nulls per family."""
    rng = np.random.default_rng(12345)
    inj_pass = sum(score_locus(make_injection_beacon(i, rng)).pass_all for i in range(40))
    assert inj_pass >= 30  # >= 75% on small sample

    for builder in (
        make_null_persistent_scrambled,
        make_null_mdwarf_fred,
        make_null_cv_outburst,
        make_null_asteroid,
        make_null_geo_bogus,
    ):
        fp = sum(score_locus(builder(i, rng)).pass_all for i in range(20))
        assert fp == 0, f"Unexpected FP in {builder.__name__}: {fp}/20"


def test_parse_gaia_csv_and_enrichment():
    """Regression test (Bug 4): Verify IRSA Gaia DR3 CSV parsing and bright-star/M-dwarf enrichment."""
    from src.catalog_clients import enrich_catalog_info, parse_gaia_csv

    csv_text = (
        "source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,pmra,pmdec\n"
        "1001,180.0001,20.0001,18.2,2.45,4.2,15.0,-12.0\n"
        "1002,180.0050,20.0000,10.5,0.80,1.2,2.0,1.0\n"
    )
    parsed = parse_gaia_csv(csv_text, 180.0, 20.0)
    assert len(parsed["rows"]) == 2
    assert parsed["rows"][0]["source_id"] == "1001"
    assert parsed["rows"][0]["sep_arcsec"] < 1.0
    assert parsed["rows"][1]["phot_g_mean_mag"] == 10.5

    loc = TransientLocus(locus_id="TEST_GAIA", ra=180.0, dec=20.0)
    enrich_catalog_info(loc, parsed, None, None)
    assert loc.catalog.bright_star_within_30arcsec is True
    assert loc.catalog.bright_star_min_g == 10.5
    assert loc.catalog.gaia_bp_rp == 2.45
    assert loc.catalog.gaia_pm_mas_yr is not None and loc.catalog.gaia_pm_mas_yr > 19.0


def test_bug5_ps1_mast_list_of_lists_parsing():
    """Regression test (Bug 5): PS1 MAST JSON returns data as list-of-lists with column names in info."""
    from src.catalog_clients import enrich_catalog_info, parse_ps1_mast_json

    js = {
        "info": [
            {"name": "objName"},
            {"name": "distance"},
            {"name": "gMeanPSFMag"},
            {"name": "rMeanPSFMag"},
            {"name": "iMeanPSFMag"},
        ],
        "data": [
            ["PSO J180.0+20.0", 0.0002, 20.5, 19.4, 18.5],
        ],
    }
    parsed = parse_ps1_mast_json(js)
    assert len(parsed["rows"]) == 1
    assert parsed["rows"][0]["rMeanPSFMag"] == 19.4

    loc = TransientLocus(locus_id="TEST_PS1", ra=180.0, dec=20.0)
    enrich_catalog_info(loc, None, parsed, None)
    assert loc.catalog.ps1_match_sep_arcsec is not None and loc.catalog.ps1_match_sep_arcsec < 1.0
    assert loc.catalog.ps1_r_minus_i == pytest.approx(0.9, abs=1e-6)


