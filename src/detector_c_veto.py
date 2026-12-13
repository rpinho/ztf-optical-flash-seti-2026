"""Detector C: Multi-catalog astrometric, MPC solar-system, and GEO/GSO satellite-belt veto pipeline."""

from __future__ import annotations

import math
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional

import numpy as np

from src.models import AlertEpoch, TransientLocus

# Palomar Observatory (ZTF, MPC code I41) geodetic coordinates
PALOMAR_LAT_DEG = 33.3563
PALOMAR_LON_DEG = -116.8650
PALOMAR_ALT_KM = 1.706
EARTH_RADIUS_KM = 6378.137
GEO_ORBIT_RADIUS_KM = 42164.17


def compute_palomar_geo_belt_dec_deg() -> float:
    """Exact topocentric declination of the equatorial geostationary belt as seen from Palomar (ZTF).

    For an equatorial satellite at orbital radius a_GEO viewed from latitude phi on Earth's surface
    at meridian transit:
        tan(delta_GEO) = -R_E * sin(phi) / (a_GEO - R_E * cos(phi))
    """
    phi = math.radians(PALOMAR_LAT_DEG)
    r_obs = EARTH_RADIUS_KM + PALOMAR_ALT_KM
    tan_dec = -(r_obs * math.sin(phi)) / (GEO_ORBIT_RADIUS_KM - r_obs * math.cos(phi))
    return math.degrees(math.atan(tan_dec))


PALOMAR_GEO_DEC_DEG = compute_palomar_geo_belt_dec_deg()  # ~ -5.39 deg


def sun_ra_dec_deg(mjd: float) -> tuple[float, float]:
    """Low-precision geocentric Sun (RA, Dec) in degrees (accurate to ~0.01 deg; USNO Almanac)."""
    jd = mjd + 2400000.5
    n = jd - 2451545.0
    L = (280.460 + 0.9856474 * n) % 360.0
    g = math.radians((357.528 + 0.9856003 * n) % 360.0)
    lam = math.radians(L + 1.915 * math.sin(g) + 0.020 * math.sin(2.0 * g))
    eps = math.radians(23.439 - 0.0000004 * n)
    ra = math.degrees(math.atan2(math.cos(eps) * math.sin(lam), math.cos(lam))) % 360.0
    dec = math.degrees(math.asin(math.sin(eps) * math.sin(lam)))
    return ra, dec


def angular_separation_deg(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    """Great-circle angular separation in degrees."""
    r1, d1 = math.radians(ra1), math.radians(dec1)
    r2, d2 = math.radians(ra2), math.radians(dec2)
    cos_sep = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    cos_sep = max(-1.0, min(1.0, cos_sep))
    return math.degrees(math.acos(cos_sep))


def ecliptic_latitude_deg(ra_deg: float, dec_deg: float) -> float:
    """Convert J2000 equatorial (ra, dec) to ecliptic latitude beta in degrees."""
    eps = math.radians(23.4392911)
    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    sin_beta = math.sin(dec) * math.cos(eps) - math.cos(dec) * math.sin(eps) * math.sin(ra)
    sin_beta = max(-1.0, min(1.0, sin_beta))
    return math.degrees(math.asin(sin_beta))


@dataclass
class DetectorCResult:
    pass_c: bool
    veto_flags: List[str]
    is_orphan: bool
    mpc_match: bool
    geo_belt_core: bool
    anti_solar_glint: bool
    median_solar_elong_deg: Optional[float]
    ecliptic_lat_deg: float
    gaia_class: str
    ps1_counterpart_class: str
    bright_star_ghost_risk: bool

    def to_dict(self) -> Dict:
        return asdict(self)


def _is_valid_ssname(ssname: Optional[str]) -> bool:
    if ssname is None:
        return False
    s = str(ssname).strip().lower()
    return s not in ("", "null", "none", "nan", "-999", "-999.0")


def run_detector_c(locus: TransientLocus) -> DetectorCResult:
    """Run Detector C (multi-catalog astrometric, MPC, and satellite-belt veto pipeline)."""
    dets = [d for d in locus.detections if d.isdiffpos != "f"]
    veto_flags: List[str] = []

    # 1. MPC / Solar-System Veto
    mpc_match = False
    for d in dets:
        if _is_valid_ssname(d.ssnamenr):
            if d.ssdistnr is None or d.ssdistnr <= 15.0:
                mpc_match = True
                break
    if mpc_match:
        veto_flags.append("MPC_SOLAR_SYSTEM_MATCH")

    # 2. GEO / Inclined-GSO Satellite Glint Veto
    dec_offset_from_geo = abs(locus.dec - PALOMAR_GEO_DEC_DEG)
    geo_belt_core = dec_offset_from_geo <= 2.5

    solar_elongs: List[float] = []
    for d in dets:
        s_ra, s_dec = sun_ra_dec_deg(d.mjd)
        solar_elongs.append(angular_separation_deg(d.ra, d.dec, s_ra, s_dec))
    med_solar_elong = float(np.median(solar_elongs)) if solar_elongs else None

    anti_solar_glint = (
        dec_offset_from_geo <= 15.0
        and med_solar_elong is not None
        and med_solar_elong >= 155.0
    )

    # Check if GEO belt core is mitigated by >30d non-anti-solar persistence
    baseline_days = (dets[-1].mjd - dets[0].mjd) if len(dets) >= 2 else 0.0
    if geo_belt_core:
        if not (baseline_days > 30.0 and med_solar_elong is not None and med_solar_elong < 140.0):
            veto_flags.append("GEO_BELT_CORE")
    if anti_solar_glint:
        veto_flags.append("ANTI_SOLAR_GLINT_CONE")

    # 3. Gaia DR3 Stellar & Bright-Star Ghost Veto
    cat = locus.catalog
    gaia_class = "NONE"
    bright_star_ghost = False

    if cat.bright_star_within_30arcsec:
        if (cat.bright_star_min_g is not None and cat.bright_star_min_g < 12.0) or (
            cat.bright_star_min_g is not None
            and cat.bright_star_min_g < 14.0
            and cat.bright_star_min_sep_arcsec is not None
            and cat.bright_star_min_sep_arcsec <= 10.0
        ):
            bright_star_ghost = True
            veto_flags.append("BRIGHT_STAR_GHOST")

    if cat.gaia_match_sep_arcsec is not None and cat.gaia_match_sep_arcsec <= 2.0:
        is_mdwarf = (cat.gaia_bp_rp is not None and cat.gaia_bp_rp > 1.8) or (
            cat.gaia_abs_g is not None and cat.gaia_abs_g > 8.0
        )
        is_high_pm = cat.gaia_pm_mas_yr is not None and cat.gaia_pm_mas_yr > 10.0
        if is_mdwarf:
            gaia_class = "M_DWARF"
            veto_flags.append("GAIA_M_DWARF_HOST")
        elif is_high_pm:
            gaia_class = "HIGH_PM_STAR"
            veto_flags.append("GAIA_HIGH_PM_STAR")
        else:
            gaia_class = "GAIA_STAR"

    # 4. Pan-STARRS DR2 Quiescent Counterpart & Orphan Tagging
    ps1_sep = cat.ps1_match_sep_arcsec
    ps1_sg = cat.ps1_sgscore
    # Fall back to ZTF alert packet PS1 crossmatch if external PS1 query not populated
    if ps1_sep is None:
        valid_d = [d.distpsnr1 for d in dets if d.distpsnr1 is not None and 0.0 <= d.distpsnr1 < 90.0]
        if valid_d:
            ps1_sep = float(np.median(valid_d))
    if ps1_sg is None:
        valid_sg = [d.sgscore1 for d in dets if d.sgscore1 is not None and 0.0 <= d.sgscore1 <= 1.0]
        if valid_sg:
            ps1_sg = float(np.median(valid_sg))

    ps1_class = "ORPHAN"
    if ps1_sep is not None and ps1_sep <= 2.0:
        if cat.ps1_r_minus_i is not None and cat.ps1_r_minus_i > 0.6 and (ps1_sg is None or ps1_sg > 0.5):
            ps1_class = "PS1_RED_STAR"
            veto_flags.append("PS1_RED_FLARE_STAR")
        elif ps1_sg is not None and ps1_sg > 0.5:
            ps1_class = "PS1_STAR"
        else:
            ps1_class = "PS1_GALAXY_OR_EXTENDED"

    is_orphan = (
        (cat.gaia_match_sep_arcsec is None or cat.gaia_match_sep_arcsec > 2.0)
        and (ps1_sep is None or ps1_sep > 2.0)
    )

    ecl_lat = ecliptic_latitude_deg(locus.ra, locus.dec)
    pass_c = len(veto_flags) == 0

    return DetectorCResult(
        pass_c=pass_c,
        veto_flags=veto_flags,
        is_orphan=is_orphan,
        mpc_match=mpc_match,
        geo_belt_core=geo_belt_core,
        anti_solar_glint=anti_solar_glint,
        median_solar_elong_deg=med_solar_elong,
        ecliptic_lat_deg=ecl_lat,
        gaia_class=gaia_class,
        ps1_counterpart_class=ps1_class,
        bright_star_ghost_risk=bright_star_ghost,
    )
