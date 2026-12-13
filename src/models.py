"""Shared data models for synthetic controls and real ZTF/ANTARES transient loci."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional


@dataclass
class AlertEpoch:
    """Single ZTF epoch (either a positive/negative difference detection or an upper limit)."""

    mjd: float
    ra: float
    dec: float
    is_detection: bool
    mag: Optional[float] = None
    magerr: Optional[float] = None
    maglim: Optional[float] = None
    passband: str = "R"  # 'g' or 'R'
    rb: Optional[float] = None
    drb: Optional[float] = None
    fwhm: Optional[float] = None
    elong: Optional[float] = None
    isdiffpos: str = "t"
    ssnamenr: Optional[str] = None
    ssdistnr: Optional[float] = None
    distpsnr1: Optional[float] = None
    sgscore1: Optional[float] = None


@dataclass
class ExternalCatalogInfo:
    """External multi-catalog veto information (Gaia DR3, Pan-STARRS DR2, IRSA ZTF)."""

    gaia_match_sep_arcsec: Optional[float] = None
    gaia_g_mag: Optional[float] = None
    gaia_bp_rp: Optional[float] = None
    gaia_parallax_mas: Optional[float] = None
    gaia_pm_mas_yr: Optional[float] = None
    gaia_abs_g: Optional[float] = None
    bright_star_within_30arcsec: bool = False
    bright_star_min_g: Optional[float] = None
    bright_star_min_sep_arcsec: Optional[float] = None

    ps1_match_sep_arcsec: Optional[float] = None
    ps1_g_mag: Optional[float] = None
    ps1_r_mag: Optional[float] = None
    ps1_i_mag: Optional[float] = None
    ps1_r_minus_i: Optional[float] = None
    ps1_g_minus_r: Optional[float] = None
    ps1_sgscore: Optional[float] = None

    irsa_n_quiescent_obs: Optional[int] = None
    irsa_median_mag: Optional[float] = None
    queried_live: bool = False


@dataclass
class TransientLocus:
    """A candidate repeating optical transient locus with full detection + upper-limit history."""

    locus_id: str
    ra: float
    dec: float
    epochs: List[AlertEpoch] = field(default_factory=list)
    catalog: ExternalCatalogInfo = field(default_factory=ExternalCatalogInfo)
    source_tag: str = "real"  # 'real', 'injection', or null family name
    metadata: Dict[str, Any] = field(default_factory=dict)

    @property
    def detections(self) -> List[AlertEpoch]:
        return sorted(
            [e for e in self.epochs if e.is_detection and e.mag is not None],
            key=lambda x: x.mjd,
        )

    @property
    def upper_limits(self) -> List[AlertEpoch]:
        return sorted(
            [e for e in self.epochs if not e.is_detection and e.maglim is not None],
            key=lambda x: x.mjd,
        )
