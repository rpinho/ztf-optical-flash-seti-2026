"""Public astronomy API clients (ANTARES ZTF, Gaia DR3 TAP, Pan-STARRS DR2 MAST, IRSA ZTF LC)."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import requests

from src.models import AlertEpoch, ExternalCatalogInfo, TransientLocus

ANTARES_BASE = "https://api.antares.noirlab.edu/v1"
IRSA_GAIA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
PS1_MAST_URL = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.json"
IRSA_ZTF_LC_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "blind-optical-flash-search/1.0"})


def _safe_float(val: object) -> Optional[float]:
    if val is None:
        return None
    try:
        f = float(val)
        if math.isnan(f) or math.isinf(f) or f <= -900.0:
            return None
        return f
    except (TypeError, ValueError):
        return None


def _get_with_retry(url: str, params: Dict, timeout: int = 20, retries: int = 3) -> requests.Response:
    last_exc: Optional[Exception] = None
    for attempt in range(retries):
        try:
            r = SESSION.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                return r
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(1.5 * (attempt + 1))
                continue
            r.raise_for_status()
        except Exception as exc:
            last_exc = exc
            time.sleep(1.0 * (attempt + 1))
    raise RuntimeError(f"GET failed for {url}: {last_exc}")


def fetch_antares_sample(es_query: Dict, n_target: int = 150, page_size: int = 50) -> List[Dict]:
    """Fetch ANTARES ZTF loci matching a frozen Elasticsearch query via official antares_client."""
    from antares_client.search import search as antares_search

    loci: List[Dict] = []
    for loc in antares_search(es_query):
        loci.append(
            {
                "id": loc.locus_id,
                "attributes": {
                    "ra": float(loc.ra),
                    "dec": float(loc.dec),
                    "properties": dict(loc.properties or {}),
                    "tags": list(loc.tags or []),
                },
            }
        )
        if len(loci) >= n_target:
            break
    return loci[:n_target]


def fetch_antares_alerts(locus_id: str, limit: int = 100) -> List[Dict]:
    """Fetch full alert history (detections + upper limits) for a single ANTARES locus."""
    r = _get_with_retry(f"{ANTARES_BASE}/loci/{locus_id}/alerts", params={"page[limit]": limit}, timeout=20)
    return r.json().get("data", [])


def parse_antares_locus(locus_obj: Dict, alert_objs: List[Dict], sample_tag: str) -> TransientLocus:
    """Convert raw ANTARES locus + alerts JSON into a TransientLocus."""
    lid = locus_obj["id"]
    attrs = locus_obj.get("attributes", {})
    ra = float(attrs["ra"])
    dec = float(attrs["dec"])
    lprops = attrs.get("properties", {})

    epochs: List[AlertEpoch] = []
    for a in alert_objs:
        aattrs = a.get("attributes", {})
        p = aattrs.get("properties", {})
        mjd = _safe_float(aattrs.get("mjd")) or _safe_float(p.get("ant_mjd"))
        if mjd is None:
            continue
        ara = _safe_float(p.get("ant_ra")) or _safe_float(p.get("ztf_ra")) or ra
        adec = _safe_float(p.get("ant_dec")) or _safe_float(p.get("ztf_dec")) or dec
        mag = _safe_float(p.get("ant_mag")) or _safe_float(p.get("ztf_magpsf"))
        magerr = _safe_float(p.get("ant_magerr")) or _safe_float(p.get("ztf_sigmapsf"))
        maglim = _safe_float(p.get("ant_maglim")) or _safe_float(p.get("ztf_diffmaglim"))
        pb = str(p.get("ant_passband") or ("g" if p.get("ztf_fid") == 1 else "R"))
        is_det = mag is not None
        isdiffpos = str(p.get("ztf_isdiffpos", "t")).lower()
        if isdiffpos in ("1", "true", "t"):
            isdiffpos = "t"
        elif isdiffpos in ("0", "false", "f"):
            isdiffpos = "f"

        ssname = p.get("ztf_ssnamenr") or lprops.get("ztf_ssnamenr")
        ssdist = _safe_float(p.get("ztf_ssdistnr"))

        epochs.append(
            AlertEpoch(
                mjd=mjd,
                ra=ara,
                dec=adec,
                is_detection=is_det,
                mag=mag,
                magerr=magerr,
                maglim=maglim,
                passband=pb,
                rb=_safe_float(p.get("ztf_rb")),
                drb=_safe_float(p.get("ztf_drb")),
                fwhm=_safe_float(p.get("ztf_fwhm")),
                elong=_safe_float(p.get("ztf_elong")),
                isdiffpos=isdiffpos,
                ssnamenr=str(ssname) if ssname is not None else None,
                ssdistnr=ssdist,
                distpsnr1=_safe_float(p.get("ztf_distpsnr1")),
                sgscore1=_safe_float(p.get("ztf_sgscore1")),
            )
        )

    return TransientLocus(
        locus_id=lid,
        ra=ra,
        dec=dec,
        epochs=epochs,
        catalog=ExternalCatalogInfo(),
        source_tag=sample_tag,
        metadata={
            "ztf_object_id": lprops.get("ztf_object_id"),
            "num_alerts": lprops.get("num_alerts"),
            "num_mag_values": lprops.get("num_mag_values"),
            "tags": attrs.get("tags", []),
        },
    )


def parse_gaia_csv(csv_text: str, ra: float, dec: float) -> Dict:
    """Parse IRSA Gaia DR3 TAP CSV response and compute exact angular separation."""
    from src.detector_c_veto import angular_separation_deg

    rows = []
    reader = csv.DictReader(io.StringIO(csv_text))
    for row in reader:
        r_ra = _safe_float(row.get("ra"))
        r_dec = _safe_float(row.get("dec"))
        if r_ra is None or r_dec is None:
            continue
        sep_arcsec = angular_separation_deg(ra, dec, r_ra, r_dec) * 3600.0
        rows.append(
            {
                "source_id": row.get("source_id"),
                "ra": r_ra,
                "dec": r_dec,
                "phot_g_mean_mag": _safe_float(row.get("phot_g_mean_mag")),
                "bp_rp": _safe_float(row.get("bp_rp")),
                "parallax": _safe_float(row.get("parallax")),
                "pmra": _safe_float(row.get("pmra")),
                "pmdec": _safe_float(row.get("pmdec")),
                "sep_arcsec": sep_arcsec,
            }
        )
    rows.sort(key=lambda x: x["sep_arcsec"])
    return {"rows": rows}


def query_gaia_dr3(ra: float, dec: float) -> Dict:
    """Query Gaia DR3 via IRSA TAP (fast Caltech mirror) within 30 arcsec."""
    adql = (
        "SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, pmra, pmdec "
        "FROM gaia_dr3_source "
        f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {30.0/3600.0:.7f}))"
    )
    r = _get_with_retry(
        IRSA_GAIA_TAP_URL,
        params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "CSV", "QUERY": adql},
        timeout=20,
        retries=2,
    )
    return parse_gaia_csv(r.text, ra, dec)


def parse_ps1_mast_json(js: Dict) -> Dict:
    """Parse Pan-STARRS DR2 MAST JSON (data may be list-of-lists with column names in info, or list-of-dicts)."""
    raw_rows = js.get("data", [])
    if not raw_rows:
        return {"rows": []}
    if isinstance(raw_rows[0], dict):
        return {"rows": raw_rows}
    cols = [col.get("name", f"c{i}") for i, col in enumerate(js.get("info", []))]
    rows = [dict(zip(cols, row)) for row in raw_rows]
    return {"rows": rows}


def query_ps1_dr2(ra: float, dec: float, radius_arcsec: float = 3.0) -> Dict:
    """Query Pan-STARRS DR2 MAST mean catalog within radius_arcsec."""
    r = _get_with_retry(
        PS1_MAST_URL,
        params={"ra": f"{ra:.7f}", "dec": f"{dec:.7f}", "radius": f"{radius_arcsec/3600.0:.7f}", "pagesize": 5},
        timeout=20,
        retries=2,
    )
    return parse_ps1_mast_json(r.json())


def query_irsa_ztf_lc(ra: float, dec: float, radius_arcsec: float = 2.0) -> Dict:
    """Query IRSA ZTF light curve service for independent quiescent baseline photometry."""
    r = _get_with_retry(
        IRSA_ZTF_LC_URL,
        params={"POS": f"CIRCLE {ra:.6f} {dec:.6f} {radius_arcsec/3600.0:.6f}", "FORMAT": "CSV"},
        timeout=25,
    )
    reader = csv.DictReader(io.StringIO(r.text))
    mags = []
    for row in reader:
        m = _safe_float(row.get("mag"))
        cf = row.get("catflags", "0")
        if m is not None and str(cf).strip() == "0":
            mags.append(m)
    return {
        "n_good_obs": len(mags),
        "median_mag": float(sorted(mags)[len(mags) // 2]) if mags else None,
    }


def enrich_catalog_info(locus: TransientLocus, gaia_res: Optional[Dict], ps1_res: Optional[Dict], irsa_res: Optional[Dict] = None) -> None:
    """Populate locus.catalog from live or cached Gaia DR3, PS1 DR2, and IRSA ZTF responses."""
    cat = locus.catalog
    cat.queried_live = True

    if gaia_res and gaia_res.get("rows"):
        rows = gaia_res["rows"]
        # Bright star check within 30"
        bright = [row for row in rows if _safe_float(row.get("phot_g_mean_mag")) is not None and float(row["phot_g_mean_mag"]) < 14.0]
        if bright:
            bright.sort(key=lambda x: float(x["phot_g_mean_mag"]))
            cat.bright_star_within_30arcsec = True
            cat.bright_star_min_g = float(bright[0]["phot_g_mean_mag"])
            cat.bright_star_min_sep_arcsec = _safe_float(bright[0].get("sep_arcsec"))
        # Nearest counterpart within 3"
        nearest = rows[0]
        sep = _safe_float(nearest.get("sep_arcsec"))
        if sep is not None and sep <= 3.0:
            cat.gaia_match_sep_arcsec = sep
            cat.gaia_g_mag = _safe_float(nearest.get("phot_g_mean_mag"))
            cat.gaia_bp_rp = _safe_float(nearest.get("bp_rp"))
            plx = _safe_float(nearest.get("parallax"))
            cat.gaia_parallax_mas = plx
            pmra = _safe_float(nearest.get("pmra"))
            pmdec = _safe_float(nearest.get("pmdec"))
            if pmra is not None and pmdec is not None:
                cat.gaia_pm_mas_yr = math.hypot(pmra, pmdec)
            if cat.gaia_g_mag is not None and plx is not None and plx > 0.2:
                dist_pc = 1000.0 / plx
                cat.gaia_abs_g = cat.gaia_g_mag - 5.0 * math.log10(dist_pc / 10.0)

    if ps1_res and ps1_res.get("rows"):
        # Sort by distance if present
        rows = ps1_res["rows"]
        rows.sort(key=lambda x: float(x.get("distance", 99.0)))
        top = rows[0]
        dist_deg = _safe_float(top.get("distance"))
        cat.ps1_match_sep_arcsec = dist_deg * 3600.0 if dist_deg is not None else 0.5
        cat.ps1_g_mag = _safe_float(top.get("gMeanPSFMag"))
        cat.ps1_r_mag = _safe_float(top.get("rMeanPSFMag"))
        cat.ps1_i_mag = _safe_float(top.get("iMeanPSFMag"))
        if cat.ps1_r_mag is not None and cat.ps1_i_mag is not None:
            cat.ps1_r_minus_i = cat.ps1_r_mag - cat.ps1_i_mag
        if cat.ps1_g_mag is not None and cat.ps1_r_mag is not None:
            cat.ps1_g_minus_r = cat.ps1_g_mag - cat.ps1_r_mag

    if irsa_res:
        cat.irsa_n_quiescent_obs = irsa_res.get("n_good_obs")
        cat.irsa_median_mag = irsa_res.get("median_mag")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()
