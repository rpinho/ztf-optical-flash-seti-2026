"""Unblinding pipeline for public ZTF (ANTARES), Gaia DR3, Pan-STARRS DR2, and IRSA ZTF catalogs.

Executes the exact frozen queries in FREEZE.md ONLY AFTER verifying pre-unblinding control gates passed.
Supports --replay to deterministically re-score the cached raw snapshot (for fresh-clone verification).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Tuple

from src.catalog_clients import (
    enrich_catalog_info,
    fetch_antares_alerts,
    fetch_antares_sample,
    parse_antares_locus,
    query_gaia_dr3,
    query_irsa_ztf_lc,
    query_ps1_dr2,
    sha256_file,
)
from src.models import TransientLocus
from src.pipeline import PipelineResult, score_locus

FROZEN_QUERIES = {
    "S1_GENERAL": {
        "n_target": 150,
        "es_query": {
            "query": {
                "bool": {
                    "filter": [
                        {"range": {"properties.num_mag_values": {"gte": 3, "lte": 25}}},
                        {"range": {"properties.num_alerts": {"gte": 6}}},
                        {"range": {"properties.newest_alert_observation_time": {"gte": 60000.0, "lte": 60600.0}}},
                    ]
                }
            }
        },
    },
    "S2_BRIGHT_SPARSE": {
        "n_target": 150,
        "es_query": {
            "query": {
                "bool": {
                    "filter": [
                        {"range": {"properties.num_mag_values": {"gte": 3, "lte": 12}}},
                        {"range": {"properties.num_alerts": {"gte": 8}}},
                        {"range": {"properties.brightest_alert_magnitude": {"lte": 19.5}}},
                        {"range": {"properties.newest_alert_observation_time": {"gte": 60000.0, "lte": 60600.0}}},
                    ]
                }
            }
        },
    },
}


def _verify_control_gates_passed(control_path: Path = Path("results/control_metrics.json")) -> None:
    if not control_path.exists():
        raise RuntimeError(f"Control metrics file missing ({control_path}). Run src/swarm_controls.py first!")
    with open(control_path, "r", encoding="utf-8") as f:
        cm = json.load(f)
    if not cm.get("all_gates_passed", False):
        raise RuntimeError("Pre-unblinding control gates did NOT pass! Aborting unblinding.")


def _fetch_all_live(snapshot_dir: Path) -> Tuple[List[Dict], Dict[str, List[Dict]]]:
    """Fetch frozen ANTARES samples + alert histories and save raw snapshots."""
    snapshot_dir.mkdir(parents=True, exist_ok=True)
    seen: Dict[str, Tuple[Dict, str]] = {}

    for sample_name, spec in FROZEN_QUERIES.items():
        print(f"[unblind] Fetching ANTARES sample {sample_name} (target={spec['n_target']})...", flush=True)
        raw_loci = fetch_antares_sample(spec["es_query"], n_target=spec["n_target"])
        print(f"[unblind]   -> got {len(raw_loci)} loci for {sample_name}", flush=True)
        for obj in raw_loci:
            lid = obj["id"]
            if lid not in seen:
                seen[lid] = (obj, sample_name)

    loci_list = [{"sample": tag, "locus": obj} for obj, tag in seen.values()]
    loci_list.sort(key=lambda x: x["locus"]["id"])

    # Fetch alert histories using at most 3 worker threads
    alerts_by_id: Dict[str, List[Dict]] = {}

    def _fetch_one(item: Dict) -> Tuple[str, List[Dict]]:
        lid = item["locus"]["id"]
        try:
            return lid, fetch_antares_alerts(lid, limit=100)
        except Exception as exc:
            print(f"[unblind] WARN alert fetch failed for {lid}: {exc}", flush=True)
            return lid, []

    print(f"[unblind] Fetching alert histories for {len(loci_list)} unique loci (workers=3)...", flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        for lid, alerts in pool.map(_fetch_one, loci_list):
            alerts_by_id[lid] = alerts

    loci_file = snapshot_dir / "antares_loci.json"
    alerts_file = snapshot_dir / "antares_alerts.json"
    with open(loci_file, "w", encoding="utf-8") as f:
        json.dump(loci_list, f)
    with open(alerts_file, "w", encoding="utf-8") as f:
        json.dump(alerts_by_id, f)

    return loci_list, alerts_by_id


def run_unblinding(replay: bool = False, reuse_antares: bool = False, snapshot_dir: Path = Path("data/raw_snapshot"), output_path: Path = Path("results/unblinded_results.json")) -> Dict:
    _verify_control_gates_passed()

    loci_file = snapshot_dir / "antares_loci.json"
    alerts_file = snapshot_dir / "antares_alerts.json"
    ext_file = snapshot_dir / "external_catalogs.json"

    if replay or (reuse_antares and loci_file.exists() and alerts_file.exists()):
        if not (loci_file.exists() and alerts_file.exists()):
            raise RuntimeError(f"Replay requested but snapshot files missing in {snapshot_dir}")
        with open(loci_file, "r", encoding="utf-8") as f:
            loci_list = json.load(f)
        with open(alerts_file, "r", encoding="utf-8") as f:
            alerts_by_id = json.load(f)
        ext_cache: Dict[str, Dict] = {}
        if replay and ext_file.exists():
            with open(ext_file, "r", encoding="utf-8") as f:
                ext_cache = json.load(f)
    else:
        loci_list, alerts_by_id = _fetch_all_live(snapshot_dir)
        ext_cache = {}

    # Parse all loci
    parsed: List[TransientLocus] = []
    for item in loci_list:
        lid = item["locus"]["id"]
        loc = parse_antares_locus(item["locus"], alerts_by_id.get(lid, []), sample_tag=item["sample"])
        parsed.append(loc)

    # First pass: score Detectors A, B, and initial C (ZTF packet MPC + GEO + PS1 fields)
    pass1_results: List[PipelineResult] = [score_locus(loc) for loc in parsed]

    # Select loci for external Gaia DR3 + Pan-STARRS DR2 live enrichment:
    # ALL A+B survivors + ALL A-only survivors (up to 60) + first 30 audit loci
    to_enrich_ids = set()
    for loc, res in zip(parsed, pass1_results):
        if res.pass_ab:
            to_enrich_ids.add(loc.locus_id)
    a_only_ids = [loc.locus_id for loc, res in zip(parsed, pass1_results) if res.det_a.pass_a and not res.pass_ab]
    to_enrich_ids.update(a_only_ids[:30])
    to_enrich_ids.update(loc.locus_id for loc in parsed[:30])

    if not replay:
        print(f"[unblind] Querying Gaia DR3 + PS1 DR2 for {len(to_enrich_ids)} loci (workers=3)...", flush=True)
        loc_by_id = {loc.locus_id: loc for loc in parsed}

        def _query_ext(lid: str) -> Tuple[str, Dict]:
            loc = loc_by_id[lid]
            gaia_res = None
            ps1_res = None
            try:
                gaia_res = query_gaia_dr3(loc.ra, loc.dec)
            except Exception as exc:
                gaia_res = {"error": str(exc), "rows": []}
            try:
                ps1_res = query_ps1_dr2(loc.ra, loc.dec)
            except Exception as exc:
                ps1_res = {"error": str(exc), "rows": []}
            return lid, {"gaia": gaia_res, "ps1": ps1_res}

        with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
            for lid, payload in pool.map(_query_ext, sorted(to_enrich_ids)):
                ext_cache[lid] = payload

    # Enrich loci from ext_cache and re-score!
    for loc in parsed:
        if loc.locus_id in ext_cache:
            ec = ext_cache[loc.locus_id]
            enrich_catalog_info(loc, ec.get("gaia"), ec.get("ps1"), ec.get("irsa"))

    final_results: List[PipelineResult] = [score_locus(loc) for loc in parsed]

    # For any final A+B+C survivor, also query IRSA ZTF LC for independent quiescent baseline check!
    survivors = [(loc, res) for loc, res in zip(parsed, final_results) if res.pass_all]
    if not replay and survivors:
        print(f"[unblind] Querying IRSA ZTF LC for {len(survivors)} A+B+C survivors...", flush=True)
        for loc, _ in survivors:
            try:
                irsa_res = query_irsa_ztf_lc(loc.ra, loc.dec)
            except Exception as exc:
                irsa_res = {"error": str(exc), "n_good_obs": None, "median_mag": None}
            ext_cache.setdefault(loc.locus_id, {})["irsa"] = irsa_res
            enrich_catalog_info(loc, ext_cache[loc.locus_id].get("gaia"), ext_cache[loc.locus_id].get("ps1"), irsa_res)

    if not replay:
        with open(ext_file, "w", encoding="utf-8") as f:
            json.dump(ext_cache, f)
        manifest = {
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "files": {
                str(p): sha256_file(p)
                for p in (loci_file, alerts_file, ext_file)
                if p.exists()
            },
        }
        with open(snapshot_dir.parent / "manifest.json", "w", encoding="utf-8") as f:
            json.dump(manifest, f, indent=2)

    # Aggregate breakdown statistics
    morph_counts = Counter(r.det_b.morphology_class for r in final_results)
    veto_counts = Counter(flag for r in final_results for flag in r.det_c.veto_flags)
    a_fail_counts = Counter(fr.split("=")[0].split("(")[0] for r in final_results for fr in r.det_a.fail_reasons)
    sample_counts = Counter(loc.source_tag for loc in parsed)

    n_tot = len(final_results)
    summary = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "replay_mode": replay,
        "n_unique_loci": n_tot,
        "sample_counts": dict(sample_counts),
        "n_enriched_gaia_ps1": len(to_enrich_ids),
        "counts": {
            "pass_A": sum(r.det_a.pass_a for r in final_results),
            "pass_B": sum(r.det_b.pass_b for r in final_results),
            "pass_C": sum(r.det_c.pass_c for r in final_results),
            "pass_A_and_B": sum(r.pass_ab for r in final_results),
            "pass_A_and_C": sum(r.pass_ac for r in final_results),
            "pass_B_and_C": sum(r.pass_bc for r in final_results),
            "pass_A_B_C": sum(r.pass_all for r in final_results),
            "pass_A_B_C_orphan": sum(r.pass_all and r.det_c.is_orphan for r in final_results),
        },
        "morphology_breakdown": dict(morph_counts),
        "veto_flag_breakdown": dict(veto_counts),
        "detector_a_fail_breakdown": dict(a_fail_counts),
        "ab_survivors_detailed": [
            {
                **r.to_dict(),
                "ztf_object_id": loc.metadata.get("ztf_object_id"),
                "catalog": {
                    "gaia_match_sep_arcsec": loc.catalog.gaia_match_sep_arcsec,
                    "gaia_g_mag": loc.catalog.gaia_g_mag,
                    "gaia_bp_rp": loc.catalog.gaia_bp_rp,
                    "gaia_pm_mas_yr": loc.catalog.gaia_pm_mas_yr,
                    "bright_star_min_g": loc.catalog.bright_star_min_g,
                    "bright_star_min_sep_arcsec": loc.catalog.bright_star_min_sep_arcsec,
                    "ps1_match_sep_arcsec": loc.catalog.ps1_match_sep_arcsec,
                    "ps1_r_mag": loc.catalog.ps1_r_mag,
                    "ps1_r_minus_i": loc.catalog.ps1_r_minus_i,
                    "irsa_n_quiescent_obs": loc.catalog.irsa_n_quiescent_obs,
                    "irsa_median_mag": loc.catalog.irsa_median_mag,
                },
            }
            for loc, r in zip(parsed, final_results)
            if r.pass_ab
        ],
    }

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Unblind frozen ZTF repeating optical flash search.")
    parser.add_argument("--replay", action="store_true", help="Replay from cached raw snapshot instead of querying live APIs.")
    parser.add_argument("--reuse-antares", action="store_true", help="Reuse cached ANTARES loci/alerts snapshot and query Gaia/PS1/IRSA live.")
    args = parser.parse_args()
    summary = run_unblinding(replay=args.replay, reuse_antares=args.reuse_antares)
    print(json.dumps({k: v for k, v in summary.items() if k != "ab_survivors_detailed"}, indent=2))
    print(f"A+B survivors: {len(summary['ab_survivors_detailed'])}, A+B+C survivors: {summary['counts']['pass_A_B_C']}")


if __name__ == "__main__":
    main()
