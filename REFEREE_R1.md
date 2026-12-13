# REFEREE_R1.md — Independent CLEAN_ROOM Audit

**Target Repository:** `rpinho/ztf-optical-flash-seti-2026`  
**Audited Commit:** `3498baa` (`Record fresh-clone bit-for-bit verification PASS in STATUS.md`)  
**Freeze Commit:** `358a4dd`  
**Audit Date (UTC):** 2026-12-13  

## VERDICT: MINOR REVISION

The core scientific execution, pre-unblinding freeze discipline, bit-for-bit reproducibility, and candid post-unblinding vetting (`0 / 200` final repeating-flash yield) are **sound and verified**, with **zero FATAL flaws**. However, **bare `pytest` fails** out of the box due to missing import-path/packaging configuration, there is no dependency manifest (`pyproject.toml` / `requirements.txt`), and several minor specification/coupling caveats should be documented or fixed cleanly before archival release.

---

## 1. Independent Verification Receipts

| Check | Command / Source | Observed Result | Status |
| :--- | :--- | :--- | :--- |
| Freeze integrity (`358a4dd..3498baa`) | `git diff --stat 358a4dd..3498baa -- src/detector_*.py src/pipeline.py FREEZE.md` | Empty diff (0 lines changed post-freeze) | **PASS** |
| Raw snapshot SHA-256 (`data/manifest.json`) | Verified all 3 JSON snapshots (`antares_loci.json`, `antares_alerts.json`, `external_catalogs.json`) | 3 / 3 SHA-256 checksums match | **PASS** |
| Bare `pytest` | `.venv/bin/pytest -v` | **Exit code 2**: `ModuleNotFoundError: No module named 'src'` at `tests/test_detectors.py:12` | **FAIL (MINOR-1)** |
| Module-invoked `pytest` | `.venv/bin/python -m pytest -v` | **8 / 8 PASSED** in 2.33 s | **PASS** |
| 5,000-trial control swarm (`seed=20261213`) | Re-ran `src.swarm_controls.run_control_swarm()` | **Bit-for-bit identical** to `results/control_metrics.json` (`91.22%` detectable TPR = `2,162/2,370`; `92.75%` high-SNR TPR = `1,125/1,213`; `0.00%` combined null FPR = `0/2,500`) | **PASS** |
| 200-locus unblinded replay | Re-ran `src.unblind_real.run_unblinding(replay=True)` | **Bit-for-bit identical** to `results/unblinded_results.json` (`A=53`, `B=28`, `C=138`, `AB=10`, `ABC=2`, `orphan=0`) | **PASS** |
| Survivor raw-data audit | Inspected `antares_alerts.json` + `external_catalogs.json` for `ANT20205slmg` & `ANT2021cmeky` | Confirmed both are low-amplitude difference-image residuals on $G = 15.41$ / $15.78$ Galactic-plane stars (`2.76%` and `5.23%` median $\Delta F / F$ vs PS1 $r$) -> **0 / 200** vetted yield | **PASS** |

---

## 2. FATAL Issues

**None.** No post-unblinding threshold tampering, data fabrication, or invalidation of the `0 / 200` vetted yield was found.

---

## 3. MINOR Issues

### MINOR-1: Bare `pytest` Fails (`ModuleNotFoundError: No module named 'src'`) and Missing Dependency Manifest
- **Receipt:** Running `.venv/bin/pytest -v` in the repo root exits with code 2 (`tests/test_detectors.py:12: from src.assumptions_verify import verify_all_assumptions -> ModuleNotFoundError: No module named 'src'`). Only `.venv/bin/python -m pytest` passes (`8/8`).
- **Root Cause:** The repository lacks `pyproject.toml`, `pytest.ini`, or `tests/conftest.py` configuring `pythonpath = ["."]`, and lacks any `pyproject.toml` or `requirements.txt` pinning runtime dependencies (`numpy`, `scipy`, `astropy`, `requests`, `antares-client`, `pytest`) for independent fresh-clone environment reconstruction.
- **Required Fix:** Add a minimal `pyproject.toml` specifying project dependencies and `[tool.pytest.ini_options] pythonpath = ["."]` so bare `pytest` passes `8/8` without `PYTHONPATH=.` or `python -m pytest`.

### MINOR-2: Specification vs. Implementation Drift in Detector C
- **Receipt 1 (Moving-object rate):** `FREEZE.md:74` states Detector C rejects *"valid `ztf_ssnamenr` ... with `ztf_ssdistnr <= 15.0"`, OR moving-object rate `> 0.25"/hr`"*. However, `src/detector_c_veto.py:99-107` implements **only** `mpc_match` (`ssnamenr`/`ssdistnr <= 15.0"`), with no sky-motion check. As a result, `results/control_metrics.json:80` shows `null_asteroid` has `C_only = 0.234` (uncataloged synthetic asteroids pass Detector C and are rejected solely by Detector A's `0.50"/hr` cut).
- **Receipt 2 (Palomar GEO belt declination constant):** `FREEZE.md:76` and `src/detector_c_veto.py:34` cite $\delta_{\text{GEO}} = -5.39^\circ$, whereas `compute_palomar_geo_belt_dec_deg()` (`src/detector_c_veto.py:21-31`) evaluates to `-5.4400°` (as correctly reported in `ASSUMPTIONS.md:11` and `results/assumptions_verification.json:3`).
- **Action:** Disclose both discrepancies in `GRIEF.md` (do not silently alter frozen Detector C logic post-unblinding).

### MINOR-3: Partial External-Catalog Enrichment (69 / 200) and Detector B / Detector C Coupling
- **Receipt 1 (`pass_C = 138/200` is an upper bound):** `src/unblind_real.py:150-156` enriches only `69 / 200` loci with live Gaia DR3 + Pan-STARRS DR2 (`pass1` A+B survivors + 30 A-only + first 30 loci). The remaining `131 / 200` loci were never queried for Gaia M-dwarf, Gaia high-PM, Gaia bright-star ghost, or PS1 `r - i` color vetoes. Thus `pass_C = 138/200` (`STATUS.md:29`) is an **upper bound** on the full-sample Detector C pass count. Because all `16` `pass1` A+B survivors *were* enriched, `pass_A_B_C = 2/200` is unaffected.
- **Receipt 2 (Detector B reads Detector C's external catalogs):** `src/detector_b_morphology.py:212-218` uses `locus.catalog.gaia_bp_rp > 1.8` and `locus.catalog.ps1_r_minus_i > 0.6` (`red_host`) to trigger `is_red_fred`, breaking strict independence between Detector B (light-curve morphology) and Detector C (external catalogs). On the 200 real loci, `pass1` (pre-enrichment) yielded `16` A+B survivors, of which `6` (`ANT2018nbkms`, `ANT2019c7ypo`, `ANT2019lmz2s`, `ANT2020pyxm4`, `ANT2021hrifo`, `ANT2021ltai4`) were dropped by Detector B only *after* Gaia/PS1 enrichment (reducing `pass_A_and_B` to `10`).
- **Action:** Explicitly qualify `pass_C = 138/200` and `pass_A_and_B = 10/200` in `STATUS.md` / `GRIEF.md` as conditioned on the 69-locus Gaia/PS1 enrichment subset, and note the Detector B/C catalog coupling for v2.

### MINOR-4: Synthetic Control Optimism / Easy-Null Regime
- **Receipt:** The `0.00%` (`0 / 2,500`) combined null FPR in `results/control_metrics.json:43` relies on synthetic null generators (`src/swarm_controls.py`) that stay well inside rejection regions:
  - `make_null_mdwarf_fred` (`src/swarm_controls.py:268-277`) assigns `gaia_bp_rp in [2.0, 3.4]`, `gaia_abs_g in [9.0, 13.5]`, `ps1_r_minus_i in [0.8, 1.8]` to 100% of realizations (`C_only = 0.0`).
  - `make_null_cv_outburst` (`src/swarm_controls.py:290-293`) deterministically injects 3 epochs at `[s+0.2, s+1.2, s+min(2.4, dur-0.3)]` into every outburst, guaranteeing `max_ep_span >= 2.2 d > 1.80 d` (`B_only = 0.0`) and omitting sparsely sampled CVs.
  - `make_null_persistent_scrambled` (`src/swarm_controls.py:159-204`) simulates total apparent magnitude rather than difference-image flux residuals on bright stars — the exact artifact class that produced both real A+B+C false positives (already candidly disclosed in `GRIEF.md:13`).
- **Action:** No rerun needed for v1, but keep the distinction between synthetic-null FPR (`0.00%`) and empirical ZTF difference-image residual FPR (`2 / 200 = 1.0%` prior to quiescent-contrast vetting) front and center.

### MINOR-5: Sample Size, Selection Bias, and Precision on `ANT20205slmg`
- **Receipt 1 (Sample size & bias):** `200` ZTF alert loci (`150` `S1_GENERAL` + `50` unique `S2_BRIGHT_SPARSE`) fetched via unsorted ANTARES default ES order (`src/catalog_clients.py:57-76`) represent a tiny, Galactic-plane-biased proof-of-methodology sample, not a full-sky optical SETI rate limit (properly acknowledged in `GRIEF.md:21-24`).
- **Receipt 2 (`ANT20205slmg` outlier):** `GRIEF.md:10` states `ANT20205slmg`'s 18 detections have $m_{\text{diff}} \approx 18.6\text{--}19.1\text{ mag}$. Raw snapshot inspection shows 17 detections span `18.146–19.456 mag` (median `18.901`, `2.76%` of PS1 $r = 15.001$), while one early pre-DRB 2018 detection (`MJD 58436.376`, `rb = 0.537`, `drb = None`) has `mag = 15.927` (which inflated Detector A's `delta_mag_contrast = 4.07`). This strengthens the artifact rejection and should be noted accurately in `GRIEF.md`.
- **Receipt 3 (IRSA ZTF LC timeouts):** Both A+B+C survivors logged `Read timed out (read timeout=25)` on IRSA ZTF LC (`external_catalogs.json`), leaving `irsa_n_quiescent_obs = None` (properly disclosed in `GRIEF.md:37`).
