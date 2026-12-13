# REFEREE_R2.md — Scoped R2 Verification Audit

**Target Repository:** `rpinho/ztf-optical-flash-seti-2026`  
**Audited Commit:** `898458a` (`Address REFEREE_R1 MINOR-1..5: add pyproject.toml (bare pytest + deps), update GRIEF.md and STATUS.md disclosures`)  
**Freeze Commit:** `358a4dd`  
**Audit Date (UTC):** 2026-12-13  

## VERDICT: ACCEPT

All five `MINOR` items raised in `REFEREE_R1.md` have been cleanly resolved in commit `898458a` without modifying any frozen detector, pipeline, or `FREEZE.md` threshold.

---

## R1 -> R2 Resolution Checklist

| Item | Verification Receipt | Status |
| :--- | :--- | :--- |
| **Freeze Integrity** | `git diff --stat 358a4dd..898458a -- src/detector_*.py src/pipeline.py FREEZE.md` is empty (`0` lines modified). | **PASS** |
| **MINOR-1** (Bare `pytest` & dependency manifest) | `pyproject.toml` added (`L1-22`) with runtime dependencies and `[tool.pytest.ini_options] pythonpath = ["."]`, `testpaths = ["tests"]`. Bare `.venv/bin/pytest -v` now collects via `pyproject.toml` and passes **8 / 8** in `2.21 s`. | **RESOLVED** |
| **MINOR-2** (Detector C spec vs. implementation drift) | `GRIEF.md` Section 2 (`L21-24`) explicitly discloses both the omitted `> 0.25"/hr` motion check in `detector_c_veto.py` (`null_asteroid C_only = 0.234`) and the `-5.39°` comment vs. `-5.4400°` exact runtime evaluation, without retroactive code tampering. | **RESOLVED** |
| **MINOR-3** (Partial 69/200 enrichment & B/C coupling) | `GRIEF.md` Section 3 (`L28-31`) and `STATUS.md` (`L29-32`) qualify `pass_C <= 138 / 200` as an upper bound, document the `16 -> 10` Detector B/C `red_host` coupling (naming all 6 reclassified loci), and confirm `pass_A_B_C = 2 / 200` and `pass_A_B_C_orphan = 0 / 200` are exact. | **RESOLVED** |
| **MINOR-4** (Easy-null synthetic control caveat) | `GRIEF.md` Section 4 (`L35-42`) and `STATUS.md` (`L38`) explicitly distinguish synthetic-null FPR (`0.00%`, `0 / 2,500`) from empirical pre-contrast-veto ZTF difference-image residual FPR (`1.0%`, `2 / 200`). | **RESOLVED** |
| **MINOR-5** (Sample bias & `ANT20205slmg` precision) | `GRIEF.md` Section 1 (`L10`), Section 5 (`L48-50`), and `STATUS.md` (`L36`) accurately report `ANT20205slmg`'s 17 detections (`18.146–19.456`, median `18.901`, `2.76%` of PS1 $r = 15.001$) plus the 1 pre-DRB 2018 outlier (`MJD 58436.376`, `mag = 15.927`, `rb = 0.537`, `drb = None`), alongside the 200-locus Galactic-plane sample scope and IRSA ZTF LC timeouts. | **RESOLVED** |

---

## Final Summary

- **Pre-unblinding controls (`seed=20261213`, 5,000 trials):** `91.22%` detectable TPR (`2,162 / 2,370`), `92.75%` high-SNR TPR (`1,125 / 1,213`), `0.00%` synthetic-null FPR (`0 / 2,500`), verified bit-for-bit.
- **Unblinded ZTF/ANTARES/Gaia/PS1 search (200 loci):** `A=53`, `B=28`, `C<=138`, `AB=10` (16 pre-enrichment), `ABC=2` (`ANT20205slmg` and `ANT2021cmeky`, both verified as `2.76%` and `5.23%` difference-image residuals on $G=15.41$–$15.78$ Galactic-plane stars) -> **0 / 200** final vetted repeating-flash yield.
- **Verification:** Bare `.venv/bin/pytest -v` passes `8 / 8`; SHA-256 snapshot integrity and bit-for-bit replay verified.

**FINAL VERDICT: ACCEPT**
