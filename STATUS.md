# STATUS.md — Blind Repeating Fast Optical Flash Search

**Last Updated (UTC):** 2026-12-13T16:17:00Z  
**Phase:** COMPLETE — R1 MINOR REVISIONS ADDRESSED, BARE PYTEST + FRESH-CLONE VERIFIED (BIT-FOR-BIT IDENTICAL)

---

## 1. Pre-Unblinding Control Swarm (`src/swarm_controls.py`, seed=20261213, committed at `358a4dd`)
- **Synthetic Repeating Beacon Injections:** `N = 2,500` (`2,370` detectable, `1,213` high-SNR)
  - Detectable TPR (`A+B+C`): **91.22%** (`2,162 / 2,370`, gate `>= 80.0%`: PASS)
  - High-SNR TPR (`A+B+C`): **92.75%** (`1,125 / 1,213`, gate `>= 90.0%`: PASS)
  - All-injections TPR (`A+B+C`): **86.48%** (`2,162 / 2,500`)
- **Null Controls:** `N = 2,500` (500 per family across 5 independent null families)
  - Combined Null FPR (`A+B+C`): **0.00% (0 / 2,500)** (gate `<= 1.0%`: PASS)
  - Persistent/scrambled variables FPR: **0.00% (0 / 500)**
  - M-dwarf FRED flares FPR: **0.00% (0 / 500)**
  - Cataclysmic Variables (CVs) FPR: **0.00% (0 / 500)**
  - Moving asteroids FPR: **0.00% (0 / 500)**
  - GEO satellite glints & bogus/CR/ghost artifacts FPR: **0.00% (0 / 500)**
- **Ablation Proof:**
  - `A_only`: 55.04% null FPR | `B_only`: 12.88% | `C_only`: 49.32%
  - `A+B`: 8.72% | `A+C`: 22.36% | `B+C`: 2.64% | **`A+B+C`: 0.00%**

## 2. Unblinded Public ZTF / ANTARES / Gaia DR3 / Pan-STARRS DR2 Results (`2026-12-13T16:07:03Z`)
- **Sample:** `200` unique public ZTF alert loci (`150` `S1_GENERAL` + `50` unique `S2_BRIGHT_SPARSE`, MJD 60000–60600); `69` loci enriched with live Gaia DR3 (IRSA TAP) + Pan-STARRS DR2 (MAST).
- **Stage Counts:**
  - `pass_A`: **53 / 200**
  - `pass_B`: **28 / 200**
  - `pass_C`: **<= 138 / 200** *(upper bound: 69 / 200 loci were enriched with live Gaia DR3 + Pan-STARRS DR2; all 16 pre-enrichment A+B survivors were enriched)*
  - `pass_A_and_B`: **10 / 200** *(16 pre-enrichment -> 10 post-enrichment due to Detector B reading `red_host` Gaia/PS1 colors; disclosed in `GRIEF.md`)*
  - `pass_A_B_C` (frozen pipeline, exact): **2 / 200**
  - `pass_A_B_C_orphan` (exact): **0 / 200**
- **Morphology Breakdown (Detector B):** `BOGUS_ARTIFACT = 142`, `SHARP_PULSE = 28`, `CV_OUTBURST = 10`, `FRED_FLARE = 6`, `PERSISTENT_VAR = 6`, `SINGLE_FLASH = 6`, `SN_SLOW = 2`.
- **Catalog / Physical Veto Breakdown (Detector C):** `GAIA_M_DWARF_HOST = 30`, `PS1_RED_FLARE_STAR = 24`, `MPC_SOLAR_SYSTEM_MATCH = 17`, `BRIGHT_STAR_GHOST = 11`, `GEO_BELT_CORE = 3`, `GAIA_HIGH_PM_STAR = 2`, `ANTI_SOLAR_GLINT_CONE = 1`.
- **Referee Vetting of the 2 Frozen A+B+C Survivors (see `GRIEF.md`):**
  - `ANT20205slmg` (`ZTF17aabitnn`, `RA=79.2275°, Dec=+37.3197°`): **REJECTED** — 17 positive detections span `18.146–19.456 mag` (median `18.901` = `2.76%` of PS1 $r = 15.001$) on a bright Galactic-plane star (`Gaia G = 15.406` at `0.33"`), plus 1 early pre-DRB 2018 outlier (`MJD 58436.376`, `mag = 15.927`, `rb = 0.537`, `drb = None`).
  - `ANT2021cmeky` (`ZTF19adevymx`, `RA=83.1326°, Dec=+36.1332°`): **REJECTED** — `5.23%` median difference-image flux residual (`m_diff = 18.65–19.24`) on a Galactic-plane G/K star (`Gaia G = 15.781`, `PS1 r = 15.807` at `0.63"`).
- **Final Vetted Technosignature / Orphan Optical Flash Yield:** **0 / 200** (empirical pre-contrast-veto FPR `2/200 = 1.0%` vs synthetic-null FPR `0.00%`; see `GRIEF.md`).

## 3. Pytest & Fresh-Clone Status
- `pyproject.toml`: Added runtime dependency manifest and `[tool.pytest.ini_options] pythonpath = ["."]`.
- Bare `.venv/bin/pytest -v`: **8 / 8 PASSED** (no `PYTHONPATH=.` required; includes permanent regression tests for Bugs 1, 2, 4, and 5).
- Fresh-clone verification (`git clone` -> clean `.venv` -> bare `.venv/bin/pytest -v` + `swarm_controls.py` + `assumptions_verify.py` + `unblind_real.py --replay`): **PASSED (100% bit-for-bit identical; frozen detector diff `358a4dd..HEAD` remains empty).**
