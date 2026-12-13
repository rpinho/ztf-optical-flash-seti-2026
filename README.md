# Blind Clean-Room Search for Repeating Fast Optical Flashes in Public ZTF / ANTARES Alerts (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25159909.svg)](https://doi.org/10.5281/zenodo.25159909)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-blue.svg)](LICENSE)

A strictly blind, pre-registered clean-room search for repeating fast optical flashes (optical-SETI laser-beacon candidates and unresolved orphan optical transients) in public Zwicky Transient Facility (ZTF) alerts served via NOIRLab ANTARES, cross-matched against Gaia DR3 and Pan-STARRS DR2.

> **AI-Assistance & Review Disclosure:** Directed by Ricardo Pinho; analysis and independent blind `CLEAN_ROOM` refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.

---

## Key Results at a Glance

### 1. Pre-Unblinding Synthetic Control Swarm (`src/swarm_controls.py`, `seed=20261213`)
All detection thresholds and catalog vetoes were frozen in [`FREEZE.md`](FREEZE.md) prior to acquiring or scoring real sky data.

| Benchmark (`N = 5,000` trials) | Metric | Result | Gate | Status |
| :--- | :--- | ---: | ---: | :--- |
| Synthetic Repeating Beacons (`N = 2,500`) | Detectable TPR (`A+B+C`) | **91.22%** (`2,162 / 2,370`) | `>= 80.0%` | PASS |
| Synthetic Repeating Beacons (`N = 2,500`) | High-SNR TPR (`A+B+C`) | **92.75%** (`1,125 / 1,213`) | `>= 90.0%` | PASS |
| Synthetic Repeating Beacons (`N = 2,500`) | All-injections TPR (`A+B+C`) | **86.48%** (`2,162 / 2,500`) | — | — |
| Combined Null Controls (`N = 2,500`, 5 families × 500) | Combined Null FPR (`A+B+C`) | **0.00%** (`0 / 2,500`) | `<= 1.0%` | PASS |

- **Null families (each 0 / 500 under `A+B+C`):** persistent/scrambled variables, M-dwarf FRED flares, cataclysmic variables (CVs), moving asteroids, and GEO satellite glints / bogus artifacts.
- **Ablation proof (combined null FPR):** `A_only = 55.04%`, `B_only = 12.88%`, `C_only = 49.32%`, `A+B = 8.72%`, `A+C = 22.36%`, `B+C = 2.64%`, **`A+B+C = 0.00%`**.

### 2. Unblinded Public ZTF / ANTARES / Gaia DR3 / Pan-STARRS DR2 Search (`2026-12-13`)
- **Sample:** `200` unique public ZTF alert loci (`150` `S1_GENERAL` + `50` unique `S2_BRIGHT_SPARSE`, MJD 60000–60600); `69` loci enriched with live Gaia DR3 (IRSA TAP) + Pan-STARRS DR2 (MAST), including all `16` pre-enrichment `A+B` survivors.
- **Frozen Pipeline Stage Counts:**
  - `pass_A` (stationarity, multi-night recurrence, intermittency): **53 / 200**
  - `pass_B` (sharp-pulse morphology & real-bogus quality): **28 / 200**
  - `pass_C` (catalog, solar-system, & GEO-belt vetoes): **`<= 138 / 200`** *(upper bound because 69 / 200 loci were externally enriched; see [`GRIEF.md`](GRIEF.md))*
  - `pass_A_and_B`: **10 / 200** *(16 pre-enrichment → 10 post-enrichment due to Detector B reading `red_host` Gaia/PS1 colors; disclosed in [`GRIEF.md`](GRIEF.md))*
  - `pass_A_B_C` (frozen pipeline, exact): **2 / 200**
  - `pass_A_B_C_orphan` (exact): **0 / 200**
- **Post-Unblinding Physical Vetting of the 2 Frozen `A+B+C` Survivors:**
  1. **`ANT20205slmg` (`ZTF17aabitnn`, RA = 79.2275°, Dec = +37.3197°)** — **REJECTED.** 17 positive-difference detections span `18.146–19.456 mag` (median `18.901 mag` = **2.76%** fractional flux change on a bright Galactic-plane star with Gaia `G = 15.406`, PS1 `r = 15.001` at `0.33"`), plus 1 early pre-DRB 2018 outlier (`MJD 58436.376`, `mag = 15.927`, `rb = 0.537`, `drb = None`).
  2. **`ANT2021cmeky` (`ZTF19adevymx`, RA = 83.1326°, Dec = +36.1332°)** — **REJECTED.** 4 positive-difference detections span `18.65–19.24 mag` (**5.23%** median fractional flux residual on a Galactic-plane G/K star with Gaia `G = 15.781`, PS1 `r = 15.807` at `0.63"`).
- **Final Vetted Repeating-Flash / Orphan Optical Transient Yield:** **0 / 200** (empirical pre-contrast-veto difference-image residual FPR `2 / 200 = 1.0%` vs. synthetic-null FPR `0.00%`).

---

## Candid Limitations & Referee Audit

No frozen thresholds or detector files were modified after unblinding. Every discovered failure mode, spec-vs-code discrepancy, and sample-scope caveat is documented openly in:
- [`FREEZE.md`](FREEZE.md) — Pre-registered search protocol and pass gates
- [`ASSUMPTIONS.md`](ASSUMPTIONS.md) — Explicit physical assumptions and counterexamples (including high-inclination Molniya/GSO glints)
- [`GRIEF.md`](GRIEF.md) — Harsh self-critique, difference-image fractional-flux artifact analysis, B/C `red_host` coupling, easy-null caveat, and Galactic-plane sample bias
- [`REFEREE_R1.md`](REFEREE_R1.md) & [`REFEREE_R2.md`](REFEREE_R2.md) — Independent blind `CLEAN_ROOM` referee reports (R2 verdict: **`ACCEPT`**)

---

## Bit-for-Bit Offline Reproduction

All raw public API snapshots (`data/raw_snapshot/*.json`, 38 MB total) and SHA-256 checksums (`data/manifest.json`) are included so every number can be reproduced offline without live network calls:

```bash
python3 -m venv .venv
.venv/bin/pip install -e .

# 1. Run unit & regression tests (8 / 8)
.venv/bin/pytest -v

# 2. Reproduce pre-unblinding synthetic control swarm (5,000 trials, seed=20261213)
.venv/bin/python -m src.swarm_controls

# 3. Reproduce assumptions & counterexample checks
.venv/bin/python -m src.assumptions_verify

# 4. Replay unblinded scoring bit-for-bit from cached SHA-256-verified snapshots
.venv/bin/python -m src.unblind_real --replay
```

---

## Repository Layout

- `src/detector_a_recurrence.py` — Detector A: astrometric stationarity, multi-night recurrence, intermittency, runs test, Lomb-Scargle alias checks
- `src/detector_b_morphology.py` — Detector B: real-bogus/PSF quality, episode clustering, sharp-pulse vs. FRED/CV/SN classification
- `src/detector_c_veto.py` — Detector C: MPC solar-system, Palomar GEO-belt/anti-solar glint, Gaia DR3, and Pan-STARRS DR2 vetoes
- `src/pipeline.py` — Joint `A+B+C` pipeline orchestrator
- `src/swarm_controls.py` — 5,000-trial pre-unblinding injection & null-control benchmark
- `src/unblind_real.py` — Live ANTARES/Gaia/PS1 unblinding and deterministic `--replay` scorer
- `src/assumptions_verify.py` — Quantitative assumption & counterexample verification
- `tests/test_detectors.py` — Unit and permanent regression tests
- `data/manifest.json` & `data/raw_snapshot/` — SHA-256-checksummed public ZTF/ANTARES/Gaia/PS1 snapshots
- `results/*.json` — Frozen control metrics, assumption verification, and unblinded scoring outputs

---

## Citation & License

- **Zenodo DOI:** [10.5281/zenodo.25159909](https://doi.org/10.5281/zenodo.25159909) (Concept DOI: [10.5281/zenodo.25159908](https://doi.org/10.5281/zenodo.25159908))
- **Citation:** Pinho, R. (2026). *Blind Clean-Room Search for Repeating Fast Optical Flashes in Public ZTF / ANTARES Alerts (2026)* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25159909
- **Code:** MIT License
- **Documentation, reports, and data snapshots:** CC-BY-4.0
- See [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff).
