# LAUNCH_FACTS.md — Verified Facts for Public Release & Communications

- **Repository:** `https://github.com/rpinho/ztf-optical-flash-seti-2026`
- **Zenodo DOI:** `https://doi.org/10.5281/zenodo.25159909` (Concept DOI: `https://doi.org/10.5281/zenodo.25159908`, Record: `https://zenodo.org/record/25159909`)
- **Date (UTC):** 2026-12-13
- **Referee Status:** Independent blind `CLEAN_ROOM` R2 **`ACCEPT`** (`REFEREE_R2.md`). Not externally peer-reviewed.
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind `CLEAN_ROOM` refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.

## Exact Verified Numbers

### Pre-Unblinding Controls (`seed=20261213`, `5,000` trials)
- Synthetic repeating beacon injections: `2,500` total (`2,370` detectable, `1,213` high-SNR)
  - Detectable recovery (`A+B+C`): **91.22%** (`2,162 / 2,370`)
  - High-SNR recovery (`A+B+C`): **92.75%** (`1,125 / 1,213`)
  - All-injections recovery (`A+B+C`): **86.48%** (`2,162 / 2,500`)
- Synthetic null controls: `2,500` total (`500` each across 5 families: persistent/scrambled variables, M-dwarf FRED flares, CVs, moving asteroids, GEO satellite glints & artifacts)
  - Combined synthetic-null false-positive rate (`A+B+C`): **0.00%** (`0 / 2,500`)

### Unblinded Public ZTF / ANTARES / Gaia DR3 / Pan-STARRS DR2 Search
- Sample: `200` unique public ZTF alert loci (`150` `S1_GENERAL` + `50` unique `S2_BRIGHT_SPARSE`, MJD 60000–60600); `69 / 200` enriched with live Gaia DR3 + Pan-STARRS DR2 (including all `16` pre-enrichment `A+B` survivors).
- Frozen pipeline counts:
  - `pass_A = 53 / 200`
  - `pass_B = 28 / 200`
  - `pass_C <= 138 / 200` (upper bound due to 69 / 200 external enrichment)
  - `pass_A_and_B = 10 / 200` (16 pre-enrichment → 10 post-enrichment)
  - `pass_A_B_C = 2 / 200` (exact)
  - `pass_A_B_C_orphan = 0 / 200` (exact)
- The 2 frozen `A+B+C` survivors were **both rejected** upon physical quiescent-contrast vetting:
  - `ANT20205slmg` (`ZTF17aabitnn`, Auriga): `2.76%` median difference-image flux residual on a bright star (`Gaia G = 15.406`, `PS1 r = 15.001` at `0.33"`), plus 1 pre-DRB 2018 outlier (`MJD 58436.376`, `mag = 15.927`, `rb = 0.537`, `drb = None`).
  - `ANT2021cmeky` (`ZTF19adevymx`, Auriga): `5.23%` median difference-image flux residual on a bright Galactic-plane G/K star (`Gaia G = 15.781`, `PS1 r = 15.807` at `0.63"`).
- **Final vetted repeating-flash / orphan yield:** **0 / 200**
- **Key methodological lesson:** Synthetic null controls that model total star brightness instead of difference-image subtraction residuals achieved `0.00%` FPR (`0 / 2,500`), whereas real ZTF sky data exposed a `1.0%` (`2 / 200`) pre-contrast-veto residual false-positive mode on bright Galactic-plane stars.

## Claim Boundaries (Do Not Overstate)
- This is a `200`-locus proof-of-methodology sample heavily weighted toward active Galactic-plane ZTF strips, **not** a full-sky optical SETI upper limit.
- ZTF `30 s` exposures dilute sub-second pulses, and `num_mag_values >= 3` excludes single-flash orphans by construction.
- High-inclination Molniya/GSO satellite glints (`|Dec| > 15°`) are not vetoed by the Palomar GEO-belt cut (`Dec = -5.44° ± 2.5°`).
