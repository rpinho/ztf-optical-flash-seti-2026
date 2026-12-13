# GRIEF.md — Harsh Referee Critique of Our Own Blind Optical Flash Search

This document attacks our own pipeline, controls, and unblinded results (`results/unblinded_results.json`) as the harshest astronomical referee would, and incorporates all disclosures from the independent `REFEREE_R1.md` audit. Per `FREEZE.md` Section 5, no frozen detector thresholds or `FREEZE.md` definitions were altered after unblinding; every failure mode, specification discrepancy, and coupling caveat discovered post-unblinding is disclosed candidly below.

---

## 1. Fatal Post-Unblinding Artifact Mode: Difference-Image Small-Amplitude Residuals on Bright Stars

**The Critique:** Two real ZTF loci (`ANT20205slmg` / `ZTF17aabitnn` and `ANT2021cmeky` / `ZTF19adevymx`) survived the frozen A+B+C pipeline (`pass_A_B_C = 2`), yet **neither is a genuine fast optical flash or beacon!**
- `ANT20205slmg` (`RA=79.2275°, Dec=+37.3197°`, Auriga, Galactic latitude $b \approx +0.4^\circ$): sits $0.33''$ from a bright $G = 15.406\text{ mag}$ ($r_{\text{PS1}} = 15.001\text{ mag}$) star. Across its 18 positive-difference detections, **17 detections span $m_{\text{diff}} = 18.146\text{--}19.456\text{ mag}$** (median $18.901\text{ mag}$ = **$2.76\%$ fractional flux change** vs PS1 $r = 15.001\text{ mag}$), while **1 early pre-DRB 2018 outlier** (`MJD 58436.376`, `mag = 15.927`, `rb = 0.537`, `drb = None`) inflated Detector A's `delta_mag_contrast = 4.07`. In addition, $14.3\%$ of all alerts were negative-difference subtractions (`frac_pos_diff = 0.857`) and `drb` bounced between `0.026` and `0.99`.
- `ANT2021cmeky` (`RA=83.1326°, Dec=+36.1332°`, Auriga, $b \approx +1.9^\circ$): sits $0.63''$ from a $G = 15.781\text{ mag}$ ($r_{\text{PS1}} = 15.807\text{ mag}$) G/K star (`BP-RP = 1.18`), while its 4 difference-image detections span $m_{\text{diff}} = 18.65\text{--}19.24\text{ mag}$ — only a **$5.23\%$ median fractional flux change** ($\Delta F / F_\star \approx 0.0523$).

**Why our Pre-Unblinding Controls Missed This:** Our 2,500 null controls modeled persistent variable stars using *total* apparent magnitude (`mag_obs`), NOT **ZTF difference-image residual magnitude** ($m_{\text{diff}} = m_\star - 2.5\log_{10}(\Delta F / F_\star)$) on a $15\text{ mag}$ star where a $3\%\text{--}5\%$ stellar pulsation or PSF-subtraction residual produces sporadic $m_{\text{diff}} \approx 19\text{ mag}$ alerts!

**Honest Verdict:** Both A+B+C survivors are rejected on physical fractional-flux grounds. True unblinded repeating-flash yield = **0 / 200** (`0` orphans, `0` high-amplitude host-star flashes).

**Fix for a Future v2 Freeze (NOT applied retroactively):** Require a **quiescent-contrast gate** in Detector C: if a Gaia/PS1 star exists within $2.0''$, require the flash difference magnitude to satisfy $m_{\text{diff}} \le m_{\text{host}} + 0.5$ ($\Delta F / F_\star \ge 0.63$, i.e., a true $\ge 60\%$ flare/flash, not a $3\%$ subtraction residual).

---

## 2. FREEZE.md vs. Implementation Errata (Disclosed Without Retroactive Tampering)

1. **Detector C Moving-Object Rate Check (`FREEZE.md:74` vs `src/detector_c_veto.py:99-107`):** `FREEZE.md` stated that Detector C rejects valid `ztf_ssnamenr` (`ssdistnr <= 15.0"`) *OR* moving-object rate `> 0.25"/hr`. In the frozen implementation (`358a4dd`), `src/detector_c_veto.py` implements **only** the `mpc_match` check (`ssnamenr`/`ssdistnr <= 15.0"`), with no sky-motion calculation. Consequently, uncataloged synthetic asteroids in `null_asteroid` pass Detector C alone (`C_only = 0.234`) and are rejected exclusively by Detector A's `0.50"/hr` intra-night and `0.05"/day` multi-day motion cuts (`A_only = 0.000`, `A_B_C = 0.000`).
2. **Palomar GEO Belt Declination Constant (`FREEZE.md:76` vs `compute_palomar_geo_belt_dec_deg()`):** `FREEZE.md` and an inline comment in `src/detector_c_veto.py:34` cited an approximate value $\delta_{\text{GEO}} \approx -5.39^\circ$, whereas `compute_palomar_geo_belt_dec_deg()` (using exact Palomar elevation $h = 1.706\text{ km}$ and $R_\oplus = 6378.137\text{ km}$) evaluates to **`-5.4400°`** at runtime (as correctly reported in `ASSUMPTIONS.md` and `results/assumptions_verification.json`).

---

## 3. Partial External-Catalog Enrichment (69 / 200) & Detector B / Detector C Coupling

1. **`pass_C = 138 / 200` is an Upper Bound:** `src/unblind_real.py` enriched `69 / 200` real ZTF loci with live Gaia DR3 + Pan-STARRS DR2 queries (all `16` pre-enrichment `pass1` A+B survivors, plus `30` A-only loci and the first `30` audit loci). The remaining `131 / 200` loci were never queried against Gaia DR3 or PS1 DR2 externally, so `pass_C = 138 / 200` is strictly an **upper bound** on the full-sample Detector C pass count. Because all `16` pre-enrichment A+B survivors *were* enriched, **`pass_A_B_C = 2 / 200` and `pass_A_B_C_orphan = 0 / 200` are exact**.
2. **Detector B / Detector C Catalog Coupling:** `src/detector_b_morphology.py` reads `locus.catalog.gaia_bp_rp > 1.8` and `locus.catalog.ps1_r_minus_i > 0.6` (`red_host`) inside `is_red_fred`, breaking strict independence between Detector B (light-curve morphology) and Detector C (external catalogs). On the 200 real loci, pre-enrichment `pass1` yielded `16` A+B survivors, of which `6` M-dwarf hosts (`ANT2018nbkms`, `ANT2019c7ypo`, `ANT2019lmz2s`, `ANT2020pyxm4`, `ANT2021hrifo`, `ANT2021ltai4`) were reclassified by Detector B only *after* Gaia/PS1 enrichment (reducing `pass_A_and_B` from `16` to `10`). A future v2 freeze should keep Detector B strictly light-curve-only and isolate all Gaia/PS1 host cuts inside Detector C.

---

## 4. Synthetic Control Optimism ("Easy-Null" Caveat)

The `0.00%` (`0 / 2,500`) combined null FPR in `results/control_metrics.json` reflects synthetic null families (`src/swarm_controls.py`) that lie comfortably inside our rejection boundaries:
- `make_null_mdwarf_fred` assigns red Gaia/PS1 host properties (`BP-RP in [2.0, 3.4]`, `M_G in [9.0, 13.5]`, `r - i in [0.8, 1.8]`) to 100% of realizations (`C_only = 0.000`).
- `make_null_cv_outburst` deterministically injects 3 consecutive-night detections (`[s+0.2, s+1.2, s+min(2.4, dur-0.3)]`) into every outburst, guaranteeing `max_ep_span >= 2.2 d > 1.80 d` (`B_only = 0.000`) and omitting sparsely sampled CVs.
- `make_null_persistent_scrambled` models total apparent magnitude rather than difference-image fractional-flux residuals on bright stars.

Accordingly, one must distinguish the **synthetic-null FPR (`0.00%`, `0 / 2,500`)** from the **empirical ZTF difference-image residual FPR (`1.0%`, `2 / 200`)** observed prior to quiescent-contrast vetting.

---

## 5. Sample Size, Selection Bias, and Observational Coverage Gaps

- **Small, Galactic-Plane-Biased Footprint (`N = 200` loci):** Our frozen `S1_GENERAL` (150) + `S2_BRIGHT_SPARSE` (50 unique) sample fetched via unsorted ANTARES default ES order represents a small proof-of-methodology sample heavily weighted toward active Galactic-plane ZTF strips (e.g., Auriga), NOT a full-sky optical SETI rate limit.
- **Single-Exposure Sub-Second Blindness:** ZTF's $30\text{ s}$ integrations dilute nanosecond-to-millisecond pulses by $\Delta t_{\text{pulse}} / 30\text{ s}$, and our frozen `num_mag_values >= 3` requirement excludes one-off orphan flashes by construction.
- **IRSA ZTF LC Timeouts:** Both A+B+C survivors (`ANT20205slmg` and `ANT2021cmeky`) logged `Read timed out (read timeout=25)` on IRSA ZTF LC (`external_catalogs.json`), leaving `irsa_n_quiescent_obs = None`; quiescent host verification therefore relied on Gaia DR3 + Pan-STARRS DR2 (both returned clean sub-arcsecond matches).
- **High-Inclination Satellite Counterexample Still Open:** As proven in `ASSUMPTIONS.md` (Assumption 1, `CE_MOLNIYA_GLINT`), our GEO-belt cut (`dec = -5.44° ± 2.5°`) does NOT catch high-inclination Molniya/GSO glints at $|\delta| > 15^\circ$. Any future genuine orphan survivor requires Space-Track/CelesTrak TLE ephemeris cross-matching and raw ZTF FITS cutout inspection.
- **Detector B `median_decay_rate = 0.0` Edge Case:** Because `fast_pulse = max(med_rise, med_decay) >= 0.8`, 8 of the 10 post-enrichment A+B survivors passed with `median_decay_rate = 0.0` when the next ZTF epoch occurred $> 5\text{ d}$ after a flash. A v2 freeze should require both fast rise and fast decay (or widen the bracketing window to 10 days).
