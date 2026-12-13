# FREEZE.md — Blind Search Protocol for Repeating Fast Optical Flashes & Orphan Transients

**Frozen Timestamp (UTC):** 2026-12-13T15:02:00Z  
**Status:** FROZEN PRIOR TO REAL DATA ACQUISITION OR SCORING  
**Workspace:** `rpinho/ztf-optical-flash-seti-2026`

---

## 1. Scientific Objective

Conduct a strictly blind, clean-room search for **repeating fast optical flashes** (laser-beacon technosignature candidates and anomalous unresolved orphan optical transients) in public ZTF alert streams (via NOIRLab ANTARES) cross-matched against Gaia DR3, Pan-STARRS DR2, and solar-system/satellite-belt physical vetoes.

No real candidate light curves are inspected, scored, or tuned against prior to passing all pre-registered injection and null-control gates.

---

## 2. Exact Public Data Query Specification (Unblinding Sample)

Once all pre-unblinding gates pass and this freeze is committed to git, the unblinding script (`src/unblind_real.py`) will execute two deterministic, read-only public queries against the NOIRLab ANTARES ZTF v1 REST API (`https://api.antares.noirlab.edu/v1/loci`):

### Sample 1 — General Sparse Repeating ZTF Alert Loci (`S1_GENERAL`)
- Endpoint: `GET https://api.antares.noirlab.edu/v1/loci`
- Elasticsearch filter:
  - `properties.num_mag_values`: `gte: 3, lte: 25`
  - `properties.num_alerts`: `gte: 6`
  - `properties.newest_alert_observation_time`: `gte: 60000.0, lte: 60600.0`
- Deterministic ordering: `sort: [{"locus_id": {"order": "asc"}}]` (or API default paginated order with fixed `page[limit]=50`, `N_target = 150` loci).
- Alert history: `GET https://api.antares.noirlab.edu/v1/loci/{locus_id}/alerts?page[limit]=100`

### Sample 2 — Bright Sparse Repeating ZTF Alert Loci (`S2_BRIGHT_SPARSE`)
- Endpoint: `GET https://api.antares.noirlab.edu/v1/loci`
- Elasticsearch filter:
  - `properties.num_mag_values`: `gte: 3, lte: 12`
  - `properties.num_alerts`: `gte: 8`
  - `properties.brightest_alert_magnitude`: `lte: 19.5`
  - `properties.newest_alert_observation_time`: `gte: 60000.0, lte: 60600.0`
- `N_target = 150` loci (deduplicated against `S1_GENERAL` by `locus_id`).

### External Veto Catalog Queries (executed on loci surviving Detectors A & B, plus a 30-locus audit subsample)
1. **Gaia DR3 TAP** (`https://gea.esac.esa.int/tap-server/tap/sync`): ADQL cone search radius `3.0"` (counterpart) and `30.0"` (bright-star ghost check `phot_g_mean_mag < 14.0`).
2. **Pan-STARRS DR2 MAST** (`https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.json`): cone search radius `3.0"`.
3. **IRSA ZTF Light Curve Service** (`https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves`): cone search radius `2.0"` on any final A+B+C survivor for independent quiescent-baseline verification.

All raw API responses will be cached locally under `data/raw_snapshot/` with SHA-256 checksums recorded in `data/manifest.json` so fresh-clone reruns can verify bit-for-bit identical scoring.

---

## 3. Three Independent Detectors / Veto Models

### Detector A — Spatial-Clustering + Repeating-Epoch Poisson/Periodicity Scorer (`src/detector_a_recurrence.py`)
Tests whether detections form a stationary, repeating, intermittent point source:
1. **Astrometric Stationarity**: Radial scatter $\sigma_{\text{pos}} \le 0.8''$ around the weighted mean $(\bar{\alpha}, \bar{\delta})$ and significant intra-night sky-motion speed $\mu_{\text{sky}} \le 0.50''/\text{hr}$ (evaluated on pairs with displacement $> 0.9''$ so $0.15''$ ZTF astrometric jitter over 15 min does not trigger false motion) and multi-day drift $\le 0.05''/\text{day}$.
2. **Multi-Night Recurrence**: At least $N_{\text{nights}} \ge 3$ distinct nights (floor(MJD)) with positive-difference detections, spanning baseline $\Delta T \ge 5.0$ days.
3. **Intermittency / Off-State Proof**: At least $N_{\text{interleaved UL}} \ge 1$ non-detection upper limit strictly between `min(mjd_det)` and `max(mjd_det)` that is at least $1.0$ mag deeper than the brightest detection (`maglim >= peak_mag + 1.0`), AND duty cycle $f_{\text{det}} = N_{\text{det}} / N_{\text{total}} \le 0.55$, AND brightness contrast $\Delta m = \text{median}(\text{maglim}) - \text{min}(\text{mag}_{\text{det}}) \ge 1.2$ mag.
4. **Runs-Test Intermittency & Periodicity**:
   - Exact/normal Wald-Wolfowitz runs test comparing observed detection/non-detection transitions against a single-outburst contiguous-run model (`runs_z >= -1.0` or at least 2 separated active episodes with off-state gaps).
   - Lomb-Scargle periodicity search over $P \in [0.05, 100.0]$ days with explicit ZTF cadence alias notch flags ($P$ within $\pm 0.02$ of $1/k$ sidereal day for $k=1,2,3,4$, or within $\pm 1.0$ d of $29.53$ d lunar synodic period). Periodicity is reported as a diagnostic feature; both periodic and aperiodic repeating flashes pass if intermittency & stationarity gates pass.

### Detector B — Light-Curve Rise/Decay Shape & Color Classifier (`src/detector_b_morphology.py`)
Separates unresolved sharp optical pulses from astrophysical transients and instrumental artifacts:
1. **Real-Bogus & PSF Quality**:
   - Median deep real-bogus score `drb >= 0.80` (falling back to `rb >= 0.65` if `drb` absent).
   - Median elongation `elong <= 1.50` and `0.8" <= fwhm <= 5.5"`.
   - Fraction of positive-difference detections `frac_pos >= 0.80`.
2. **Unresolved Sharp-Pulse Morphology**:
   - Group detections into active episodes separated by $\ge 2.0$ days (when no intervening non-detection exists, preventing consecutive-night CV outbursts from splitting while respecting ZTF's 2–3 day survey cadence) or immediately by any intervening deep non-detection (`maglim >= prev_mag + 0.8`).
   - Require `n_episodes >= 2` (repeating distinct flash episodes), `median_episode_span_days <= 0.50` days (typical flash episode is unresolved/fast), AND `max_episode_span_days <= 1.80` days (ruling out multi-night CVs, SNe, novae, and TDEs while tolerating a single chance adjacent-night flash pair).
   - Require fast bracketed rise/decay: either median inter-epoch contrast rate $|\Delta m / \Delta t| \ge 0.8$ mag/day (using nearest upper limits or consecutive detections) OR intra-night drop/rise $\ge 0.8$ mag within $< 0.25$ day.
   - Reject FRED-asymmetric red flare profiles (`is_red_fred`: `g - R > 0.8` with exponential decay tail $> 0.1$ day).
3. **Classification Labels**: `SHARP_PULSE`, `FRED_FLARE`, `CV_OUTBURST`, `SN_SLOW`, `MOVING_OBJECT`, `BOGUS_ARTIFACT`, `PERSISTENT_VAR`. Only `SHARP_PULSE` passes Detector B.

### Detector C — Multi-Catalog Astrometric / MPC / Satellite-Belt Veto Pipeline (`src/detector_c_veto.py`)
Independent physical & catalog rejection layer:
1. **MPC / Solar-System Veto**: Reject if any detection has valid `ztf_ssnamenr` (non-null/non-empty) with `ztf_ssdistnr <= 15.0"`, OR moving-object rate $> 0.25''/\text{hr}$.
2. **Geostationary / Inclined-GSO Satellite Glint Veto**:
   - Palomar ZTF GEO belt center: $\delta_{\text{GEO}} = -5.39^\circ$ (computed from Palomar geodetic latitude $+33.3563^\circ$, altitude $1706\text{ m}$, $a_{\text{GEO}} = 42164\text{ km}$).
   - Flag `GEO_BELT_CORE` if $|\delta - (-5.39^\circ)| \le 2.5^\circ$ (vetoed unless multi-epoch non-anti-solar and persistent sub-arcsecond stationary across $> 30$ d).
   - Flag `ANTI_SOLAR_GLINT` if $|\delta - (-5.39^\circ)| \le 15.0^\circ$ AND median solar elongation of detections $> 155^\circ$ (within $25^\circ$ of Earth's shadow / anti-solar glint cone).
3. **Gaia DR3 Stellar & Bright-Star Ghost Veto**:
   - Reject if Gaia DR3 match within `2.0"` is an M-dwarf (`BP - RP > 1.8` or $M_G > 8.0$), known variable/CV, or high-proper-motion star (`pm > 10 mas/yr`).
   - Flag `BRIGHT_STAR_GHOST` if any Gaia star with `G < 12.0` lies within `30.0"` (or `G < 14.0` within `10.0"`).
4. **Pan-STARRS DR2 Quiescent Counterpart & Orphan Tagging**:
   - Cross-match PS1 DR2 within `2.0"` (and ZTF `ztf_distpsnr1`, `ztf_sgscore1`).
   - Reject red quiescent stellar counterparts (`r - i > 0.6` and `sgscore1 > 0.5`) as flare-star hosts.
   - Tag `ORPHAN` if no PS1/Gaia counterpart exists within `2.0"`.

---

## 4. Pre-Unblinding Pass Gates (Mandatory)

Before executing `src/unblind_real.py`, the simulation suite (`src/swarm_controls.py`) must run and satisfy:
1. **Synthetic Repeating Beacon Injections ($N \ge 2,000$)**:
   - Joint pipeline (A+B+C) recovery rate $\ge 80.0\%$ overall on detectable beacons ($N_{\text{det}} \ge 3$, $N_{\text{nights}} \ge 3$, $m_{\text{peak}} \le 19.5$).
   - High-SNR recovery rate ($m_{\text{peak}} \le 18.5$, $N_{\text{det}} \ge 4$) $\ge 90.0\%$.
2. **Null Controls ($N \ge 2,000$, $\ge 400$ per family across 5 null classes)**:
   - Persistent / time-scrambled variables: FPR $\le 1.0\%$.
   - M-dwarf FRED flares: FPR $\le 0.5\%$.
   - Cataclysmic variables (multi-day outbursts): FPR $\le 0.5\%$.
   - Moving asteroids: FPR $\le 0.5\%$.
   - GEO satellite glints & bogus/cosmic-ray artifacts: FPR $\le 0.5\%$.
   - Overall combined null FPR $\le 1.0\%$.
3. **Ablation Comparison**:
   - Report exact TPR and FPR for A alone, B alone, C alone, A+B, A+C, B+C, and A+B+C.
4. **Unit & Regression Tests**:
   - All `pytest` tests in `tests/` passing with zero failures.

---

## 5. Threshold Freeze Lock

No thresholds in Section 3 may be modified after unblinding real ZTF loci. Any post-unblinding discovery of an unanticipated artifact mode must be documented in `GRIEF.md` and `ASSUMPTIONS.md` rather than silently retuned.
