# ASSUMPTIONS.md — Explicit Proofs & Executable Counterexamples

Every implicit assumption in our blind search for repeating fast optical flashes is listed below and verified via `src/assumptions_verify.py` (outputs in `results/assumptions_verification.json`).

---

## Assumption 1: Geostationary / Inclined-GSO Satellite Glint Mimicry

- **Implicit Assumption:** Repeating point-source glints from Earth-orbiting satellites are confined to Palomar's equatorial GEO declination belt ($\delta_{\text{GEO}} \approx -5.44^\circ \pm 2.5^\circ$) and the anti-solar glint cone (solar elongation $\ge 155^\circ$ within $\pm 15^\circ$ of $\delta_{\text{GEO}}$).
- **Mathematical Proof (Core Belt):** From Palomar Observatory ($\phi = +33.3563^\circ$, $h = 1.706\text{ km}$, $R_\oplus = 6378.137\text{ km}$, $a_{\text{GEO}} = 42164.17\text{ km}$), the exact topocentric declination of an equatorial GEO satellite at meridian transit is:
  $$\delta_{\text{GEO}} = \arctan\!\left(\frac{-(R_\oplus + h)\sin\phi}{a_{\text{GEO}} - (R_\oplus + h)\cos\phi}\right) = -5.4400^\circ$$
  A standard Palomar GEO-belt glint (`STD_GEO_GLINT`) is **rejected** (`pass_all = False`, `veto_flags = ['GEO_BELT_CORE']`). Moreover, the probability that 3 independent, non-stationary satellite glints inside a $1\text{ deg}^2$ field randomly align within $\sigma_{\text{pos}} \le 0.8''$ is $(\pi (0.8/3600)^2)^2 = 2.41 \times 10^{-14}$.
- **Concrete Counterexample (DISPROVES universality of the GEO cut):** A high-inclination GSO / Molniya / graveyard-orbit satellite glinting at $\delta = +15.0^\circ$ and solar elongation $91.53^\circ$ (`CE_MOLNIYA_GLINT`) **evades** Detector C (`pass_all = True`) if its specular glints recur near the same celestial coordinates.
- **Mitigation:** Any unblinded A+B+C survivor MUST be checked against Space-Track/CelesTrak TLE ephemerides and single-exposure PSF cutouts for sub-pixel trailing before claiming astrophysical or technosignature origin.

---

## Assumption 2: Cosmic-Ray & Optical-Ghost Reflection Clustering

- **Implicit Assumption:** Instrumental cosmic rays and optical reflections do not cluster within $0.8''$ across $\ge 3$ distinct nights with high real-bogus scores.
- **Mathematical Proof (Random Cosmic Rays):** Across a single ZTF readout quadrant ($1.5^\circ \times 1.5^\circ = 2.25\text{ deg}^2$), the probability that 3 independent random cosmic-ray hits fall within a $0.8''$ radius circle is:
  $$P_{3,\text{CR}} = \left(\frac{\pi (0.8'')^2}{(5400'')^2}\right)^2 = 4.75 \times 10^{-15}$$
  Random cosmic rays therefore cannot mimic a $\ge 3$-night stationary repeater.
- **Concrete Counterexample (Optical Ghost / Filter Reflection Clustering):** Unlike random cosmic rays, an optical ghost or filter glint from a bright star ($G = 10.2$ at $18''$ separation) repeats at the **exact same sky position** whenever ZTF returns to the same field/CCD pointing. In `CE_GHOST_NOCAT` (`drb = 0.91`, `fwhm = 2.3"`, `elong = 1.18`, 4 nights), Detectors A and B **both fail to reject it** (`pass_ab = True`, `pass_all = True` without Gaia). Only Detector C's `BRIGHT_STAR_GHOST` veto (`G < 12` within $30''$) catches it (`pass_all = False`, `veto_flags = ['BRIGHT_STAR_GHOST']`).
- **Residual Risk:** Very bright stars ($G < 7$) can cast filter-reflection ghosts beyond $30''$ (up to several arcminutes). Any real survivor must be checked against Gaia/Tycho stars within $5'$.

---

## Assumption 3: ZTF Cadence Aliasing (Sidereal Day & Lunar Synodic Beats)

- **Implicit Assumption:** Lomb-Scargle periodicity search on irregular ZTF sampling recovers the true pulse period of a periodic optical beacon.
- **Concrete Counterexample (DISPROVES naive period recovery):** In `CE_ALIAS`, a periodic sharp beacon with true period $P_{\text{true}} = 3.70\text{ d}$ sampled nightly at Palomar midnight ($\Delta t \approx 1\text{ sidereal day} = 0.99727\text{ d}$) yields a highest Lomb-Scargle peak at **$P_{\text{best}} = 0.3651\text{ d}$** (power `0.2902`), which is the exact $k = 3$ sidereal beat alias:
  $$P_{\text{alias}} = \frac{1}{3 / 0.99727 - 1 / 3.70} = 0.3651\text{ d}$$
  (with $k = 1$ beat aliases at $0.7855\text{ d}$ and $1.3652\text{ d}$).
- **Mitigation (Verified):** Because Detector A treats Lomb-Scargle periodicity purely as a diagnostic feature (with sidereal/lunar notch flags) and bases its pass/fail gate on multi-night intermittency + stationarity, `CE_ALIAS` still **passes Detector A** (`pass_a = True`). No periodic beacon is lost to cadence aliasing.

---

## Assumption 4: Fluctuating Sky-Brightness / Limiting-Magnitude Mimicry

- **Implicit Assumption:** Alternating detections and non-detections imply genuine intrinsic brightness variability (flashing).
- **Concrete Counterexample (Lunar-Phase Depth Modulation):** A constant-brightness faint star at $m = 19.55 \pm 0.08$ observed over 30 epochs while ZTF's $5\sigma$ limiting magnitude oscillates between $19.0$ (bright moon) and $20.4$ (dark moon) produces 15 detections and 15 non-detections (`CE_LUNAR_DEPTH`).
- **Verification of Safeguard:** Because Detector A requires interleaved non-detections strictly **deeper** than `peak_mag + 1.0` AND `delta_mag_contrast = median(maglim) - peak_mag >= 1.2`, `CE_LUNAR_DEPTH` yields `n_interleaved_deep_ul = 0` and `delta_mag_contrast = -0.236` and is **100% rejected** (`rejected_by_detector_a = True`, `pass_all = False`).

---

## Assumption 5: Slow Outer-Solar-System Objects (TNOs) Near Stationary Points

- **Implicit Assumption:** Solar-system moving objects are eliminated by intra-night sky-motion (`> 0.50"/hr`) and MPC cross-matching.
- **Nuance & Verification:** A Trans-Neptunian Object (TNO) at $50\text{ AU}$ moves $\sim 2.5''/\text{hr}$ at opposition (easily caught by intra-night motion), **but** near its quadrature stationary point ($\text{elong} \sim 90^\circ$), its instantaneous intra-night sky motion drops below $0.50''/\text{hr}$.
- **Quantitative Test (`CE_TNO_QUAD`):** Even a very slow quadrature TNO drifting at just $0.12''/\text{day}$ ($0.005''/\text{hr}$, 100x below the intra-night cut) over an 18-day baseline yields `measured_multiday_speed = 0.1200"/day > 0.05"/day` and `sigma_pos = 0.8836" > 0.8"`, and is **rejected by Detector A** (`fail_reasons = ['sigma_pos=0.88>0.8arcsec', 'multiday_speed=0.120>0.05arcsec/d']`).
- **Remaining Counterexample Regime:** An uncataloged distant TNO ($> 80\text{ AU}$) observed strictly over a short $5\text{--}7\text{ d}$ arc centered exactly on its turnaround stationary point could have total drift $< 0.05''/\text{day}$; multi-month ZTF/IRSA baseline checks eliminate this regime.
