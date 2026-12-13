"""Detector B: Light-curve rise/decay shape & color classifier for unresolved sharp pulses."""

from __future__ import annotations

import math
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional, Tuple

import numpy as np

from src.models import AlertEpoch, TransientLocus


@dataclass
class DetectorBResult:
    pass_b: bool
    score_b: float
    morphology_class: str
    n_episodes: int
    max_episode_span_days: float
    median_rise_rate_mag_day: float
    median_decay_rate_mag_day: float
    max_intranight_change_mag: float
    median_color_gr: Optional[float]
    median_drb: Optional[float]
    median_elong: Optional[float]
    median_fwhm: Optional[float]
    frac_pos_diff: float
    is_red_fred: bool
    fail_reasons: List[str]

    def to_dict(self) -> Dict:
        return asdict(self)


def _segment_episodes(dets: List[AlertEpoch], uls: List[AlertEpoch], gap_days: float = 2.0) -> List[List[AlertEpoch]]:
    """Group detections into active episodes separated by >= gap_days or an intervening deep UL."""
    if not dets:
        return []
    episodes: List[List[AlertEpoch]] = [[dets[0]]]
    for d in dets[1:]:
        prev = episodes[-1][-1]
        dt = d.mjd - prev.mjd
        # Check if any deep upper limit lies strictly between prev and d
        intervening_ul = any(
            prev.mjd < u.mjd < d.mjd
            and u.maglim is not None
            and prev.mag is not None
            and u.maglim >= prev.mag + 0.8
            for u in uls
        )
        if dt >= gap_days or intervening_ul:
            episodes.append([d])
        else:
            episodes[-1].append(d)
    return episodes


def _compute_bracket_rates(
    episodes: List[List[AlertEpoch]], uls: List[AlertEpoch]
) -> Tuple[float, float, float, bool]:
    """Compute rise/decay rates (mag/day) from nearest bracketing upper limits or intra-episode points,
    plus max intra-night magnitude change and FRED asymmetry flag.
    """
    rise_rates: List[float] = []
    decay_rates: List[float] = []
    max_intranight_dmag = 0.0
    fred_asymmetric_count = 0

    for ep in episodes:
        t_start = ep[0].mjd
        t_end = ep[-1].mjd
        m_start = ep[0].mag
        m_end = ep[-1].mag
        if m_start is None or m_end is None:
            continue

        # Intra-episode rise/decay and FRED check
        if len(ep) >= 2:
            mags = [e.mag for e in ep if e.mag is not None]
            mjds = [e.mjd for e in ep if e.mag is not None]
            i_peak = int(np.argmin(mags))
            t_peak = mjds[i_peak]
            m_peak = mags[i_peak]

            # Intra-night dmag
            for i in range(len(ep)):
                for j in range(i + 1, len(ep)):
                    dt = mjds[j] - mjds[i]
                    if 0.0001 <= dt <= 0.25:
                        dmag = abs(mags[j] - mags[i])
                        if dmag > max_intranight_dmag:
                            max_intranight_dmag = dmag

            # FRED asymmetry: rapid rise to peak followed by slower exponential-like decay tail > 0.05d
            t_rise_in = t_peak - mjds[0]
            t_decay_in = mjds[-1] - t_peak
            dmag_decay = mags[-1] - m_peak
            if t_decay_in > 0.05 and dmag_decay >= 0.4 and (t_rise_in <= 0.02 or t_decay_in > 2.5 * max(t_rise_in, 0.005)):
                fred_asymmetric_count += 1

        # Nearest preceding UL within 5 days
        prev_uls = [u for u in uls if 0.0005 <= (t_start - u.mjd) <= 5.0 and u.maglim is not None]
        if prev_uls:
            u_prev = max(prev_uls, key=lambda u: u.mjd)
            dt_r = t_start - u_prev.mjd
            dm_r = u_prev.maglim - m_start  # positive means brightened
            if dm_r > 0:
                rise_rates.append(dm_r / dt_r)
                if dt_r <= 0.25 and dm_r > max_intranight_dmag:
                    max_intranight_dmag = dm_r

        # Nearest following UL within 5 days
        next_uls = [u for u in uls if 0.0005 <= (u.mjd - t_end) <= 5.0 and u.maglim is not None]
        if next_uls:
            u_next = min(next_uls, key=lambda u: u.mjd)
            dt_d = u_next.mjd - t_end
            dm_d = u_next.maglim - m_end  # positive means faded
            if dm_d > 0:
                decay_rates.append(dm_d / dt_d)
                if dt_d <= 0.25 and dm_d > max_intranight_dmag:
                    max_intranight_dmag = dm_d

    med_rise = float(np.median(rise_rates)) if rise_rates else 0.0
    med_decay = float(np.median(decay_rates)) if decay_rates else 0.0
    has_fred = fred_asymmetric_count >= 1
    return med_rise, med_decay, max_intranight_dmag, has_fred


def _compute_color_gr(dets: List[AlertEpoch]) -> Optional[float]:
    """Compute median (g - R) color from quasi-simultaneous pairs (dt <= 0.5 day) or band medians."""
    g_dets = [d for d in dets if d.passband.lower() == "g" and d.mag is not None]
    r_dets = [d for d in dets if d.passband.lower() in ("r", "i") and d.mag is not None]
    if not g_dets or not r_dets:
        return None
    pair_colors: List[float] = []
    for gd in g_dets:
        for rd in r_dets:
            if abs(gd.mjd - rd.mjd) <= 0.5:
                pair_colors.append(gd.mag - rd.mag)
    if pair_colors:
        return float(np.median(pair_colors))
    return float(np.median([d.mag for d in g_dets]) - np.median([d.mag for d in r_dets]))


def run_detector_b(locus: TransientLocus) -> DetectorBResult:
    """Run Detector B (light-curve rise/decay shape, PSF/RB quality, and color classifier)."""
    all_dets = locus.detections
    uls = locus.upper_limits
    fail_reasons: List[str] = []

    if not all_dets:
        return DetectorBResult(
            pass_b=False,
            score_b=0.0,
            morphology_class="BOGUS_ARTIFACT",
            n_episodes=0,
            max_episode_span_days=0.0,
            median_rise_rate_mag_day=0.0,
            median_decay_rate_mag_day=0.0,
            max_intranight_change_mag=0.0,
            median_color_gr=None,
            median_drb=None,
            median_elong=None,
            median_fwhm=None,
            frac_pos_diff=0.0,
            is_red_fred=False,
            fail_reasons=["no_detections"],
        )

    frac_pos = float(sum(1 for d in all_dets if d.isdiffpos != "f") / len(all_dets))
    pos_dets = [d for d in all_dets if d.isdiffpos != "f"]

    drbs = [d.drb for d in pos_dets if d.drb is not None]
    rbs = [d.rb for d in pos_dets if d.rb is not None]
    med_drb = float(np.median(drbs)) if drbs else None
    med_rb = float(np.median(rbs)) if rbs else None

    elongs = [d.elong for d in pos_dets if d.elong is not None]
    fwhms = [d.fwhm for d in pos_dets if d.fwhm is not None]
    med_elong = float(np.median(elongs)) if elongs else None
    med_fwhm = float(np.median(fwhms)) if fwhms else None

    is_bogus = False
    if frac_pos < 0.80:
        is_bogus = True
        fail_reasons.append(f"frac_pos={frac_pos:.2f}<0.80")
    if med_drb is not None:
        if med_drb < 0.80:
            is_bogus = True
            fail_reasons.append(f"med_drb={med_drb:.2f}<0.80")
    elif med_rb is not None and med_rb < 0.65:
        is_bogus = True
        fail_reasons.append(f"med_rb={med_rb:.2f}<0.65")
    if med_elong is not None and med_elong > 1.50:
        is_bogus = True
        fail_reasons.append(f"med_elong={med_elong:.2f}>1.50")
    if med_fwhm is not None and (med_fwhm < 0.8 or med_fwhm > 5.5):
        is_bogus = True
        fail_reasons.append(f"med_fwhm={med_fwhm:.2f}_out_of_range")

    episodes = _segment_episodes(pos_dets, uls, gap_days=2.0)
    n_episodes = len(episodes)
    ep_spans = [ep[-1].mjd - ep[0].mjd for ep in episodes] if episodes else [0.0]
    max_ep_span = float(max(ep_spans)) if ep_spans else 0.0
    med_ep_span = float(np.median(ep_spans)) if ep_spans else 0.0

    med_rise, med_decay, max_intra_dmag, has_fred = _compute_bracket_rates(episodes, uls)
    med_color_gr = _compute_color_gr(pos_dets)

    # Check red FRED flare signature
    cat = locus.catalog
    red_host = (
        (cat.gaia_bp_rp is not None and cat.gaia_bp_rp > 1.8)
        or (cat.ps1_r_minus_i is not None and cat.ps1_r_minus_i > 0.6)
    )
    red_flash = med_color_gr is not None and med_color_gr > 0.8
    is_red_fred = (has_fred and (red_flash or red_host)) or (red_flash and red_host)

    # Episode duration & recurrence checks
    if n_episodes < 2:
        fail_reasons.append(f"n_episodes={n_episodes}<2")
    if max_ep_span > 1.80 or med_ep_span > 0.50:
        fail_reasons.append(f"ep_span(max={max_ep_span:.2f}>1.80_or_med={med_ep_span:.2f}>0.50d)")

    fast_pulse = (max(med_rise, med_decay) >= 0.8) or (max_intra_dmag >= 0.8)
    if not fast_pulse:
        fail_reasons.append(
            f"slow_pulse(rise={med_rise:.2f},decay={med_decay:.2f},intra={max_intra_dmag:.2f})"
        )

    if is_red_fred:
        fail_reasons.append("red_fred_flare")

    # Determine morphology class
    if is_bogus:
        morph_class = "BOGUS_ARTIFACT"
    elif is_red_fred:
        morph_class = "FRED_FLARE"
    elif max_ep_span > 2.0 and n_episodes >= 2:
        morph_class = "CV_OUTBURST"
    elif max_ep_span > 2.0 and n_episodes == 1:
        morph_class = "SN_SLOW"
    elif n_episodes == 1 and max_ep_span > 0.5:
        morph_class = "SN_SLOW"
    elif max_ep_span > 1.80 or med_ep_span > 0.50:
        morph_class = "CV_OUTBURST"
    elif not fast_pulse:
        morph_class = "PERSISTENT_VAR"
    elif n_episodes < 2:
        morph_class = "SINGLE_FLASH"
    else:
        morph_class = "SHARP_PULSE"

    pass_b = (morph_class == "SHARP_PULSE") and (len(fail_reasons) == 0)

    # Continuous diagnostic score
    rate_term = min(1.0, max(med_rise, med_decay, max_intra_dmag) / 2.0)
    span_term = max(0.0, 1.0 - max_ep_span / 0.5)
    rb_term = med_drb if med_drb is not None else (med_rb if med_rb is not None else 0.85)
    score_b = float(np.mean([rate_term, span_term, rb_term])) if pass_b else float(0.35 * np.mean([rate_term, span_term, rb_term]))

    return DetectorBResult(
        pass_b=pass_b,
        score_b=score_b,
        morphology_class=morph_class,
        n_episodes=n_episodes,
        max_episode_span_days=max_ep_span,
        median_rise_rate_mag_day=med_rise,
        median_decay_rate_mag_day=med_decay,
        max_intranight_change_mag=max_intra_dmag,
        median_color_gr=med_color_gr,
        median_drb=med_drb,
        median_elong=med_elong,
        median_fwhm=med_fwhm,
        frac_pos_diff=frac_pos,
        is_red_fred=is_red_fred,
        fail_reasons=fail_reasons,
    )
