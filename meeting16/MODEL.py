"""HPG model for Meetings 16 and 17 with sinusoidal SCN.

Time is in hours from 08:00. The SCN ranges from scn_min to a fixed peak of 267.4.
The default scn_phase of 16 hours puts its peak at midnight.
The sleep multiplier still applies separately from 23:00 to 07:00.
The same Euler updates serve full traces, sampled sweeps and added-E2 experiments.
"""

from functools import lru_cache

import numpy as np
from numba import njit

# Default values for a single baseline run. Sweeps override only the parameters they vary.
REFERENCE = {
    "production_scale": 269.3,  # Maximum E2 production rate, pg/mL/h
    "activation_midpoint": 0.65,  # Half-saturation concentration of LH for stimulation of E2
    "activation_exponent": 4.94,  # Hill coefficient for LH stimulation of E2
    "inhibition_midpoint": 0.54,  # Half-saturation concentration of LH for inhibition of ovarian responsiveness
    "inhibition_exponent": 4,  # Hill coefficient for LH inhibition of ovarian responsiveness
    "n_production_rate": 1.23,  # Maximum production rate in dN/dt
    "n_e2_midpoint": 37.92,  # Half-saturation concentration of E2 for inhibition of N production
    "e2_feedback_exponent": 4.21,  # Hill coefficient for E2 inhibition of N production
    "n_period_exponent": 3.71,  # Hill coefficient for N modulated decrease in GnRH interpulse period
    "n_amplitude_exponent": 4.5,  # Hill coefficient for N modulated increase in GnRH pulse amplitude
    "n_relaxation": 1.14,  # Constant decay term for N
    "lh_gnrh_gain": 0.65,  # Maximum GnRH activation of LH production
    "period_min": 56.01,  # Shortest waking GnRH interpulse period, min
    "period_range": 9.44,  # Difference between longest and shortest waking periods, min
    "scn_min": 21,  # Minimum SCN value
    "scn_max": 267.4,  # Maximum SCN value
    "sleep_multiplier": 1.60,  # GnRH interpulse period multiplier during sleep
    "scn_phase": 16,  # SCN peak at midnight, 16 hours from 08:00
    "gnrh_decay": 10.94,  # Hourly decay rate
    "lh_decay": 2.08,  # Hourly decay rate
    "e2_decay": 1.91,  # Hourly decay rate
}
KEYS = tuple(REFERENCE)
START_CLOCK_H = 8
SLEEP_START_CLOCK_H = 23
SLEEP_END_CLOCK_H = 7
STEP_H = 1.5 / 3600.0  # Solver uses 1.5 second steps, which is equivalent to 1.5/3600 hours
WARMUP_H = 96.0  # Simulate for 4 days to let system settle
OUTPUT_H = 72.0  # Default analysis window after warmup
FFT_SAMPLE_MINUTES = 7  # Meeting 16 sampling interval for power spectra.


@lru_cache(maxsize=2)
def daily_inputs(output_h, warmup_h, step_h, scn_phase):
    """Compute the common time grid, sleep mask and normalized SCN wave once per run length."""
    end = round((warmup_h + output_h) / step_h)
    time_h = np.arange(end + 1) * step_h
    clock_h = (time_h + START_CLOCK_H) % 24
    sleep = (clock_h >= SLEEP_START_CLOCK_H) | (clock_h < SLEEP_END_CLOCK_H)
    phase = 2 * np.pi / 24 * (time_h % 24 - scn_phase)
    return time_h, sleep, (1 + np.cos(phase)) / 2


@lru_cache(maxsize=2)
def schedule(output_h, warmup_h, step_h, scn_min, scn_phase, constant_scn):
    """Share the same daily drive across simulations that differ only in hormone settings."""
    time_h, sleep, wave = daily_inputs(output_h, warmup_h, step_h, scn_phase)
    # A constant drive holds the daily mean. Neither condition changes sleep timing.
    peak = REFERENCE["scn_max"]
    if constant_scn:
        scn = np.full_like(time_h, (peak + scn_min) / 2)
    else:
        scn = scn_min + (peak - scn_min) * wave
    return time_h, sleep, scn


# Compile just the numerical loop. All plots and sweeps use these same equations.
@njit(nogil=True)
def integrate(
    scn,
    sleep,
    step_h,
    added_e2,
    fixed_r,
    e2_only,
    production_scale=REFERENCE["production_scale"],
    activation_midpoint=REFERENCE["activation_midpoint"],
    activation_exponent=REFERENCE["activation_exponent"],
    inhibition_midpoint=REFERENCE["inhibition_midpoint"],
    inhibition_exponent=REFERENCE["inhibition_exponent"],
    n_production_rate=REFERENCE["n_production_rate"],
    n_e2_midpoint=REFERENCE["n_e2_midpoint"],
    e2_feedback_exponent=REFERENCE["e2_feedback_exponent"],
    n_period_exponent=REFERENCE["n_period_exponent"],
    n_amplitude_exponent=REFERENCE["n_amplitude_exponent"],
    n_relaxation=REFERENCE["n_relaxation"],
    lh_gnrh_gain=REFERENCE["lh_gnrh_gain"],
    period_min=REFERENCE["period_min"],
    period_range=REFERENCE["period_range"],
    sleep_multiplier=REFERENCE["sleep_multiplier"],
    gnrh_decay=REFERENCE["gnrh_decay"],
    lh_decay=REFERENCE["lh_decay"],
    e2_decay=REFERENCE["e2_decay"],
):
    """Advance one parameter setting on the full 1.5-second grid."""
    # Initial hormone concentrations and the starting GnRH pulse phase.
    gnrh, lh, e2, phi = 0.0, 3.0, 15.0, 0.0
    n_state = (
        n_production_rate
        * n_e2_midpoint**e2_feedback_exponent
        / (n_e2_midpoint**e2_feedback_exponent + (e2 + added_e2) ** e2_feedback_exponent)
    )
    responsiveness = inhibition_midpoint**inhibition_exponent / (
        inhibition_midpoint**inhibition_exponent + lh**inhibition_exponent
    )

    # Sweeps only need E2. Release each trace after its statistics are calculated.
    traces = np.empty((1 if e2_only else 6, len(scn)))
    for i in range(len(scn)):
        traces[0, i] = e2
        if not e2_only:
            traces[1, i] = n_state
            traces[2, i] = gnrh
            traces[3, i] = lh
            traces[4, i] = phi
            traces[5, i] = responsiveness
        if i == len(scn) - 1:
            break

        m_sleep = sleep_multiplier if sleep[i] else 1.0
        # Total E2 (ovarian plus any fixed dose) suppresses production of N.
        n_rate = (
            n_production_rate
            * (
                n_e2_midpoint**e2_feedback_exponent
                / (n_e2_midpoint**e2_feedback_exponent + (e2 + added_e2) ** e2_feedback_exponent)
            )
            - n_relaxation * n_state
        )
        # GnRH interpulse period and pulse timer.
        period = m_sleep * (period_min + period_range / (1 + n_state**n_period_exponent))
        phi_rate = 60 / period  # How many cycles per hour
        next_phi = phi + step_h * phi_rate

        # GnRH decays between pulses and jumps at each integer crossing of phi.
        gnrh_rate = -gnrh_decay * gnrh
        # The phase advances by less than one cycle per step at the published settings.
        pulse_count = np.floor(next_phi) - np.floor(phi)
        pulse_jump = 0.0
        if pulse_count:
            drive = n_state**n_amplitude_exponent
            pulse_jump = scn[i] * (drive / (1 + drive))

        # Luteinizing hormone, ovarian sensitivity, and ovarian estradiol.
        lh_rate = lh_gnrh_gain * gnrh - lh_decay * lh
        r_rate = (
            inhibition_midpoint**inhibition_exponent
            / (inhibition_midpoint**inhibition_exponent + lh**inhibition_exponent)
            - responsiveness
        )
        # A fixed R overrides ovarian production only. The usual R equation still runs.
        active_r = responsiveness if fixed_r is None else fixed_r
        e2_rate = (
            production_scale
            * active_r
            * (
                lh**activation_exponent
                / (activation_midpoint**activation_exponent + lh**activation_exponent)
            )
            - e2_decay * e2
        )

        # Advance all state variables together. Add pulse jumps only at phase crossings.
        next_n = n_state + step_h * n_rate
        next_gnrh = gnrh + step_h * gnrh_rate + pulse_jump * pulse_count
        next_lh = lh + step_h * lh_rate
        next_r = responsiveness + step_h * r_rate
        next_e2 = e2 + step_h * e2_rate
        phi, n_state, gnrh, lh = next_phi, next_n, next_gnrh, next_lh
        responsiveness, e2 = next_r, next_e2
    return traces


def simulate_endocrine(
    output_h=OUTPUT_H,
    warmup_h=WARMUP_H,
    step_h=STEP_H,
    added_e2=0.0,
    for_fft=False,
    *,
    fixed_r=None,
    constant_scn=False,
    scn_min=REFERENCE["scn_min"],
    scn_phase=REFERENCE["scn_phase"],
    e2_only=False,
    **settings,
):
    """Run one simulation. The ordinary result includes warmup and the closing point."""
    time_h, sleep, scn = schedule(output_h, warmup_h, step_h, scn_min, scn_phase, constant_scn)
    traces = integrate(scn, sleep, step_h, added_e2, fixed_r, e2_only or for_fft, **settings)

    # Seven-minute samples omit both warmup and the closing endpoint.
    if for_fft:
        start = round(warmup_h / step_h)
        stride = round(FFT_SAMPLE_MINUTES / 60 / step_h)
        return traces[0, start:-1:stride].copy()
    if e2_only:
        return traces[0]

    e2, n, gnrh, lh, phi, r = traces
    return {
        "time_h": time_h,
        "N": n,
        "GnRH": gnrh,
        "LH": lh,
        "E2": e2,
        "phi": phi,
        "R": r,
        "SCN": scn,
        "sleep_indicator": sleep.astype(float),
    }
