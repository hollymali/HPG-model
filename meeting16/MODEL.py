"""Simulate hormone pulses and ovarian estradiol (E2) on a clock starting at 08:00.

N is the KNDy signal that sets GnRH pulse timing and size. LH drives the ovary,
R tracks its sensitivity to LH, and total E2 feeds back to N.
"""

import numpy as np

# Each experiment overrides only the baseline parameters it changes.
REFERENCE = {
    # Ovarian E2 production and sensitivity to LH
    "production_scale": 269.3,  # Maximum E2 production rate, pg/mL/h
    "activation_midpoint": 0.65,  # LH at half-maximal E2 production
    "activation_exponent": 4.94,  # Hill coefficient for LH stimulation of E2
    "inhibition_midpoint": 0.54,  # LH at half-maximal inhibition of R
    "inhibition_exponent": 4,  # Hill coefficient for LH inhibition of R
    # E2 feedback and GnRH pulse control
    "n_production_rate": 1.23,  # Maximum production rate in dN/dt
    "n_e2_midpoint": 37.92,  # E2 at half-maximal inhibition of N
    "e2_feedback_exponent": 4.21,  # Hill coefficient for E2 inhibition of N production
    "n_period_exponent": 3.71,  # How strongly N shortens the GnRH interval
    "n_amplitude_exponent": 4.5,  # How strongly N increases pulse size
    "n_relaxation": 1.14,  # Constant decay term for N
    "lh_gnrh_gain": 0.65,  # Maximum GnRH activation of LH production
    "period_min": 56.01,  # Shortest waking GnRH interpulse period, min
    "period_range": 9.44,  # Range of waking intervals, min
    # Daily SCN drive and sleep
    "scn_min": 21,  # Minimum SCN value
    "scn_max": 267.4,  # Maximum SCN value
    "sleep_multiplier": 1.60,  # GnRH interpulse period multiplier during sleep
    "scn_phase": 16,  # SCN peak at midnight, 16 hours from 08:00
    # Hormone clearance
    "gnrh_decay": 10.94,  # Hourly decay rate
    "lh_decay": 2.08,  # Hourly decay rate
    "e2_decay": 1.91,  # Hourly decay rate
}
KEYS = tuple(REFERENCE)

# Figure 3 adds fixed E2 doses. Figure 4 changes only ovarian sensitivity to LH.
ADDED_E2_DOSES = (30, 100)  # pg/mL
MENOPAUSE_LH_EXPONENT = 2.0

START_CLOCK_H = 8
SLEEP_START_CLOCK_H = 23
SLEEP_END_CLOCK_H = 7
STEP_H = 1.5 / 3600.0  # 1.5 seconds per Euler step
WARMUP_H = 96.0  # Simulate for 4 days to let system settle
OUTPUT_H = 72.0  # Default analysis window after warmup
FFT_SAMPLE_MINUTES = 7  # Only used by the endocrine FFT sampling option.


def simulate_endocrine(
    output_h=OUTPUT_H,
    warmup_h=WARMUP_H,
    step_h=STEP_H,
    added_e2=0.0,
    for_fft=False,
    *,
    fixed_r=None,
    constant_scn=False,
    e2_only=False,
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
    scn_min=REFERENCE["scn_min"],
    sleep_multiplier=REFERENCE["sleep_multiplier"],
    scn_phase=REFERENCE["scn_phase"],
    gnrh_decay=REFERENCE["gnrh_decay"],
    lh_decay=REFERENCE["lh_decay"],
    e2_decay=REFERENCE["e2_decay"],
):
    """Simulate one parameter setting with Euler's method.

    Full traces include warmup and the closing point. e2_only returns just
    ovarian E2. for_fft samples ovarian E2 every seven minutes after warmup.
    """
    end = round((warmup_h + output_h) / step_h)
    time_h = np.arange(end + 1) * step_h
    clock_h = (time_h + START_CLOCK_H) % 24
    sleep = (clock_h >= SLEEP_START_CLOCK_H) | (clock_h < SLEEP_END_CLOCK_H)

    # The constant SCN condition holds the daily mean and keeps sleep timing unchanged.
    peak = REFERENCE["scn_max"]
    if constant_scn:
        scn = np.full_like(time_h, (peak + scn_min) / 2)
    else:
        phase = 2 * np.pi / 24 * (time_h % 24 - scn_phase)
        wave = (1 + np.cos(phase)) / 2
        scn = scn_min + (peak - scn_min) * wave

    # These Hill equation terms stay constant throughout the run.
    feedback_scale = n_e2_midpoint**e2_feedback_exponent
    inhibition_scale = inhibition_midpoint**inhibition_exponent
    activation_scale = activation_midpoint**activation_exponent

    # Start the pulse clock at zero and set N and R from the initial hormones.
    gnrh, lh, e2, phi = 0.0, 3.0, 15.0, 0.0
    n_state = (
        n_production_rate
        * feedback_scale
        / (feedback_scale + (e2 + added_e2) ** e2_feedback_exponent)
    )
    responsiveness = inhibition_scale / (inhibition_scale + lh**inhibition_exponent)

    # Store the initial state. The parameter sweeps only need the E2 trace.
    full_output = not (e2_only or for_fft)
    e2_trace = np.empty(len(time_h))
    e2_trace[0] = e2
    if full_output:
        n_trace = np.empty(len(time_h))
        gnrh_trace = np.empty(len(time_h))
        lh_trace = np.empty(len(time_h))
        phi_trace = np.empty(len(time_h))
        r_trace = np.empty(len(time_h))
        n_trace[0], gnrh_trace[0], lh_trace[0] = n_state, gnrh, lh
        phi_trace[0], r_trace[0] = phi, responsiveness

    # Every Euler update uses the state at the start of the step.
    for i in range(end):
        # Total E2 suppresses N production.
        feedback = feedback_scale / (feedback_scale + (e2 + added_e2) ** e2_feedback_exponent)
        n_rate = n_production_rate * feedback - n_relaxation * n_state

        # Sleep lengthens the interval. Convert minutes per pulse to pulses per hour.
        m_sleep = sleep_multiplier if sleep[i] else 1.0
        period = m_sleep * (period_min + period_range / (1 + n_state**n_period_exponent))
        phi_rate = 60 / period
        next_phi = phi + step_h * phi_rate

        # GnRH decays between pulses and jumps at each integer crossing of phi.
        gnrh_rate = -gnrh_decay * gnrh
        pulse_count = np.floor(next_phi) - np.floor(phi)
        pulse_jump = 0.0
        if pulse_count:
            drive = n_state**n_amplitude_exponent
            pulse_jump = scn[i] * (drive / (1 + drive))

        # LH stimulates E2 production and reduces ovarian sensitivity.
        lh_rate = lh_gnrh_gain * gnrh - lh_decay * lh
        r_rate = inhibition_scale / (inhibition_scale + lh**inhibition_exponent) - responsiveness
        lh_drive = lh**activation_exponent
        activation = lh_drive / (activation_scale + lh_drive)
        # A fixed R affects production only. We still track the natural response.
        active_r = responsiveness if fixed_r is None else fixed_r
        e2_rate = production_scale * active_r * activation - e2_decay * e2

        # All rates are known, so we can now advance every variable one step.
        phi = next_phi
        n_state = n_state + step_h * n_rate
        gnrh = gnrh + step_h * gnrh_rate + pulse_jump * pulse_count
        lh = lh + step_h * lh_rate
        responsiveness = responsiveness + step_h * r_rate
        e2 = e2 + step_h * e2_rate

        e2_trace[i + 1] = e2
        if full_output:
            n_trace[i + 1], gnrh_trace[i + 1], lh_trace[i + 1] = n_state, gnrh, lh
            phi_trace[i + 1], r_trace[i + 1] = phi, responsiveness

    # Seven-minute samples omit both warmup and the closing endpoint.
    if for_fft:
        start = round(warmup_h / step_h)
        stride = round(FFT_SAMPLE_MINUTES / 60 / step_h)
        return e2_trace[start:-1:stride].copy()
    if e2_only:
        return e2_trace

    return {
        "time_h": time_h,
        "N": n_trace,
        "GnRH": gnrh_trace,
        "LH": lh_trace,
        "E2": e2_trace,
        "phi": phi_trace,
        "R": r_trace,
        "SCN": scn,
        "sleep_indicator": sleep.astype(float),
    }
