"""Shared Meeting 16 model with sinusoidal SCN.

Time is in hours from 08:00. The SCN ranges from scn_min to a fixed peak of 267.4.
The default scn_phase of 16 hours puts its peak at midnight.
The sleep multiplier still applies separately from 23:00 to 07:00.
The same Euler updates serve full traces, sampled sweeps and added-E2 experiments.
"""

import numpy as np


"""These are our parameter constants, our simple model sets as many to 1 as possible"""
REFERENCE = {
    "production_scale": 269.3, # Maximum LH-based production, pg/mL
    "activation_midpoint": 0.65, # Half saturation density of LH for stimulation of E2
    "activation_exponent": 4.94, # Hill coefficient for LH stimulation of E2
    "inhibition_midpoint": 0.54, # Half saturation density of LH for inhibition of ovarian responsiveness
    "inhibition_exponent": 4, # Hill coefficient for LH inhibition of ovarian responsiveness
    "n_production_rate": 1.23, # Maximum production rate in dN/dt
    "n_e2_midpoint": 37.92, # Half saturation density of E2 for inhibition of N production
    "e2_feedback_exponent": 4.21, # Hill coefficient for E2 inhibition of N production
    "n_period_exponent": 3.71, # Hill coefficient for N modulated decrease in GnRH interpulse period
    "n_amplitude_exponent": 4.5, # Hill coefficient for N modulated increase in GnRH pulse amplitude
    "n_relaxation": 1.14, # Constant decay term for N
    "lh_gnrh_gain": 0.65, # Maximum GnRH activation of LH production
    "period_min": 56.01, # Shortest waking GnRH interpulse period, min
    "period_range": 9.44, # Difference between longest and shortest waking periods, min
    "scn_min": 21, # Minimum SCN value
    "scn_max": 267.4, # Maximum SCN value
    "sleep_multiplier": 1.60, # GnRH interpulse period multiplier during sleep
    "scn_phase": 16, # SCN peak at midnight, 16 hours from 08:00
    "gnrh_decay": 10.94, # Hourly decay rate
    "lh_decay": 2.08, # Hourly decay rate
    "e2_decay": 1.91, # Hourly decay rate
}
KEYS = tuple(REFERENCE)
START_CLOCK_H = 8
SLEEP_START_CLOCK_H = 23
SLEEP_END_CLOCK_H = 7
STEP_H = 1.5 / 3600. # Solver uses 1.5 second steps, which is equivalent to 1.5/3600 hours
WARMUP_H = 96. # Simulate for 4 days to let system settle
OUTPUT_H = 72. # Simulate for 3 days after warmup to measure behavior


"""Default parameters match the REFERENCE dict"""
def simulate_endocrine(
    output_h=OUTPUT_H,
    warmup_h=WARMUP_H,
    step_h=STEP_H,
    production_scale=269.3,
    activation_midpoint=0.65,
    activation_exponent=4.94,
    inhibition_midpoint=0.54,
    inhibition_exponent=4,
    n_production_rate=1.23,
    n_e2_midpoint=37.92,
    e2_feedback_exponent=4.21,
    n_period_exponent=3.71,
    n_amplitude_exponent=4.5,
    n_relaxation=1.14,
    lh_gnrh_gain=0.65,
    period_min=56.01,
    period_range=9.44,
    scn_min=21,
    sleep_multiplier=1.60,
    scn_phase=16,
    gnrh_decay=10.94,
    lh_decay=2.08,
    e2_decay=1.91,
    added_e2=0.0,
    for_fft=False,
):
    """
    Integration begins at 08:00 (time zero). Normal mode includes the warmup.
    for_fft=True returns only ovarian E2, sampled every seven minutes after warmup
    over output_h hours (excluding the endpoint). Time remains the last axis.
    """
    end = round((warmup_h + output_h) / step_h)
    time_h = np.arange(end + 1) * step_h
    shape = np.broadcast(scn_min, sleep_multiplier, activation_exponent,
                         inhibition_exponent, e2_feedback_exponent,
                         n_period_exponent, n_amplitude_exponent, added_e2).shape
    if for_fft:
        fft_e2 = []
        start = round(warmup_h / step_h)
        every = round((7 / 60) / step_h)  # 280 steps at the default 1.5 s step.

    # Create array with hours converted to clock time (ZT).
    clock_h = (time_h + START_CLOCK_H) % 24
    # Create sleep boolean mask where Licinio subjects slept.
    sleep = (clock_h >= SLEEP_START_CLOCK_H) | (clock_h < SLEEP_END_CLOCK_H)

    # The SCN sweep changes the minimum while keeping the peak fixed.
    scn_max = REFERENCE["scn_max"]

    # Initialize values, one independent state per parameter setting.
    gnrh, lh, e2, phi = (np.full(shape, value) for value in (0., 3., 15., 0.))
    n_state = (
        n_production_rate * n_e2_midpoint**e2_feedback_exponent
        / (n_e2_midpoint**e2_feedback_exponent + (e2 + added_e2)**e2_feedback_exponent)
    )
    responsiveness = (
        inhibition_midpoint**inhibition_exponent
        / (inhibition_midpoint**inhibition_exponent + lh**inhibition_exponent)
    )

    if not for_fft:
        # Full traces for normal graph output, including the initial state.
        n_trace, gnrh_trace, lh_trace, e2_trace, phi_trace, r_trace = (
            np.empty((*shape, len(time_h))) for _ in range(6)
        )
        n_trace[..., 0], gnrh_trace[..., 0], lh_trace[..., 0] = n_state, gnrh, lh
        e2_trace[..., 0], phi_trace[..., 0], r_trace[..., 0] = e2, phi, responsiveness

    # Programmatically perform Euler's method.
    for i in range(len(time_h) - 1):
        # Compute the sinusoidal SCN value at this time.
        scn = scn_min + (scn_max - scn_min) * (
            (1 + np.cos(2 * np.pi / 24 * (time_h[i] % 24 - scn_phase))) / 2
        )
        # Use the sleep multiplier if sleep is True, and 1 otherwise.
        m_sleep = sleep_multiplier if sleep[i] else 1.
        if for_fft and start <= i < end and (i - start) % every == 0:
            fft_e2.append(e2)

        # Every update uses the state at the start of this Euler step.
        # Estradiol feedback on N. n_rate is the same shape as e2, which we made an array that accomodates all params
        n_rate = (
            n_production_rate * (
                n_e2_midpoint**e2_feedback_exponent
                / (n_e2_midpoint**e2_feedback_exponent + (e2 + added_e2)**e2_feedback_exponent)
            )
            - n_relaxation * n_state
        )
        # GnRH interpulse period and pulse timer.
        period = m_sleep * (period_min + period_range / (1 + n_state**n_period_exponent))
        phi_rate = 60 / period # How many cycles per hour
        next_phi = phi + step_h * phi_rate

        # GnRH decays between pulses and jumps at each integer crossing of phi.
        gnrh_rate = -gnrh_decay * gnrh
        pulse_jump = scn * (
            n_state**n_amplitude_exponent / (1 + n_state**n_amplitude_exponent)
        )
        pulse_count = np.floor(next_phi) - np.floor(phi) # Equals 1 if time for pulse

        # Luteinizing hormone, ovarian sensitivity, and ovarian estradiol.
        lh_rate = lh_gnrh_gain * gnrh - lh_decay * lh
        r_rate = (
            inhibition_midpoint**inhibition_exponent
            / (inhibition_midpoint**inhibition_exponent + lh**inhibition_exponent)
            - responsiveness
        )
        e2_rate = (
            production_scale * responsiveness * (
                lh**activation_exponent
                / (activation_midpoint**activation_exponent + lh**activation_exponent)
            )
            - e2_decay * e2
        )

        next_n = n_state + step_h * n_rate
        next_gnrh = gnrh + step_h * gnrh_rate + pulse_jump * pulse_count
        next_lh = lh + step_h * lh_rate
        next_r = responsiveness + step_h * r_rate
        next_e2 = e2 + step_h * e2_rate
        phi, n_state, gnrh, lh = next_phi, next_n, next_gnrh, next_lh
        responsiveness, e2 = next_r, next_e2
        if not for_fft:
            n_trace[..., i + 1], gnrh_trace[..., i + 1], lh_trace[..., i + 1] = n_state, gnrh, lh
            e2_trace[..., i + 1], phi_trace[..., i + 1], r_trace[..., i + 1] = e2, phi, responsiveness
    if for_fft:
        return np.stack(fft_e2, axis=-1)

    minima = np.asarray(scn_min)[..., None]
    scn_trace = minima + (scn_max - minima) * (
        (1 + np.cos(2 * np.pi / 24 * (time_h % 24 - scn_phase))) / 2
    )
    return dict(time_h=time_h, N=n_trace, GnRH=gnrh_trace, LH=lh_trace,
                E2=e2_trace, phi=phi_trace, R=r_trace,
                SCN=scn_trace, sleep_indicator=sleep.astype(float))

