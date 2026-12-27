"""Simulate hormone pulses and ovarian estradiol (E2) on a clock starting at 08:00.

N is the KNDy signal that sets GnRH pulse timing and size. LH drives the ovary,
R tracks its sensitivity to LH, and total E2 feeds back to N.
"""

# NumPy lets us calculate a whole series of numbers at once. "as np" gives it a short
# name.
import numpy as np

# Each experiment overrides only the baseline parameters it changes.
# A dictionary pairs each name (a key in quotes) with its value. For example,
# REFERENCE["scn_min"] looks up 21. Changing one setting in a call below leaves the other
# defaults in place.
# A midpoint gives the input for a half response. A Hill exponent controls how sharply the
# response changes near that midpoint.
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
# Looping over a dictionary gives its keys. tuple keeps those names in a fixed order.
KEYS = tuple(REFERENCE)

# Figure 3 adds fixed E2 doses. Figure 4 changes only ovarian sensitivity to LH.
# The comma separates two doses to try in separate simulations.
ADDED_E2_DOSES = (30, 100)  # pg/mL
# This value replaces inhibition_exponent in the menopause comparison.
MENOPAUSE_LH_EXPONENT = 2.0

# Clock hours use a 24-hour day. Elapsed hour zero means 08:00.
START_CLOCK_H = 8
# Sleep starts at 23:00 and continues across midnight until just before 07:00.
SLEEP_START_CLOCK_H = 23
SLEEP_END_CLOCK_H = 7
# There are 3,600 seconds in an hour. Rates below are per hour, so the step must be in
# hours too.
STEP_H = 1.5 / 3600.0  # 1.5 seconds per Euler step
WARMUP_H = 96.0  # Simulate for 4 days to let system settle
OUTPUT_H = 72.0  # Default analysis window after warmup
FFT_SAMPLE_MINUTES = 7  # Only used by the endocrine FFT sampling option.


# "def" defines a function. Its indented body runs each time another script calls it.
# For example, simulate_endocrine(output_h=24) keeps one day after warmup. Each "=" below
# gives the default used when the caller leaves that argument out.
def simulate_endocrine(
    output_h=OUTPUT_H,
    warmup_h=WARMUP_H,
    step_h=STEP_H,
    # This constant contribution affects feedback. We track ovarian E2 separately.
    added_e2=0.0,
    # True asks for widely spaced samples for frequency analysis (the FFT).
    for_fft=False,
    # After the bare *, callers must name each argument, as in e2_only=True.
    *,
    e2_only=False,
    # Each line looks up one default in the dictionary above. The names on the left become
    # variables inside this function.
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

    Full traces include warmup and the closing point. e2_only returns the
    same ovarian E2 array without storing the other state traces. for_fft
    takes precedence and samples ovarian E2 every seven minutes after warmup.
    """
    # Divide the total duration by the length of one step to count updates. round gives a
    # whole number we can use as an index.
    end = round((warmup_h + output_h) / step_h)
    # arange stops before its argument. For 3 updates we need 4 times, numbered 0 to 3,
    # because we also store the starting point.
    time_h = np.arange(end + 1) * step_h
    # Add the start hour to every time. % gives the remainder, so 17 hours after 08:00
    # becomes (17 + 8) % 24 = 1, or 01:00.
    clock_h = (time_h + START_CLOCK_H) % 24
    # Each comparison makes an array of True/False answers. | means "or" at each time, so
    # times on either side of midnight can count as sleep.
    sleep = (clock_h >= SLEEP_START_CLOCK_H) | (clock_h < SLEEP_END_CLOCK_H)

    # One full cosine cycle is 2*pi radians. Subtracting the peak hour makes the angle
    # zero at the peak of the daily clock signal (SCN).
    phase = 2 * np.pi / 24 * (time_h % 24 - scn_phase)
    # Cosine ranges from -1 to 1. Adding 1 and dividing by 2 puts it between 0 and 1.
    wave = (1 + np.cos(phase)) / 2
    # Stretch this wave to span the distance between the two SCN limits, then add the
    # minimum so the lowest point lands on it.
    scn = scn_min + (REFERENCE["scn_max"] - scn_min) * wave

    # These Hill equation terms stay constant throughout the run.
    # ** means "raised to a power". Calculate each midpoint raised to its own exponent
    # once, then reuse it in every step of the loop.
    feedback_scale = n_e2_midpoint**e2_feedback_exponent
    # This term sets the scale for LH reducing ovarian sensitivity.
    inhibition_scale = inhibition_midpoint**inhibition_exponent
    # This one sets the scale for LH stimulating E2 production.
    activation_scale = activation_midpoint**activation_exponent

    # Start the pulse clock at zero and set N and R from the initial hormones.
    # Commas assign the four numbers in order. phi counts cycles, including the fraction
    # of the current cycle already completed.
    gnrh, lh, e2, phi = 0.0, 3.0, 15.0, 0.0
    # Parentheses let one calculation span several lines. Multiply the maximum production
    # rate by the initial feedback fraction. As total E2 rises, the denominator grows and
    # this fraction falls.
    n_state = (
        n_production_rate
        * feedback_scale
        / (feedback_scale + (e2 + added_e2) ** e2_feedback_exponent)
    )
    # Start R at the sensitivity corresponding to the initial LH level. At the inhibition
    # midpoint, the denominator is twice the numerator, giving R = 0.5.
    responsiveness = inhibition_scale / (inhibition_scale + lh**inhibition_exponent)

    # Store the initial state. The parameter sweeps only need the E2 trace.
    # Store all variables only if neither of the two shorter output options was requested.
    full_output = not (e2_only or for_fft)
    # len counts time points. empty reserves that many slots without filling them with
    # meaningful values. We will write each slot before reading it.
    e2_trace = np.empty(len(time_h))
    # Python starts counting at 0, so this saves E2 at the very first time.
    e2_trace[0] = e2
    # Only the indented lines under this if run when full_output is True.
    if full_output:
        # Reserve one history each for N, the two hormones GnRH and LH, the pulse clock
        # and ovarian sensitivity R. Each history uses the same time indices.
        n_trace = np.empty(len(time_h))
        gnrh_trace = np.empty(len(time_h))
        lh_trace = np.empty(len(time_h))
        phi_trace = np.empty(len(time_h))
        r_trace = np.empty(len(time_h))
        # Fill slot 0 of each history in the same order as the values on the right.
        n_trace[0], gnrh_trace[0], lh_trace[0] = n_state, gnrh, lh
        phi_trace[0], r_trace[0] = phi, responsiveness

    # Every Euler update uses the state at the start of the step.
    # range(end) gives i = 0 through end - 1. At step i, read the current values and
    # calculate what to put in slot i + 1.
    for i in range(end):
        # Total E2 suppresses N production.
        # Add the fixed dose to ovarian E2 before calculating the fraction of N production
        # still active.
        feedback = feedback_scale / (feedback_scale + (e2 + added_e2) ** e2_feedback_exponent)
        # Net change per hour equals production minus loss. The loss grows with the amount
        # of N already present.
        n_rate = n_production_rate * feedback - n_relaxation * n_state

        # Sleep lengthens the interval. Convert minutes per pulse to pulses per hour.
        # This inline if chooses a multiplier for this time only. Multiplying by 1 leaves
        # the waking interval unchanged.
        m_sleep = sleep_multiplier if sleep[i] else 1.0
        # Higher N makes the fraction smaller, bringing the waking interval closer to
        # period_min. Apply the sleep factor to the entire interval.
        period = m_sleep * (period_min + period_range / (1 + n_state**n_period_exponent))
        # A 60-minute period gives 1 cycle per hour. A 90-minute period gives 2/3 of a
        # cycle per hour.
        phi_rate = 60 / period
        # Multiply cycles per hour by hours elapsed to find the fraction of a cycle to
        # add.
        next_phi = phi + step_h * phi_rate

        # GnRH decays between pulses and jumps at each integer crossing of phi.
        # The minus sign represents removal. More GnRH means a larger loss per hour.
        gnrh_rate = -gnrh_decay * gnrh
        # floor rounds down to completed cycles. Moving from 0.99 to 1.01 crosses one
        # boundary, so the difference is 1. Moving from 1.01 to 1.02 gives 0.
        pulse_count = np.floor(next_phi) - np.floor(phi)
        # Reset the pulse size so a previous pulse cannot carry over to this step.
        pulse_jump = 0.0
        # Python treats zero as false. Only calculate a jump if a cycle finished.
        if pulse_count:
            # Raise N to the exponent that controls how sharply pulse size responds to N.
            drive = n_state**n_amplitude_exponent
            # The fraction approaches 1 for large drive. Multiply it by the SCN value at
            # index i to get the size of one pulse.
            pulse_jump = scn[i] * (drive / (1 + drive))

        # LH stimulates E2 production and reduces ovarian sensitivity.
        # GnRH supplies the production term for LH. Subtract the amount of LH cleared per
        # hour.
        lh_rate = lh_gnrh_gain * gnrh - lh_decay * lh
        # The fraction gives the target R at this LH level. Subtract current R so
        # sensitivity falls when it is above that target and rises when it is below.
        r_rate = inhibition_scale / (inhibition_scale + lh**inhibition_exponent) - responsiveness
        # Use the separate activation exponent for LH's effect on E2 production.
        lh_drive = lh**activation_exponent
        # Convert that drive to a fraction of full activation. It reaches 0.5 at
        # activation_midpoint.
        activation = lh_drive / (activation_scale + lh_drive)
        # Scale maximum production by both R and activation, then subtract clearance of
        # ovarian E2.
        e2_rate = production_scale * responsiveness * activation - e2_decay * e2

        # All rates are known, so we can now advance every variable one step.
        # The pulse clock was advanced above so we could detect a crossing.
        phi = next_phi
        # Euler's rule adds a rate times the step duration to the old value.
        n_state = n_state + step_h * n_rate
        # Decay acts over time. Each pulse is an immediate jump, so only the decay rate is
        # multiplied by step_h.
        gnrh = gnrh + step_h * gnrh_rate + pulse_jump * pulse_count
        # Apply the same Euler rule to LH, sensitivity and ovarian E2 using their
        # respective rates.
        lh = lh + step_h * lh_rate
        responsiveness = responsiveness + step_h * r_rate
        e2 = e2 + step_h * e2_rate

        # Save the new E2 one slot after i, keeping the old value at i intact.
        e2_trace[i + 1] = e2
        # For a full run, save the other five updated values in that same time slot.
        if full_output:
            n_trace[i + 1], gnrh_trace[i + 1], lh_trace[i + 1] = n_state, gnrh, lh
            phi_trace[i + 1], r_trace[i + 1] = phi, responsiveness

    # Seven-minute samples omit both warmup and the closing endpoint.
    # return exits the function, so this option wins if both flags are True.
    if for_fft:
        # Convert warmup hours into the index of the first sample to keep.
        start = round(warmup_h / step_h)
        # Convert seven minutes to hours, then to a step count (280 at 1.5 seconds per
        # step).
        stride = round(FFT_SAMPLE_MINUTES / 60 / step_h)
        # A slice is [start:stop:spacing]. Stop before -1 (the last point). copy makes an
        # independent array so we can release the long history.
        return e2_trace[start:-1:stride].copy()
    # The second option keeps every E2 time point, including warmup.
    if e2_only:
        return e2_trace

    # Otherwise return a dictionary. For example, result["LH"][10] and
    # result["time_h"][10] refer to the same instant. "E2" holds ovarian E2 alone.
    return {
        "time_h": time_h,
        "N": n_trace,
        "GnRH": gnrh_trace,
        "LH": lh_trace,
        "E2": e2_trace,
        "phi": phi_trace,
        "R": r_trace,
        "SCN": scn,
        # Convert True and False to 1.0 and 0.0 so the sleep flag can be plotted as
        # numbers.
        "sleep_indicator": sleep.astype(float),
    }
