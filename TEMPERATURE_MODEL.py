"""Simulate mouse core temperature from E2, activity and heat loss.

run() returns both conditions on the same clock after warmup.
"""

# NumPy (np for short) lets one calculation work on a whole array of time points.
import numpy as np

# This gives MODEL.py the local name hpg_model. A dot selects a value or function from
# that file.
import MODEL as hpg_model

# Reuse the hormone model's default duration so the two simulations cover the same hours.
OUTPUT_H = hpg_model.OUTPUT_H
# Activity times are hours since the start of the model day (08:00).
# ZT zero is the start of the daily activity schedule. Here it coincides with 08:00.
ZT_ZERO_CLOCK_H = hpg_model.START_CLOCK_H

# Room temperature and initial body temperature.
# The room stays at 22 °C. Only the mouse starts at 37 °C and changes over time.
AMBIENT_TEMPERATURE_C = 22.0
INITIAL_TEMPERATURE_C = 37.0

# Specific heat is in cal/(g·°C). Use kcal for whole-body heat and conductance.
# Body and fat mass come from the same study as the resting heat estimate.
# These are the total mass and the part made up of fat, both in grams.
ZENGIN_SHORT_TERM_WT_OVX_BODY_MASS_G = 22.36
ZENGIN_SHORT_TERM_WT_OVX_FAT_MASS_G = 3.98
# Divide fat mass by total mass. Grams cancel, so the result is a fraction (about 0.18).
ZENGIN_SHORT_TERM_WT_OVX_FAT_FRACTION = (
    ZENGIN_SHORT_TERM_WT_OVX_FAT_MASS_G / ZENGIN_SHORT_TERM_WT_OVX_BODY_MASS_G
)
# Use the fat fraction to estimate specific heat (Abreu-Vieira et al.).
# Parentheses let the calculation continue onto the next line. A larger fat fraction
# lowers this estimate of the heat needed to warm one gram by 1 °C.
MOUSE_SPECIFIC_HEAT_CAL_G_C = (
    0.91 - 0.5231 * ZENGIN_SHORT_TERM_WT_OVX_FAT_FRACTION
)
# Specific heat (cal/g/°C) × mass (g) ÷ 1,000 cal/kcal gives kcal/°C.
# round(value, 5) keeps five decimal places because whole-body heat capacity in kcal/°C is
# small.
BODY_HEAT_CAPACITY_KCAL_C = round(
    MOUSE_SPECIFIC_HEAT_CAL_G_C * ZENGIN_SHORT_TERM_WT_OVX_BODY_MASS_G / 1000, 5
)

# Calibrated near the digitized OVX resting heat (~0.32 kcal/h, Zengin et al., Fig. 5A).
# This supplies heat even when activity and the E2 contribution are both zero.
OVX_BACKGROUND_HEAT_KCAL_H = 0.31

# Pair the reference mouse mass with the heat it loses per hour for each degree above room
# temperature.
ABREU_VIEIRA_REFERENCE_BODY_MASS_G = 26.97
ABREU_VIEIRA_REFERENCE_CONDUCTANCE_KCAL_H_C = 0.0255
# Conductance from Abreu-Vieira et al. scaled to mass from Zengin et al.
# Multiply the reference conductance by a size adjustment. ** raises the mass ratio to the
# power 2/3. A ratio of 1 would leave conductance unchanged.
WHOLE_BODY_CONDUCTANCE_KCAL_H_C = round(
    ABREU_VIEIRA_REFERENCE_CONDUCTANCE_KCAL_H_C * (
        ZENGIN_SHORT_TERM_WT_OVX_BODY_MASS_G / ABREU_VIEIRA_REFERENCE_BODY_MASS_G
    ) ** (2.0 / 3.0),
    # The second argument to round sets the number of decimal places.
    5,
)

# Model ceiling relative to basal heat, informed by the Camporez et al. group comparison.
# At full activation, the extra heat from E2 is 14.5% of basal heat in this model.
E2_WHOLE_BODY_THERMOGENIC_FRACTION = 0.145
# At this E2 concentration, half of that extra heat is produced.
E2_HEAT_HALF_PG_ML = 14.0
# The Hill exponent controls how sharply the response rises near that concentration.
E2_HEAT_HILL_COEFFICIENT = 5.0

# Pregnancy adds E2 (pg/mL) and reduces heat from activity throughout the run.
# The pregnancy run adds a fixed amount to ovarian E2 and keeps 26.5% of the usual
# activity heat.
PREGNANT_ADDED_E2 = 14.0
PREGNANT_ACTIVITY_MULTIPLIER = 0.265

# Each activity interval gives a start hour, end hour and relative intensity.
# This sets the temperature difference that sustained activity at intensity 1 would
# produce at equilibrium, with other inputs fixed.
ACTIVITY_TEMPERATURE_DIFFERENCE_C = 1.9
# The outer parentheses hold a collection of bouts. The trailing comma keeps it a tuple
# even with just one bout. The inner tuple contains three numbers.
ACTIVITY_BOUTS_ZT = (
    (4.0, 9.0, 1.0),  # 12:00 to 17:00 on the model clock
)

# Heat loss per hour for each degree above room temperature.
# Dividing kcal/(h·°C) by kcal/°C leaves 1/h. Multiplying this rate by a temperature
# difference later gives the cooling rate in °C/h.
THERMAL_RATE_CONSTANT_H = (
    WHOLE_BODY_CONDUCTANCE_KCAL_H_C / BODY_HEAT_CAPACITY_KCAL_C
)
# Convert basal and maximal E2 heat inputs to °C per hour.
# Dividing heat per hour by heat per degree gives the warming rate from basal heat alone.
BASAL_TEMPERATURE_RATE_C_H = (
    OVX_BACKGROUND_HEAT_KCAL_H / BODY_HEAT_CAPACITY_KCAL_C
)
# Use the same conversion for the maximum extra heat from E2.
E2_WHOLE_BODY_THERMOGENIC_GAIN_C_H = (
    E2_WHOLE_BODY_THERMOGENIC_FRACTION * OVX_BACKGROUND_HEAT_KCAL_H / BODY_HEAT_CAPACITY_KCAL_C
)


# def defines a reusable function. Its indented lines run when the function is called.
def zeitgeber_hour(time_h):
    """Wrap elapsed time onto the repeating 24-hour activity schedule."""
    # The offset is zero when the two clocks start together.
    offset = hpg_model.START_CLOCK_H - ZT_ZERO_CLOCK_H
    # % 24 keeps the remainder after whole days. Elapsed hours 4 and 28 both map to
    # schedule hour 4.
    return (time_h + offset) % 24


# None means the caller left the choice of the half-saturation concentration to this
# function.
def e2_heat_hill(e2_pg_ml, half_saturation=None):
    """Return the fraction of maximal heat input activated by current E2."""
    # Use the default only when there is no supplied value. Figure 7 can pass its own
    # value.
    if half_saturation is None:
        half_saturation = E2_HEAT_HALF_PG_ML
    # ** raises each E2 concentration to the Hill exponent.
    e2_power = e2_pg_ml**E2_HEAT_HILL_COEFFICIENT
    # When E2 equals half_saturation the two terms below the fraction bar are equal, so
    # the result is 1/2. Return this fraction to the caller.
    return e2_power / (half_saturation**E2_HEAT_HILL_COEFFICIENT + e2_power)


def activity_drive(time_h):
    """Set activity to the scheduled intensity during each bout and zero otherwise."""
    # Avoid rounding errors at the start and end of a bout.
    # Round schedule hours to ten decimal places so a time very close to 4.0 is treated
    # consistently at the boundary.
    phase_h = np.round(zeitgeber_hour(time_h), 10)
    # Start with zero activity at every time. zeros_like copies the shape, and float
    # allows fractional intensities.
    activity = np.zeros_like(phase_h, dtype=float)

    # Each trip through the loop unpacks one tuple. For (4, 9, 1), start_h gets 4, end_h
    # gets 9 and height gets 1.
    for start_h, end_h, height in ACTIVITY_BOUTS_ZT:
        # Round the two limits to the same precision used for the schedule hours.
        start_h, end_h = round(start_h, 10), round(end_h, 10)
        # Include the start and exclude the end. A bout can cross the daily boundary.
        # A bout like 4 to 9 fits within one schedule day.
        if start_h <= end_h:
            # & requires both comparisons to be true at the same time point. The result is
            # a True/False array called a mask.
            in_bout = (phase_h >= start_h) & (phase_h < end_h)
        # A bout like 22 to 2 wraps into the next schedule day.
        else:
            # | accepts either part of that bout, from 22 onward or before 2.
            in_bout = (phase_h >= start_h) | (phase_h < end_h)
        # For each True entry use height. Otherwise keep any activity already assigned
        # there.
        activity = np.where(in_bout, height, activity)

    # Give the completed array back to the code that asked for it.
    return activity


def temperature_rate(
    # A multiplier of 1 leaves activity unchanged. The caller can also override the E2
    # midpoint.
    temperature_c, e2_pg_ml, activity, activity_multiplier=1.0, half_saturation=None
):
    """Add basal, E2 and activity heat, then subtract heat loss (°C per hour)."""
    # Multiply the maximum E2 warming rate by the fraction active at the current
    # concentration.
    e2_heat = E2_WHOLE_BODY_THERMOGENIC_GAIN_C_H * e2_heat_hill(e2_pg_ml, half_saturation)
    # Convert the activity temperature difference to a rate and scale it by the condition
    # and the scheduled intensity.
    activity_heat = (
        THERMAL_RATE_CONSTANT_H * activity_multiplier * ACTIVITY_TEMPERATURE_DIFFERENCE_C * activity
    )
    # Each additional degree above room temperature increases hourly heat loss by the same
    # amount.
    heat_loss = THERMAL_RATE_CONSTANT_H * (temperature_c - AMBIENT_TEMPERATURE_C)
    # A positive result means warming and a negative result means cooling.
    return BASAL_TEMPERATURE_RATE_C_H + e2_heat + activity_heat - heat_loss


def simulate_temperature(time_h, e2, activity_multiplier=1.0, half_saturation=None):
    """Integrate core temperature on the endocrine time grid."""
    # len counts entries. != means "different from". We need one E2 reading per time.
    if len(time_h) != len(e2):
        # Stop with an explanation if those readings cannot be paired.
        raise ValueError("time_h and e2 must have the same length")

    # Reserve one slot per time. np.empty leaves each slot uninitialized until we assign
    # it.
    temperature = np.empty(len(time_h))
    # Index 0 is the starting point, before any heating or cooling steps.
    temperature[0] = INITIAL_TEMPERATURE_C
    # Build the whole schedule once so the loop can look up each intensity by index.
    activity = activity_drive(time_h)
    # Use current E2 and activity for each forward Euler step, including warmup.
    # diff subtracts neighboring times. For [0, 0.1, 0.3] the gaps are 0.1 and 0.2 hours.
    # enumerate pairs each gap with its starting index i (0, then 1).
    for i, step_h in enumerate(np.diff(time_h)):
        # Forward Euler means next temperature = current temperature + hours elapsed times
        # the current rate. The three [i] lookups use the same starting instant.
        temperature[i + 1] = temperature[i] + step_h * temperature_rate(
            temperature[i], e2[i], activity[i], activity_multiplier, half_saturation
        )
    # After the loop, return the full temperature history.
    return temperature


def run(
    # The first two arguments have defaults. The * requires callers to name added_e2 and
    # half_saturation if they supply them.
    output_h=OUTPUT_H,
    pregnant_activity_multiplier=PREGNANT_ACTIVITY_MULTIPLIER,
    *,
    added_e2=None,
    half_saturation=None,
):
    """Run the nonpregnant and pregnant models and return both after warmup."""
    # Use the pregnancy default when omitted. Passing 0 explicitly keeps the dose at zero.
    if added_e2 is None:
        added_e2 = PREGNANT_ADDED_E2

    # Added E2 changes hormone feedback, so each condition needs its own run.
    # Run the hormone model with its usual feedback for the requested number of hours.
    cycling = hpg_model.simulate_endocrine(output_h=output_h)
    # Repeat with the extra E2 included in the feedback calculation.
    pregnant = hpg_model.simulate_endocrine(output_h=output_h, added_e2=added_e2)
    # The two runs share a clock. Look up its array by the dictionary key "time_h".
    time_h = cycling["time_h"]

    # The hormone model returns ovarian E2. Heat production depends on total E2.
    # In the cycling condition, ovarian E2 is the entire input to the heat calculation.
    cycling_e2 = cycling["E2"]
    # Add the dose to each ovarian E2 reading to get the concentration driving heat
    # production.
    pregnant_e2 = pregnant["E2"] + added_e2
    # Use the default activity multiplier of 1 for the cycling mouse.
    cycling_temperature = simulate_temperature(time_h, cycling_e2, half_saturation=half_saturation)
    # Use the same times and midpoint for pregnancy, but pass the pregnancy E2 series and
    # reduced activity multiplier.
    pregnant_temperature = simulate_temperature(
        time_h,
        pregnant_e2,
        activity_multiplier=pregnant_activity_multiplier,
        half_saturation=half_saturation,
    )

    # Remove warmup only after both systems have evolved on the same time grid.
    # Divide hours by hours per step to find the first index to keep. slice(start, None)
    # means "from start through the end" and can be reused on each array.
    retained = slice(round(hpg_model.WARMUP_H / hpg_model.STEP_H), None)
    # Return a dictionary of matching series. Each quoted key names one array.
    return {
        # Subtract the warmup duration so the first kept time reads 0 hours.
        "hour": time_h[retained] - hpg_model.WARMUP_H,
        # Keep both E2 series and both temperatures at exactly the same indices.
        "cycling_e2_pg_ml": cycling_e2[retained],
        "pregnant_e2_pg_ml": pregnant_e2[retained],
        "cycling_temperature_c": cycling_temperature[retained],
        "pregnant_temperature_c": pregnant_temperature[retained],
    }
