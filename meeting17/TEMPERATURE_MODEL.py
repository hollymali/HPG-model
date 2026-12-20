"""Core-temperature model driven by the Meeting 16 HPG model."""

import numpy as np

import MODEL as hpg_model

OUTPUT_H = hpg_model.OUTPUT_H
# The legacy ZT names measure elapsed hours from 08:00. Figures use clock time.
ZT_ZERO_CLOCK_H = hpg_model.START_CLOCK_H


# Thermal measurements and literature-informed scales.
AMBIENT_TEMPERATURE_C = 22.0
INITIAL_TEMPERATURE_C = 37.0

# Body and fat mass come from the same study as the resting heat estimate.
ZENGIN_SHORT_TERM_WT_OVX_BODY_MASS_G = 22.36
ZENGIN_SHORT_TERM_WT_OVX_FAT_MASS_G = 3.98
ZENGIN_SHORT_TERM_WT_OVX_FAT_FRACTION = (
    ZENGIN_SHORT_TERM_WT_OVX_FAT_MASS_G / ZENGIN_SHORT_TERM_WT_OVX_BODY_MASS_G
)
# Formula from Abreu-Viera et al.
MOUSE_SPECIFIC_HEAT_CAL_G_C = 0.9100 - 0.5231 * ZENGIN_SHORT_TERM_WT_OVX_FAT_FRACTION
# Multiply by mass and convert calories to kilocalories.
BODY_HEAT_CAPACITY_KCAL_C = (
    MOUSE_SPECIFIC_HEAT_CAL_G_C * ZENGIN_SHORT_TERM_WT_OVX_BODY_MASS_G / 1000.0
)

# Calibrated near the digitized OVX resting heat (~0.32 kcal/h, Zengin et al., Fig. 5A).
OVX_BACKGROUND_HEAT_KCAL_H = 0.31

ABREU_VIEIRA_REFERENCE_BODY_MASS_G = 26.97
ABREU_VIEIRA_REFERENCE_CONDUCTANCE_KCAL_H_C = 0.0255
# Conductance from Abreu-Viera et al. scaled to mass from Zengin et al.
WHOLE_BODY_CONDUCTANCE_KCAL_H_C = ABREU_VIEIRA_REFERENCE_CONDUCTANCE_KCAL_H_C * (
    ZENGIN_SHORT_TERM_WT_OVX_BODY_MASS_G / ABREU_VIEIRA_REFERENCE_BODY_MASS_G
) ** (2.0 / 3.0)

# Model ceiling relative to basal heat, informed by the Camporez et al. group comparison.
E2_WHOLE_BODY_THERMOGENIC_FRACTION = 0.145
E2_HEAT_HALF_PG_ML = 14.0
E2_HEAT_HILL_COEFFICIENT = 5.0

# Panel B fit for days 4–6. Added E2 is in pg/mL, activity is a fraction of baseline heat.
PREGNANT_ADDED_E2 = 14.0
PREGNANT_ACTIVITY_MULTIPLIER = 0.265

# Activity remains a separate temperature-equivalent input.
ACTIVITY_TEMPERATURE_DIFFERENCE_C = 1.9
ACTIVITY_BOUTS_ZT = (
    (4.0, 9.0, 1.0),  # 12:00 to 17:00 on the model clock
)

# How many degrees C lost per hour per degree of temperature difference
THERMAL_RATE_CONSTANT_H = WHOLE_BODY_CONDUCTANCE_KCAL_H_C / BODY_HEAT_CAPACITY_KCAL_C
# Convert basal and maximal E2 heat inputs to °C per hour.
BASAL_TEMPERATURE_RATE_C_H = OVX_BACKGROUND_HEAT_KCAL_H / BODY_HEAT_CAPACITY_KCAL_C
E2_WHOLE_BODY_THERMOGENIC_GAIN_C_H = E2_WHOLE_BODY_THERMOGENIC_FRACTION * BASAL_TEMPERATURE_RATE_C_H


def zeitgeber_hour(time_h):
    """Return hours since 08:00 on the repeating model day."""

    clock_offset_h = hpg_model.START_CLOCK_H - ZT_ZERO_CLOCK_H
    return (time_h + clock_offset_h) % 24


def e2_heat_hill(e2_pg_ml, half_saturation=None):
    """Return the fraction of maximal heat input activated by current E2."""
    if half_saturation is None:
        half_saturation = E2_HEAT_HALF_PG_ML
    e2_power = e2_pg_ml**E2_HEAT_HILL_COEFFICIENT
    return e2_power / (half_saturation**E2_HEAT_HILL_COEFFICIENT + e2_power)


def activity_drive(time_h):
    """Return the editable piecewise-constant activity schedule."""

    phase_h = np.round(zeitgeber_hour(time_h), 10)  # Stabilize minute boundaries across days
    activity = np.zeros_like(phase_h, dtype=float)

    for start_h, end_h, height in ACTIVITY_BOUTS_ZT:
        start_h, end_h = round(start_h, 10), round(end_h, 10)
        # Include the start and exclude the end. A bout can cross the daily boundary.
        if start_h <= end_h:
            in_bout = (phase_h >= start_h) & (phase_h < end_h)
        else:
            in_bout = (phase_h >= start_h) | (phase_h < end_h)
        activity = np.where(in_bout, height, activity)

    return activity


def temperature_rate(
    temperature_c, e2_pg_ml, activity, activity_multiplier=1.0, half_saturation=None
):
    """Return the rate of core temperature change in degrees Celsius per hour."""
    e2_heat = E2_WHOLE_BODY_THERMOGENIC_GAIN_C_H * e2_heat_hill(e2_pg_ml, half_saturation)
    activity_heat = (
        THERMAL_RATE_CONSTANT_H * activity_multiplier * ACTIVITY_TEMPERATURE_DIFFERENCE_C * activity
    )
    # Only the difference between body and room temperature drives passive heat loss.
    heat_loss = THERMAL_RATE_CONSTANT_H * (temperature_c - AMBIENT_TEMPERATURE_C)
    return BASAL_TEMPERATURE_RATE_C_H + e2_heat + activity_heat - heat_loss


def simulate_temperature(time_h, e2, activity_multiplier=1.0, half_saturation=None):
    """Integrate core temperature on the endocrine time grid."""
    if len(time_h) != len(e2):
        raise ValueError("time_h and e2 must have the same length")

    temperature = np.empty(len(time_h))
    temperature[0] = INITIAL_TEMPERATURE_C
    activity = activity_drive(time_h)
    # Use current E2 and activity for each forward Euler step, including warmup.
    for i, step_h in enumerate(np.diff(time_h)):
        temperature[i + 1] = temperature[i] + step_h * temperature_rate(
            temperature[i], e2[i], activity[i], activity_multiplier, half_saturation
        )
    return temperature


def run(
    output_h=OUTPUT_H,
    pregnant_activity_multiplier=PREGNANT_ACTIVITY_MULTIPLIER,
    *,
    added_e2=None,
    half_saturation=None,
):
    """Return cycling and added-E2 temperature cases after warmup."""
    if added_e2 is None:
        added_e2 = PREGNANT_ADDED_E2
    endocrine = hpg_model.simulate_endocrine(output_h=output_h)
    time_h = endocrine["time_h"]
    cycling_e2 = endocrine["E2"]
    # Added E2 changes feedback, so pregnancy needs its own endocrine simulation.
    pregnant = hpg_model.simulate_endocrine(output_h=output_h, added_e2=added_e2)
    # MODEL returns ovarian E2 alone. Heat production depends on total E2.
    pregnant_e2 = pregnant["E2"] + added_e2
    cycling_temperature = simulate_temperature(time_h, cycling_e2, half_saturation=half_saturation)
    pregnant_temperature = simulate_temperature(
        time_h,
        pregnant_e2,
        activity_multiplier=pregnant_activity_multiplier,
        half_saturation=half_saturation,
    )

    # Remove warmup only after both systems have evolved on the same time grid.
    retained = slice(round(hpg_model.WARMUP_H / hpg_model.STEP_H), None)
    return {
        "hour": time_h[retained] - hpg_model.WARMUP_H,
        "cycling_e2_pg_ml": cycling_e2[retained],
        "pregnant_e2_pg_ml": pregnant_e2[retained],
        "cycling_temperature_c": cycling_temperature[retained],
        "pregnant_temperature_c": pregnant_temperature[retained],
    }
