"""Save the temperature traces for Figure 6 and power percentages for Figure 5."""

import csv
from pathlib import Path

import numpy as np

import TEMPERATURE_MODEL as thermal

DATA = Path(__file__).resolve().parent / "data"
PERIODS = np.array([24, 12, 8, 6, 4])  # Hours per cycle in Table S1.
FIRST_DAY = 4
WINDOW_H = 72  # Days 4–6 after warmup.
SAMPLES_PER_HOUR = 12  # One temperature every five minutes.


def model_temperatures():
    """Sample days 4–6 after warmup every five minutes, excluding the closing endpoint."""
    start = (FIRST_DAY - 1) * 24
    model = thermal.run(output_h=start + WINDOW_H)
    hours = np.arange(WINDOW_H * SAMPLES_PER_HOUR) / SAMPLES_PER_HOUR
    control = np.interp(start + hours, model["hour"], model["cycling_temperature_c"])
    pregnant = np.interp(start + hours, model["hour"], model["pregnant_temperature_c"])
    return hours, control, pregnant


def mouse_power():
    """Average the seven mice per group before computing percentages."""
    table = np.genfromtxt(
        DATA / "mouse_power.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    powers = np.column_stack([table[f"power_{p}h"] for p in PERIODS])
    control = powers[table["group"] == "CTL"]
    pregnant = powers[table["group"] == "PRE"]
    return control.mean(axis=0), pregnant.mean(axis=0)


def power_percentages(control, pregnant):
    """Use the exact FFT bin for each period and the group means from Table S1."""
    bins = WINDOW_H // PERIODS
    model_ctl, model_pre = abs(np.fft.rfft([control, pregnant])[:, bins]) ** 2
    mouse_ctl, mouse_pre = mouse_power()

    # Panel A compares each control rhythm to 24 h. Panel B compares pregnancy to control.
    return zip(
        PERIODS,
        100 * mouse_ctl / mouse_ctl[0],
        100 * model_ctl / model_ctl[0],
        100 * mouse_pre / mouse_ctl,
        100 * model_pre / model_ctl,
    )


def main():
    hours, control, pregnant = model_temperatures()
    power = power_percentages(control, pregnant)
    days = FIRST_DAY + (hours // 24).astype(int)

    with (DATA / "model_temperature.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["model_day", "time_h_from_0800", "nonpregnant_c", "pregnant_c"])
        writer.writerows(zip(days, hours % 24, control, pregnant))

    with (DATA / "rhythm_power.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            [
                "period_h",
                "mouse_strength_pct",
                "model_strength_pct",
                "mouse_retained_pct",
                "model_retained_pct",
            ]
        )
        writer.writerows(power)


if __name__ == "__main__":
    main()
