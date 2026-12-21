"""Generate the temperature traces and the four series of bars for Meeting 17."""

import csv
from pathlib import Path

import numpy as np

import TEMPERATURE_MODEL as thermal

DATA = Path(__file__).resolve().parent / "data"
PERIODS = np.array([24, 12, 8, 6, 4])


def model_temperatures():
    """Sample days 4–6 after warmup every five minutes, excluding the closing endpoint."""
    model = thermal.run(output_h=6 * 24)
    hours = np.arange(72 * 12) / 12
    control = np.interp(72 + hours, model["hour"], model["cycling_temperature_c"])
    pregnant = np.interp(72 + hours, model["hour"], model["pregnant_temperature_c"])
    return hours, control, pregnant


def mouse_power():
    """Average the seven mice per group before computing percentages."""
    table = np.genfromtxt(
        DATA / "mouse_power.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    powers = np.column_stack([table[f"power_{p}h"] for p in PERIODS])
    return powers[table["group"] == "CTL"].mean(axis=0), powers[table["group"] == "PRE"].mean(
        axis=0
    )


def main():
    hours, control, pregnant = model_temperatures()
    # Exact FFT bins for the five plotted periods in a 72-hour window.
    bins = 72 // PERIODS
    model_ctl, model_pre = abs(np.fft.rfft([control, pregnant])[:, bins]) ** 2
    mouse_ctl, mouse_pre = mouse_power()

    with (DATA / "model_temperature.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["model_day", "time_h_from_0800", "nonpregnant_c", "pregnant_c"])
        writer.writerows(zip(4 + (hours // 24).astype(int), hours % 24, control, pregnant))

    # Panel A uses 24 h as the reference. Panel B uses control power at each period.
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
        writer.writerows(
            zip(
                PERIODS,
                100 * mouse_ctl / mouse_ctl[0],
                100 * model_ctl / model_ctl[0],
                100 * mouse_pre / mouse_ctl,
                100 * model_pre / model_ctl,
            )
        )


if __name__ == "__main__":
    main()
