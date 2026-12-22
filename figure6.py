"""Figure 6. Compare fixed mouse recordings with the two model day 6 traces."""

import csv

import matplotlib.pyplot as plt
import numpy as np

import TEMPERATURE_MODEL as thermal
from MODEL import START_CLOCK_H
from plotting import (
    ACTIVITY_SHADE,
    HERE,
    IVY_COLOR,
    NONPREGNANT_COLOR,
    PREGNANT_COLOR,
    read_named_csv,
)

SAMPLES_PER_DAY = 24 * 12  # Five-minute readings.


def mouse_day(filename, start_day):
    """Read one 24-hour recording from 15:00, aligned to 08:00 on the model clock."""
    values = []
    with (HERE / "data" / filename).open(encoding="utf-8-sig", newline="") as file:
        rows = csv.DictReader(file)

        # Start at 15:00, seven hours after the model's 08:00 start.
        # Keep only the temperature so values[0] is the 15:00 reading.
        for row in rows:
            if int(row["days"]) == start_day and row["Timestamp"].endswith("15:00:00"):
                values.append(float(row["data"]))
                break

        # The same CSV reader resumes at 15:05. Collect the remaining 287
        # five-minute readings through 14:55 the next day.
        for row in rows:
            values.append(float(row["data"]))
            if len(values) == SAMPLES_PER_DAY:
                break

    if len(values) != SAMPLES_PER_DAY:
        raise ValueError(f"Expected a full day of five-minute samples from {filename}")
    return np.array(values)


def main():
    model = read_named_csv("model_temperature.csv")
    model = model[model["model_day"] == 6]
    # Both traces use hours since 08:00 on model day 6, in five-minute steps.
    x = model["time_h_from_0800"]

    # These two fixed examples are independent of the group means in Figure 5.
    control = mouse_day("CTL_CIR12.csv", 2)
    pregnant = mouse_day("PRE_CIR15.csv", 14)

    ink, muted = "#152638", "#425669"
    title = {"loc": "left", "fontsize": 15, "weight": "bold", "pad": 39, "color": ink}
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(17, 5.4))
    fig.subplots_adjust(left=0.052, right=0.98, top=0.78, bottom=0.24, wspace=0.15)

    axes[2].set_title("Model comparison", **title)

    def plot_pair(ax, name, prediction, observed, color, label):
        """Show each model with its mouse trace and again in the overlay."""
        ax.set_title(name, **title)
        ax.plot(x, prediction, color=color, lw=2.1, zorder=3, label="Model")
        # Pair each mouse temperature with the model time at the same index.
        # This displays 15:00 at 08:00 and 15:05 at 08:05, shifting the trace
        # seven hours earlier without changing the original timestamps.
        ax.plot(x, observed, color=IVY_COLOR, lw=1.05, label=label)
        # Each call adds one model trace to the comparison panel.
        axes[2].plot(x, prediction, color=color, lw=2.1, label=name)

    plot_pair(
        axes[0],
        "Nonpregnant",
        model["nonpregnant_c"],
        control,
        NONPREGNANT_COLOR,
        "CIR12  ·  days 2–3",
    )
    plot_pair(
        axes[1],
        "Late pregnancy",
        model["pregnant_c"],
        pregnant,
        PREGNANT_COLOR,
        "CIR15  ·  days 14–15",
    )

    # All three panels share clock labels, activity shading and temperature limits.
    lower = min(35.55, min(control.min(), pregnant.min()) - 0.12)
    ticks = range(0, 25, 4)
    # Convert elapsed hours to clock labels. At 16 hours, 08:00 wraps to midnight.
    clock_labels = [f"{(START_CLOCK_H + h) % 24:02d}:00" for h in ticks]
    for ax in axes:
        for start, end, _ in thermal.ACTIVITY_BOUTS_ZT:
            ax.axvspan(start, end, color=ACTIVITY_SHADE, linewidth=0, zorder=-1)
        ax.set_xticks(ticks, clock_labels)
        ax.set(xlim=(0, 24), ylim=(lower, 39.85), yticks=range(int(np.ceil(lower)), 40))
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#d7e1e6", lw=0.8)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#9cabb5")
        ax.tick_params(colors=muted, length=0, pad=7, labelsize=10.5)
        ax.legend(
            loc="lower left",
            bbox_to_anchor=(0, 1.04),
            borderaxespad=0,
            frameon=False,
            ncol=2,
            fontsize=10.5,
            labelcolor=ink,
            columnspacing=1.25,
            handlelength=1.9,
            handletextpad=0.6,
        )
    axes[0].set_ylabel("Core temperature (°C)", color=muted, labelpad=10, fontsize=11)
    fig.supxlabel("Model clock time on day 6", x=0.518, y=0.112, color=muted, fontsize=12)
    fig.text(
        0.518,
        0.038,
        "Mouse recordings shifted 7 h earlier.  Shading marks model activity from 12:00 to 17:00.",
        ha="center",
        fontsize=10.5,
        color=muted,
    )
    fig.savefig(HERE / "figure6.pdf", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
