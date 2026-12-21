"""Figure 2. Compare fixed mouse recordings with the two model day 6 traces."""

import csv
from itertools import islice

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
    read_csv,
)


def mouse_day(filename, start_day):
    """Read one 24-hour recording from 15:00, aligned to 08:00 on the model clock."""
    with (HERE / "data" / filename).open(encoding="utf-8-sig", newline="") as file:
        rows = csv.DictReader(file)
        first = next(
            row
            for row in rows
            if int(row["days"]) == start_day and row["Timestamp"].endswith("15:00:00")
        )
        values = [float(first["data"])] + [float(row["data"]) for row in islice(rows, 287)]
    if len(values) != 288:
        raise ValueError(f"Expected 288 five-minute samples from {filename}")
    return np.array(values)


def main():
    model = read_csv("model_temperature.csv")
    control = mouse_day("CTL_CIR12.csv", 2)
    pregnant = mouse_day("PRE_CIR15.csv", 14)
    model = model[model["model_day"] == 6]
    x = model["time_h_from_0800"]
    ink, muted = "#152638", "#425669"
    title = {"loc": "left", "fontsize": 15, "weight": "bold", "pad": 39, "color": ink}
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(17, 5.4))
    fig.subplots_adjust(left=0.052, right=0.98, top=0.78, bottom=0.24, wspace=0.15)
    axes[2].set_title("Model comparison", **title)
    for ax, name, color, column, observed, label in [
        (
            axes[0],
            "Nonpregnant",
            NONPREGNANT_COLOR,
            "nonpregnant_c",
            control,
            "CIR12  ·  days 2–3",
        ),
        (
            axes[1],
            "Late pregnancy",
            PREGNANT_COLOR,
            "pregnant_c",
            pregnant,
            "CIR15  ·  days 14–15",
        ),
    ]:
        ax.set_title(name, **title)
        ax.plot(x, model[column], color=color, lw=2.1, zorder=3, label="Model")
        ax.plot(x, observed, color=IVY_COLOR, lw=1.05, label=label)
        axes[2].plot(x, model[column], color=color, lw=2.1, label=name)

    # All three panels share clock labels, activity shading and temperature limits.
    lower = min(35.55, min(control.min(), pregnant.min()) - 0.12)
    for ax in axes:
        for start, end, _ in thermal.ACTIVITY_BOUTS_ZT:
            ax.axvspan(start, end, color=ACTIVITY_SHADE, linewidth=0, zorder=-1)
        ticks = range(0, 25, 4)
        ax.set_xticks(ticks, [f"{(START_CLOCK_H + h) % 24:02d}:00" for h in ticks])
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
    fig.savefig(HERE / "temperature_trace.pdf", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
