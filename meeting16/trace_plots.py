"""Shared one-day axes and three-day E2 power bars for Figures 1 and 3."""

import numpy as np

from MODEL import (
    SLEEP_END_CLOCK_H,
    SLEEP_START_CLOCK_H,
    START_CLOCK_H,
    STEP_H,
    WARMUP_H,
    simulate_endocrine,
)
from rhythm_fft import SAMPLE_MINUTES

E2_COLOR = "#2166a0"
FFT_DAYS = 3


def day_and_samples(added_e2=0.0):
    """Take the displayed day and the FFT samples from the same simulation."""
    model = simulate_endocrine(output_h=24 * FFT_DAYS, added_e2=added_e2)
    start = round(WARMUP_H / STEP_H)
    day = slice(start, start + round(24 / STEP_H) + 1)
    stride = round((SAMPLE_MINUTES / 60) / STEP_H)

    # Keep the closing 08:00 point on the line plot. Exclude the endpoint for the FFT.
    hours = model["time_h"][day] - WARMUP_H
    samples = model["E2"][..., start:-1:stride]
    return hours, model["E2"][..., day], model["LH"][..., day], samples


def clock_axis(ax):
    """Label a day starting at 08:00 and shade sleep from 23:00 to 07:00."""
    start = (SLEEP_START_CLOCK_H - START_CLOCK_H) % 24
    duration = (SLEEP_END_CLOCK_H - SLEEP_START_CLOCK_H) % 24
    ax.axvspan(start, start + duration, color="0.92", zorder=0)
    ticks = range(0, 25, 4)
    ax.set_xticks(ticks, [f"{(START_CLOCK_H + h) % 24:02d}:00" for h in ticks])
    ax.set_xlim(0, 24)


def power_bars(ax, periods, left, right, left_label, right_label, right_color):
    """Pair each blue reference bar with its comparison on a common log scale."""
    positions = np.arange(len(periods))
    ax.set_xticks(positions, periods)
    ax.set(ylabel="Power", yscale="log")
    for offset, values, label, color in [
        (-0.22, left, left_label, E2_COLOR),
        (0.22, right, right_label, right_color),
    ]:
        bars = ax.bar(positions + offset, values, width=0.36, color=color, label=label)
        # Display the exponent, keeping full precision for each bar height.
        labels = [rf"$10^{{{np.log10(value):.2f}}}$" for value in values]
        ax.bar_label(bars, labels=labels, padding=3, fontsize=8)
    ax.legend(frameon=False, loc="upper left", ncol=2)
