"""Read saved figure data and share plot styling across Figures 1–6."""

from pathlib import Path

import numpy as np
from matplotlib.colors import LogNorm

from MODEL import REFERENCE, SLEEP_END_CLOCK_H, SLEEP_START_CLOCK_H, START_CLOCK_H

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
LH_DEFAULT = REFERENCE["inhibition_exponent"]
AMPLITUDE_DEFAULT = REFERENCE["n_amplitude_exponent"]
E2_COLOR = "#2166a0"
COLOR_TICKS = (0.25, 0.5, 1, 2, 4)

IVY_COLOR = "#828282"
MODEL_BAR_COLOR = "#2775ce"
NONPREGNANT_COLOR = "#118943"
PREGNANT_COLOR = "#e23c88"
ACTIVITY_SHADE = "#fff4bf"


def read_csv(name):
    """Return numeric columns in header order."""
    return np.loadtxt(DATA / name, delimiter=",", skiprows=1, unpack=True)


def read_named_csv(name):
    """Load a generated CSV so the figures can refer to columns by name."""
    return np.genfromtxt(DATA / name, delimiter=",", names=True, dtype=None, encoding="utf-8")


def steepness_grid():
    """Return the two axes, six power maps and nighttime amplitude relative to baseline."""
    lh, amplitude, *values = read_csv("steepness_grid.csv")
    x, y = np.unique(lh), np.unique(amplitude)
    if len(lh) != len(x) * len(y) or len(set(zip(lh, amplitude))) != len(lh):
        raise ValueError("Expected one row per steepness pair")
    baseline = np.flatnonzero((lh == LH_DEFAULT) & (amplitude == AMPLITUDE_DEFAULT)).item()
    raw = np.array(values).T
    # Each row holds one amplitude exponent, with LH increasing across columns.
    order = np.lexsort((lh, amplitude))
    relative = (raw[order] / raw[baseline]).reshape(len(y), len(x), -1)
    return x, y, relative[:, :, :-1], relative[:, :, -1]


def heatmap(ax, x, y, values):
    """Use the same log scale for all fold changes in Figures 2 and 4."""
    return ax.pcolormesh(
        x,
        y,
        values,
        shading="nearest",
        cmap="RdBu_r",
        norm=LogNorm(vmin=COLOR_TICKS[0], vmax=COLOR_TICKS[-1]),
        rasterized=True,
    )


def add_colorbar(fig, axes, mesh, label="Band power / baseline (±10%)", **options):
    """Use the same powers of two on every fold-change color scale."""
    bar = fig.colorbar(mesh, ax=axes, extend="both", ticks=COLOR_TICKS, **options)
    bar.ax.set_yticklabels([f"{tick:g}×" for tick in COLOR_TICKS])
    bar.minorticks_off()
    bar.set_label(label)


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
