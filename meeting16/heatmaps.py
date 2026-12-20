"""Shared computation and drawing routines for the three panels of Figure 2."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.patheffects import withStroke

from MODEL import REFERENCE, simulate_endocrine
from rhythm_fft import PERIODS, band_power, fft_power
from steepness_grid import FFT_DAYS

HERE = Path(__file__).resolve().parent
COLOR_TICKS = (0.25, 0.5, 1, 2, 4)


def relative_power(parameter, values):
    """Collect six band powers per setting and normalize to the baseline column."""

    def one_setting(value):
        # Keep only the seven-minute samples from the 42 days after warmup.
        samples = simulate_endocrine(
            for_fft=True, output_h=FFT_DAYS * 24, **{parameter: float(value)}
        )
        periods, power = fft_power(samples)
        return band_power(periods, power)

    # map preserves the order of the horizontal axis, even when simulations finish out of order.
    with ThreadPoolExecutor(max_workers=4) as pool:
        powers = np.array(list(pool.map(one_setting, values)))

    # The grid includes the baseline, so its fold change is exactly one in every band.
    baseline = np.flatnonzero(values == REFERENCE[parameter]).item()
    return powers / powers[baseline]


def add_colorbar(fig, axes, mesh, label="Band power / baseline (±10%)", **options):
    """Use the same powers of two on every fold-change color scale."""
    bar = fig.colorbar(mesh, ax=axes, extend="both", ticks=COLOR_TICKS, **options)
    bar.ax.set_yticklabels([f"{tick:g}×" for tick in COLOR_TICKS])
    bar.minorticks_off()
    bar.set_label(label)


def plot_sweep(x, fold, *, ticks, labels, baseline, note, title, pad, xlabel, filename):
    """Draw one row per period and one column per parameter value."""
    fig, ax = plt.subplots(figsize=(10, 4.5), layout="constrained")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(title, loc="left", fontsize=18, fontweight="bold", pad=pad)

    # The input has one row per simulation. Transpose so the 1 h band is on top.
    rows = np.arange(len(PERIODS))
    mesh = ax.pcolormesh(
        x,
        rows,
        fold.T,
        shading="nearest",
        cmap="RdBu_r",
        norm=LogNorm(vmin=0.25, vmax=4),
        rasterized=True,
    )
    ax.set_yticks(rows, [f"{period:g}" for period in PERIODS])
    ax.set_xticks(ticks, labels)
    ax.set(ylim=(len(PERIODS) - 0.5, -0.5), xlabel=xlabel, ylabel="E2 rhythm period (h)")

    # A dashed line locates the baseline parameter even in dark regions of the map.
    ax.axvline(
        baseline,
        color="#333333",
        linestyle="--",
        linewidth=1,
        path_effects=[withStroke(linewidth=2, foreground="white")],
    )
    ax.text(baseline, 1.02, note, transform=ax.get_xaxis_transform(), ha="center", va="bottom")
    add_colorbar(fig, ax, mesh, pad=0.025, aspect=19)
    fig.savefig(HERE / filename, dpi=300)
    plt.close(fig)
