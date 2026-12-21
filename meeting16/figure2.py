"""Figure 2. E2 rhythm power across steepness, SCN and sleep sweeps."""

from io import BytesIO

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patheffects import withStroke
from pypdf import PdfReader, PdfWriter, Transformation

from MODEL import REFERENCE
from plotting import (
    AMPLITUDE_DEFAULT,
    HERE,
    LH_DEFAULT,
    add_colorbar,
    heatmap,
    read_csv,
    steepness_grid,
)
from rhythm_fft import PERIODS

SCN_DEFAULT = REFERENCE["scn_min"]
SCN_MAX = REFERENCE["scn_max"]
SLEEP_DEFAULT = REFERENCE["sleep_multiplier"]


def sweep(name, baseline):
    """Divide each period's power by its value at the baseline setting."""
    table = read_csv(name)
    axis, power = table[0], table[1:]
    index = np.flatnonzero(axis == baseline).item()
    return axis, power / power[:, [index]]


def plot_sweep(x, fold, *, ticks, labels, baseline, note, title, pad, xlabel):
    """Draw one row per period and one column per parameter value."""
    fig, ax = plt.subplots(figsize=(10, 4.5), layout="constrained")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(title, loc="left", fontsize=18, fontweight="bold", pad=pad)

    # Each row represents one period, with the one-hour rhythm at the top.
    rows = np.arange(len(PERIODS))
    mesh = heatmap(ax, x, rows, fold)
    ax.set_yticks(rows, [f"{period:g}" for period in PERIODS])
    ax.set_xticks(ticks, labels)
    ax.set(ylim=(len(PERIODS) - 0.5, -0.5), xlabel=xlabel, ylabel="E2 rhythm period (h)")

    # A white outline keeps the baseline visible on dark cells.
    ax.axvline(
        baseline,
        color="#333333",
        linestyle="--",
        linewidth=1,
        path_effects=[withStroke(linewidth=2, foreground="white")],
    )
    ax.text(baseline, 1.02, note, transform=ax.get_xaxis_transform(), ha="center", va="bottom")
    add_colorbar(fig, ax, mesh, pad=0.025, aspect=19)
    return fig


def steepness_panel():
    """Show one map per period on a shared fold-change scale."""
    lh, amplitude, fold, _ = steepness_grid()
    fig, axes = plt.subplots(2, 3, figsize=(12, 7), sharex=True, sharey=True, layout="constrained")
    for band, (ax, period) in enumerate(zip(axes.flat, PERIODS)):
        mesh = heatmap(ax, lh, amplitude, fold[:, :, band])
        ax.plot(
            LH_DEFAULT,
            AMPLITUDE_DEFAULT,
            "o",
            color="white",
            markeredgecolor="black",
            clip_on=False,
            label=f"Baseline: LH {LH_DEFAULT:g}, amplitude {AMPLITUDE_DEFAULT:g}",
        )
        ax.set(xlim=(0.975, 5.025), ylim=(0.975, 5.025))
        ax.set_title(f"{period:g} h", loc="left", fontweight="bold")
        ax.spines[["top", "right"]].set_visible(False)
    add_colorbar(fig, axes, mesh)
    fig.supxlabel("Steepness (Ovarian Sensitivity to LH)")
    fig.supylabel("Steepness (GnRH pulse amplitude\nto KNDy neuropeptides)")
    fig.suptitle("A. Steepness of Pulse Amplitude and Ovarian Sensitivity", fontweight="bold")
    axes[0, 1].legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.08))
    return fig


def scn_panel():
    """Convert SCN minima to multiples of the baseline cosine amplitude."""
    minima, fold = sweep("scn_sweep.csv", SCN_DEFAULT)
    # Amplitude is half the range. The factor of two cancels in the ratio.
    amplitude = (SCN_MAX - minima) / (SCN_MAX - SCN_DEFAULT)
    ticks = np.arange(0.9, 1.09, 0.02)

    # Increasing the minimum reduces amplitude, so reverse both the axis and the data.
    return plot_sweep(
        amplitude[::-1],
        fold[:, ::-1],
        ticks=ticks,
        labels=[f"{t:g}×" for t in ticks],
        baseline=1,
        note="Baseline amplitude = 1×",
        title="B. SCN Effect",
        pad=23,
        xlabel="SCN amplitude",
    )


def sleep_panel():
    """A multiplier of 2 doubles the interval between pulses during sleep."""
    multipliers, fold = sweep("sleep_sweep.csv", SLEEP_DEFAULT)
    ticks = np.linspace(1, 2, 11)
    return plot_sweep(
        multipliers,
        fold,
        ticks=ticks,
        labels=[f"{t:.1f}×" for t in ticks],
        baseline=SLEEP_DEFAULT,
        note=f"Baseline value = {SLEEP_DEFAULT:.2f}×",
        title="C. Sleep Effect",
        pad=10,
        xlabel="Sleep multiplier of GnRH inter-pulse interval",
    )


def panel_page(fig):
    """Keep the vector labels and original panel dimensions without writing a file."""
    buffer = BytesIO()
    fig.savefig(buffer, format="pdf", dpi=300)
    plt.close(fig)
    return PdfReader(buffer).pages[0]


def main():
    """Stack panels A, B and C at equal width on a single page."""
    pages = [
        panel_page(steepness_panel()),
        panel_page(scn_panel()),
        panel_page(sleep_panel()),
    ]
    width = float(pages[0].mediabox.width)
    scales = [width / float(page.mediabox.width) for page in pages]
    heights = [scale * float(page.mediabox.height) for page, scale in zip(pages, scales)]

    # PDF coordinates start at the bottom left. Work downward from the top edge.
    writer = PdfWriter()
    top = sum(heights)
    sheet = writer.add_blank_page(width=width, height=top)
    for page, scale, height in zip(pages, scales, heights):
        top -= height
        placement = Transformation().scale(scale).translate(ty=top)
        sheet.merge_transformed_page(page, placement)

    writer.write(HERE / "figure2.pdf")


if __name__ == "__main__":
    main()
