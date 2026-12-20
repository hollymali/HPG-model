"""Figure 2. E2 rhythm power across steepness, SCN and sleep sweeps."""

from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from itertools import product
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.patheffects import withStroke
from pypdf import PdfReader, PdfWriter, Transformation

from MODEL import (
    REFERENCE,
    SLEEP_END_CLOCK_H,
    SLEEP_START_CLOCK_H,
    START_CLOCK_H,
    STEP_H,
    WARMUP_H,
    simulate_endocrine,
)
from rhythm_fft import PERIODS, SAMPLE_MINUTES, band_power, fft_power

FFT_DAYS = 42
START_42_DAY_H = WARMUP_H
STOP_H = WARMUP_H + FFT_DAYS * 24
LH_DEFAULT = REFERENCE["inhibition_exponent"]
AMPLITUDE_DEFAULT = REFERENCE["n_amplitude_exponent"]
STEEPNESS = np.linspace(1, 5, 81).round(2)  # Both axes run from 1 to 5 in steps of 0.05.
SCN_DEFAULT = REFERENCE["scn_min"]
SCN_MAX = REFERENCE["scn_max"]
MINIMA = np.linspace(0, 50, 501)  # Step of 0.1.
SLEEP_DEFAULT = REFERENCE["sleep_multiplier"]
MULTIPLIERS = np.linspace(1, 2, 101)  # Step of 0.01.
HERE = Path(__file__).resolve().parent
COLOR_TICKS = (0.25, 0.5, 1, 2, 4)


def nighttime_excursions(e2, start_h):
    """Measure peaks at 23:00–07:00 using the smaller of the two trough drops."""
    # On a plateau the first point is the extremum. Endpoints have only one neighbor.
    middle = e2[1:-1]
    peaks = np.flatnonzero((middle > e2[:-2]) & (middle >= e2[2:])) + 1
    troughs = np.flatnonzero((middle < e2[:-2]) & (middle <= e2[2:])) + 1

    # Use integer steps so 23:00 is included and 07:00 is excluded exactly.
    peak_steps = peaks + round(start_h / STEP_H)
    steps_per_day = round(24 / STEP_H)
    clock_steps = (peak_steps + round(START_CLOCK_H / STEP_H)) % steps_per_day
    asleep = (clock_steps >= round(SLEEP_START_CLOCK_H / STEP_H)) | (
        clock_steps < round(SLEEP_END_CLOCK_H / STEP_H)
    )
    in_window = (round(START_42_DAY_H / STEP_H) <= peak_steps) & (
        peak_steps < round(STOP_H / STEP_H)
    )
    peaks = peaks[asleep & in_window]

    # A neighboring trough can fall outside the sleep window.
    right = np.searchsorted(troughs, peaks)
    paired = (right > 0) & (right < len(troughs))
    peaks, right = peaks[paired], right[paired]
    return e2[peaks] - np.maximum(e2[troughs[right - 1]], e2[troughs[right]])


def cell_statistics(pair):
    """Calculate six FFT bands and one median from a single full-resolution E2 trace."""
    amplitude, lh = pair
    # Keep a 43rd day to locate the trough after the final eligible peak.
    e2 = simulate_endocrine(
        output_h=(FFT_DAYS + 1) * 24,
        e2_only=True,
        inhibition_exponent=lh,
        n_amplitude_exponent=amplitude,
    )
    e2 = e2[round(WARMUP_H / STEP_H) :]

    # Only Figure 2A is downsampled. Both statistics use the same 42-day window.
    stride = round(SAMPLE_MINUTES / 60 / STEP_H)
    samples = e2[: round(FFT_DAYS * 24 / STEP_H) : stride]
    powers = band_power(*fft_power(samples))
    median = np.median(nighttime_excursions(e2, WARMUP_H))
    return powers, median


def steepness_grid():
    """Sweep independent settings in parallel, returning two arrays of fold changes."""
    size = len(STEEPNESS)
    powers = []
    medians = []
    # Rows vary GnRH amplitude steepness. Within each row, LH steepness changes fastest.
    pairs = product(STEEPNESS, STEEPNESS)
    with ThreadPoolExecutor(max_workers=10) as pool:
        for power, median in pool.map(cell_statistics, pairs):
            powers.append(power)
            medians.append(median)
            if len(medians) % size == 0:
                print(f"Completed {len(medians) // size}/{size} steepness rows", flush=True)

    power = np.array(powers).reshape(size, size, -1)
    median = np.array(medians).reshape(size, size)
    if not np.isfinite(median).all() or (median <= 0).any():
        raise ValueError("Expected finite positive nighttime amplitudes")

    # Normalize to the baseline already computed within this same grid.
    row = np.flatnonzero(STEEPNESS == AMPLITUDE_DEFAULT).item()
    col = np.flatnonzero(STEEPNESS == LH_DEFAULT).item()
    return power / power[row, col], median / median[row, col]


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


def plot_sweep(x, fold, *, ticks, labels, baseline, note, title, pad, xlabel):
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
    return fig


def steepness_panel(fold):
    """Show one map per period on a shared fold-change scale."""
    fig, axes = plt.subplots(2, 3, figsize=(12, 7), sharex=True, sharey=True, layout="constrained")
    for band, (ax, period) in enumerate(zip(axes.flat, PERIODS)):
        mesh = ax.pcolormesh(
            STEEPNESS,
            STEEPNESS,
            fold[:, :, band],
            shading="nearest",
            cmap="RdBu_r",
            norm=LogNorm(vmin=0.25, vmax=4),
            rasterized=True,
        )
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


def scn_panel(fold):
    """Convert SCN minima to multiples of the baseline cosine amplitude."""
    # Amplitude is half the range. The factor of two cancels in the ratio.
    amplitude = (SCN_MAX - MINIMA) / (SCN_MAX - SCN_DEFAULT)
    ticks = np.arange(0.9, 1.09, 0.02)

    # Increasing the minimum reduces amplitude, so reverse both the axis and the data.
    return plot_sweep(
        amplitude[::-1],
        fold[::-1],
        ticks=ticks,
        labels=[f"{t:g}×" for t in ticks],
        baseline=1,
        note="Baseline amplitude = 1×",
        title="B. SCN Effect",
        pad=23,
        xlabel="SCN amplitude",
    )


def sleep_panel(fold):
    """Plot the actual sleep multiplier on the horizontal axis."""
    # A multiplier of 1 leaves the waking interval unchanged. A value of 2 doubles it.
    ticks = np.linspace(1, 2, 11)
    return plot_sweep(
        MULTIPLIERS,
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


def save_figure(power, scn, sleep):
    """Stack panels A, B and C at equal width on a single page."""
    pages = [
        panel_page(steepness_panel(power)),
        panel_page(scn_panel(scn)),
        panel_page(sleep_panel(sleep)),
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


def main():
    """Build Figure 2 and return the shared nighttime amplitudes for Figure 4."""
    scn = relative_power("scn_min", MINIMA)
    sleep = relative_power("sleep_multiplier", MULTIPLIERS)
    power, amplitudes = steepness_grid()
    save_figure(power, scn, sleep)
    return amplitudes


if __name__ == "__main__":
    main()
