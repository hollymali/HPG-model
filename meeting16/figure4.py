"""Plot nighttime E2 pulse amplitude over the Figure 2 steepness grid."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

from steepness_2d_heatmaps import AMPLITUDE_DEFAULT, LH_DEFAULT, LH_STEEPNESS as STEEPNESS
from MODEL import (
    SLEEP_END_CLOCK_H, SLEEP_START_CLOCK_H, START_CLOCK_H, STEP_H, WARMUP_H,
    simulate_endocrine,
)


HERE = Path(__file__).resolve().parent
PDF = HERE / "figure4.pdf"
COMPARISON_LH = 2.0
COMPARISON_AMPLITUDE = 4.5
FFT_DAYS = 42
START_42_DAY_H = WARMUP_H
STOP_H = START_42_DAY_H + FFT_DAYS * 24


def nighttime_excursions(e2, start_h):
    """Measure peaks at 23:00–07:00 using the smaller of the two trough drops."""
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


def simulate_grid(pairs):
    """Keep the full 1.5 s trace in small batches to resolve peaks and troughs."""
    medians = np.empty(len(pairs))
    first = round(WARMUP_H / STEP_H)
    # Normal mode retains all variables, so use smaller batches to bound memory.
    for start in range(0, len(pairs), 4):
        stop = min(start + 4, len(pairs))
        lh, amplitude = pairs[start:stop].T
        model = simulate_endocrine(
            output_h=STOP_H + 24 - WARMUP_H,
            inhibition_exponent=lh, n_amplitude_exponent=amplitude,
        )
        traces = model["E2"][..., first:]
        del model
        for row, trace in enumerate(traces, start=start):
            excursions = nighttime_excursions(trace, WARMUP_H)
            medians[row] = np.median(excursions)
        print(f"Completed {stop}/{len(pairs)} parameter combinations", flush=True)
    return medians


def fold_change(pairs, medians):
    baseline = simulate_grid(np.array([[LH_DEFAULT, AMPLITUDE_DEFAULT]]))[0]
    if not np.isfinite(medians).all() or (medians <= 0).any():
        raise ValueError("Expected finite, positive median amplitudes")
    return (medians / baseline).reshape(len(STEEPNESS), len(STEEPNESS)), baseline


def save_figure(fold):
    # Plot the first day from 08:00 after the same warmup for both runs.
    days = 1
    output_hours = days * 24
    model = simulate_endocrine(
        output_h=output_hours, inhibition_exponent=np.array([LH_DEFAULT, COMPARISON_LH]),
        n_amplitude_exponent=np.array([AMPLITUDE_DEFAULT, COMPARISON_AMPLITUDE]),
    )
    start = round(WARMUP_H / STEP_H)
    hours = model["time_h"][start:] - WARMUP_H
    estradiol = model["E2"][:, start:]
    sensitivity = model["R"][:, start:]

    fig = plt.figure(figsize=(13, 10), layout="constrained")
    panels = fig.add_gridspec(2, 2, height_ratios=(5, 4.25))
    heatmap = panels[0, :].subgridspec(1, 3, width_ratios=(1, 3.2, 1))
    ax = fig.add_subplot(heatmap[0, 1])
    ax.set_box_aspect(0.95)
    mesh = ax.pcolormesh(STEEPNESS, STEEPNESS, fold, shading="nearest",
                         cmap="RdBu_r", norm=LogNorm(vmin=0.25, vmax=4), rasterized=True)
    ax.plot(LH_DEFAULT, AMPLITUDE_DEFAULT, "o", color="white", markeredgecolor="black",
            clip_on=False, label="Baseline")
    ax.plot(COMPARISON_LH, COMPARISON_AMPLITUDE, "s", color="white", markeredgecolor="black",
            clip_on=False, label="Comparison")
    ax.set(xlim=(0.975, 5.025), ylim=(0.975, 5.025),
           xlabel="Steepness (Ovarian Sensitivity to LH)",
           ylabel="Steepness (GnRH pulse amplitude\nto KNDy neuropeptides)")
    ax.spines[["top", "right"]].set_visible(False)
    ticks = 2.0**np.arange(-2, 3)
    bar = fig.colorbar(mesh, ax=ax, extend="both", ticks=ticks)
    bar.ax.set_yticklabels([f"{tick:g}\u00d7" for tick in ticks])
    bar.minorticks_off()
    bar.set_label("Median nighttime E2 amplitude / baseline")
    ax.set_title("A) Nighttime E2", loc="left", fontweight="bold")
    ax.legend(frameon=False, loc="lower right", bbox_to_anchor=(1, 1), ncol=2,
              borderaxespad=0, fontsize=9)

    titles = (
        "B) Baseline",
        f"C) Menopause (ovarian sensitivity steepness = {COMPARISON_LH:g})",
    )
    ticks = np.arange(0, output_hours + 1, 4)
    clock_labels = [f"{(START_CLOCK_H + hour) % 24:02d}:00" for hour in ticks]
    sleep_start = (SLEEP_START_CLOCK_H - START_CLOCK_H) % 24
    sleep_duration = (SLEEP_END_CLOCK_H - SLEEP_START_CLOCK_H) % 24
    for run, title in enumerate(titles):
        rows = panels[1, run].subgridspec(2, 1)
        e2_ax = fig.add_subplot(rows[0])
        r_ax = fig.add_subplot(rows[1], sharex=e2_ax)
        e2_ax.set_title(title, loc="left", fontweight="bold")
        e2_ax.plot(hours, estradiol[run], color="#2166a0", lw=1.2)
        r_ax.plot(hours, sensitivity[run], color="#71468c", lw=1.2)
        e2_ax.set(ylabel="Ovarian E2 (pg/mL)", ylim=(0, 1.05 * estradiol.max()))
        r_ax.set(ylabel="Ovarian sensitivity (R)", ylim=(0, 1.05), xlabel="Clock time")
        r_ax.set_yticks([0, 0.5, 1])
        e2_ax.tick_params(labelbottom=False)
        r_ax.set_xticks(ticks, clock_labels)
        for trace_ax in (e2_ax, r_ax):
            for day in range(days):
                start_of_sleep = day * 24 + sleep_start
                trace_ax.axvspan(start_of_sleep, start_of_sleep + sleep_duration, color="0.92", zorder=0)
            trace_ax.set_xlim(0, output_hours)
            trace_ax.spines[["top", "right"]].set_visible(False)

    fig.savefig(PDF, dpi=300)
    fig.savefig(Path(__file__).with_name("figure4.png"), dpi=300)
    plt.close(fig)


def main():
    lh, amplitude = np.meshgrid(STEEPNESS, STEEPNESS)
    pairs = np.column_stack((lh.ravel(), amplitude.ravel()))
    medians = simulate_grid(pairs)
    fold, baseline = fold_change(pairs, medians)
    save_figure(fold)
    print(f"Baseline median E2 pulse amplitude: {baseline:.3f} pg/mL")


if __name__ == "__main__":
    main()
