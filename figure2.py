"""Figure 2. E2 rhythm power across three parameter sweeps."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patheffects import withStroke
import numpy as np

from MODEL import REFERENCE, simulate_endocrine
from rhythm_fft import PERIODS, band_power, fft_power

FIGURES = Path(__file__).resolve().parent / "results" / "figures"
FFT_DAYS = 42
LH_DEFAULT = REFERENCE["inhibition_exponent"]
AMPLITUDE_DEFAULT = REFERENCE["n_amplitude_exponent"]
LH_STEEPNESS = np.round(np.arange(1, 5.01, .05), 2)
AMPLITUDE = LH_STEEPNESS.copy()
MINIMA = np.linspace(0, 50, 501)
MULTIPLIERS = np.linspace(1, 2, 101)
COLOR_TICKS = (0.25, 0.5, 1, 2, 4)


def rhythm_power(**parameters):
    samples = simulate_endocrine(for_fft=True, output_h=FFT_DAYS * 24, **parameters)
    return band_power(*fft_power(samples))


def simulate_grid():
    """Sweep in batches of amplitude rows to keep memory use bounded."""
    power = np.empty((len(AMPLITUDE), len(LH_STEEPNESS), len(PERIODS)))
    for start in range(0, len(AMPLITUDE), 8):
        stop = min(start + 8, len(AMPLITUDE))
        power[start:stop] = rhythm_power(
            inhibition_exponent=LH_STEEPNESS,
            n_amplitude_exponent=AMPLITUDE[start:stop, None],
        )
        print(f"Completed {stop}/{len(AMPLITUDE)} amplitude rows", flush=True)
    return power


def colorbar(panel, mesh, axes):
    bar = panel.colorbar(mesh, ax=axes, extend="both", ticks=COLOR_TICKS)
    bar.ax.set_yticklabels([f"{tick:g}×" for tick in COLOR_TICKS])
    bar.minorticks_off()
    bar.set_label("Band power / baseline (±10%)")


def plot_joint(panel, fold):
    axes = panel.subplots(2, 3, sharex=True, sharey=True)
    for band, (ax, period) in enumerate(zip(axes.flat, PERIODS)):
        mesh = ax.pcolormesh(LH_STEEPNESS, AMPLITUDE, fold[:, :, band], shading="nearest",
                             cmap="RdBu_r", norm=LogNorm(vmin=0.25, vmax=4), rasterized=True)
        ax.plot(LH_DEFAULT, AMPLITUDE_DEFAULT, "o", color="white", markeredgecolor="black",
                clip_on=False, label=f"Baseline: LH {LH_DEFAULT:g}, amplitude {AMPLITUDE_DEFAULT:g}")
        ax.set(xlim=(0.975, 5.025), ylim=(0.975, 5.025))
        ax.set_title(f"{period:g} h", loc="left", fontweight="bold")
        ax.spines[["top", "right"]].set_visible(False)
    colorbar(panel, mesh, axes)
    panel.supxlabel("Steepness (Ovarian Sensitivity to LH)")
    panel.supylabel("Steepness (GnRH pulse amplitude\nto KNDy neuropeptides)")
    panel.suptitle("A. Steepness of Pulse Amplitude and Ovarian Sensitivity", fontweight="bold")
    axes[0, 1].legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.08))


def plot_sweep(panel, x, fold, ticks, labels, title, xlabel, baseline):
    ax = panel.subplots()
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(title, loc="left", fontsize=18, fontweight="bold", pad=23)
    rows = np.arange(len(PERIODS))
    mesh = ax.pcolormesh(x, rows, fold.T, shading="nearest", cmap="RdBu_r",
                         norm=LogNorm(vmin=0.25, vmax=4), rasterized=True)
    ax.set_yticks(rows, [f"{period:g}" for period in PERIODS])
    ax.set_xticks(ticks, labels)
    ax.set(ylim=(len(PERIODS) - 0.5, -0.5), xlabel=xlabel, ylabel="E2 rhythm period (h)")
    ax.axvline(baseline, color="#333333", linestyle="--", linewidth=1,
               path_effects=[withStroke(linewidth=2, foreground="white")])
    ax.text(baseline, 1.02, f"Baseline = {baseline:g}×",
            transform=ax.get_xaxis_transform(), ha="center", va="bottom")
    colorbar(panel, mesh, ax)


def save_figure(joint, scn, sleep):
    fig = plt.figure(figsize=(12, 17.8), layout="constrained")
    a, b, c = fig.subfigures(3, 1, height_ratios=(7, 5.4, 5.4))
    plot_joint(a, joint)
    # With the peak fixed, amplitude decreases as the minimum increases.
    peak = REFERENCE["scn_max"]
    amplitude = (peak - MINIMA) / (peak - REFERENCE["scn_min"])
    ticks = np.arange(0.9, 1.09, 0.02)
    plot_sweep(b, amplitude[::-1], scn[::-1], ticks, [f"{v:g}×" for v in ticks],
               "B. SCN Effect", "SCN amplitude", 1)
    ticks = np.linspace(1, 2, 11)
    plot_sweep(c, MULTIPLIERS, sleep, ticks, [f"{v:.1f}×" for v in ticks],
               "C. Sleep Effect", "Sleep multiplier of GnRH inter-pulse interval",
               REFERENCE["sleep_multiplier"])
    for extension in ("pdf", "png"):
        fig.savefig(FIGURES / f"figure2.{extension}", dpi=300)
    plt.close(fig)


def main():
    baseline = rhythm_power()
    joint = simulate_grid() / baseline
    scn = rhythm_power(scn_min=MINIMA) / baseline
    sleep = rhythm_power(sleep_multiplier=MULTIPLIERS) / baseline
    save_figure(joint, scn, sleep)


if __name__ == "__main__":
    main()
