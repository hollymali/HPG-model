"""Figure 2A. Vary LH inhibition and GnRH pulse amplitude steepness together."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from heatmaps import add_colorbar
from rhythm_fft import PERIODS
from steepness_grid import AMPLITUDE_DEFAULT, LH_DEFAULT, STEEPNESS, steepness_grid

HERE = Path(__file__).resolve().parent


def save_figure(fold):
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
    fig.savefig(HERE / "lh_amplitude_joint_heatmaps_relative.pdf", dpi=300)
    plt.close(fig)


def main():
    power, _ = steepness_grid()
    save_figure(power)


if __name__ == "__main__":
    main()
