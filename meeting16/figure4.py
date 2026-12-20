"""Plot nighttime E2 pulse amplitude over the Figure 2 steepness grid."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

from plot_utils import (
    AMPLITUDE_DEFAULT,
    HERE,
    LH_DEFAULT,
    SETTINGS,
    add_colorbar,
    clock_axis,
    read_csv,
    steepness_grid,
)

COMPARISON_LH = SETTINGS["menopause"]["inhibition_exponent"]
COMPARISON_AMPLITUDE = SETTINGS["menopause"]["n_amplitude_exponent"]


def main():
    lh, amplitude, _, fold = steepness_grid()
    hours, e2, *_, r = read_csv("baseline.csv")
    comparison_hours, comparison_e2, comparison_r = read_csv("menopause.csv")
    np.testing.assert_array_equal(hours, comparison_hours)
    estradiol = np.array([e2, comparison_e2])
    sensitivity = np.array([r, comparison_r])

    # The two markers identify the parameter pairs used for the traces below.
    fig = plt.figure(figsize=(13, 10), layout="constrained")
    panels = fig.add_gridspec(2, 2, height_ratios=(5, 4.25))
    heatmap = panels[0, :].subgridspec(1, 3, width_ratios=(1, 3.2, 1))
    ax = fig.add_subplot(heatmap[0, 1])
    ax.set_box_aspect(0.95)
    mesh = ax.pcolormesh(
        lh,
        amplitude,
        fold,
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
        label="Baseline",
    )
    ax.plot(
        COMPARISON_LH,
        COMPARISON_AMPLITUDE,
        "s",
        color="white",
        markeredgecolor="black",
        clip_on=False,
        label="Comparison",
    )
    ax.set(
        xlim=(0.975, 5.025),
        ylim=(0.975, 5.025),
        xlabel="Steepness (Ovarian Sensitivity to LH)",
        ylabel="Steepness (GnRH pulse amplitude\nto KNDy neuropeptides)",
    )
    ax.spines[["top", "right"]].set_visible(False)
    add_colorbar(fig, ax, mesh, "Median nighttime E2 amplitude / baseline")
    ax.set_title("A) Nighttime E2", loc="left", fontweight="bold")
    ax.legend(
        frameon=False, loc="lower right", bbox_to_anchor=(1, 1), ncol=2, borderaxespad=0, fontsize=9
    )

    titles = (
        "B) Baseline",
        f"C) Menopause (ovarian sensitivity steepness = {COMPARISON_LH:g})",
    )
    # Keep the scales identical so differences in E2 and R are directly comparable.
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
        for trace_ax in (e2_ax, r_ax):
            clock_axis(trace_ax)
            trace_ax.spines[["top", "right"]].set_visible(False)

    fig.savefig(HERE / "figure4.pdf", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
