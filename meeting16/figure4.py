"""Figure 4. Compare nighttime E2 amplitude and daily traces at two grid settings."""

import matplotlib.pyplot as plt
import numpy as np

from MODEL import MENOPAUSE_LH_EXPONENT
from plotting import (
    AMPLITUDE_DEFAULT,
    E2_COLOR,
    HERE,
    LH_DEFAULT,
    add_colorbar,
    clock_axis,
    heatmap,
    read_csv,
    steepness_grid,
)


def main():
    lh, amplitude, _, fold = steepness_grid()
    hours, e2, *_, r = read_csv("baseline.csv")
    comparison_hours, comparison_e2, comparison_r = read_csv("menopause.csv")
    if not np.array_equal(hours, comparison_hours):
        raise ValueError("Baseline and menopause must share the same clock.")
    estradiol = np.array([e2, comparison_e2])
    sensitivity = np.array([r, comparison_r])

    # The two markers identify the parameter pairs used for the traces below.
    fig = plt.figure(figsize=(13, 10), layout="constrained")
    panels = fig.add_gridspec(2, 2, height_ratios=(5, 4.25))
    top = panels[0, :].subgridspec(1, 3, width_ratios=(1, 3.2, 1))
    ax = fig.add_subplot(top[0, 1])
    ax.set_box_aspect(0.95)
    mesh = heatmap(ax, lh, amplitude, fold)
    for exponent, marker, label in [
        (LH_DEFAULT, "o", "Baseline"),
        (MENOPAUSE_LH_EXPONENT, "s", "Comparison"),
    ]:
        ax.plot(
            exponent,
            AMPLITUDE_DEFAULT,
            marker,
            color="white",
            markeredgecolor="black",
            clip_on=False,
            label=label,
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
        f"C) Menopause (ovarian sensitivity steepness = {MENOPAUSE_LH_EXPONENT:g})",
    )
    # Keep the scales identical so differences in E2 and R are directly comparable.
    for run, title in enumerate(titles):
        rows = panels[1, run].subgridspec(2, 1)
        e2_ax = fig.add_subplot(rows[0])
        r_ax = fig.add_subplot(rows[1], sharex=e2_ax)
        e2_ax.set_title(title, loc="left", fontweight="bold")
        e2_ax.plot(hours, estradiol[run], color=E2_COLOR, lw=1.2)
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
