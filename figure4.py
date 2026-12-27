"""Figure 4. Compare nighttime E2 amplitude and daily traces at two grid settings."""

# Use plt for drawing and np for comparing and grouping numeric arrays.
import matplotlib.pyplot as plt
import numpy as np

# Import the comparison exponent so the marker and its label match the simulation.
from MODEL import MENOPAUSE_LH_EXPONENT
# These names come from plotting.py. They supply the baseline settings, style, folder and
# functions shared with the other figures.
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


# main builds the map first and the two sets of traces below it.
def main():
    # Here lh and amplitude are exponents on the two axes. Skip the power maps with _.
    # fold is the median nighttime excursion divided by its baseline value.
    lh, amplitude, _, fold = steepness_grid()
    # Keep the first two columns and the last one. *_ collects the intervening columns
    # that this plot does not use.
    hours, e2, *_, r = read_csv("baseline.csv")
    # The comparison file has exactly three columns, so assign them in order.
    comparison_hours, comparison_e2, comparison_r = read_csv("menopause.csv")
    # Check that both files have identical time points before using a single time axis.
    if not np.array_equal(hours, comparison_hours):
        # Raise an error with an explanation if the check fails.
        raise ValueError("Baseline and menopause must share the same clock.")
    # Make a two-row array. Row 0 is the baseline E2 series and row 1 is the comparison.
    estradiol = np.array([e2, comparison_e2])
    # Put sensitivity R in the same order so one row number works for both measurements.
    sensitivity = np.array([r, comparison_r])

    # The two markers identify the parameter pairs used for the traces below.
    # Make a 13 by 10 inch page with automatic spacing for the labels.
    fig = plt.figure(figsize=(13, 10), layout="constrained")
    # Divide the page into two rows and two columns. The upper row gets slightly more
    # height.
    panels = fig.add_gridspec(2, 2, height_ratios=(5, 4.25))
    # [0, :] spans the whole top row. Divide it into three parts with a wide center and
    # equal side spaces.
    top = panels[0, :].subgridspec(1, 3, width_ratios=(1, 3.2, 1))
    # Draw the heatmap in the center section, numbered 1 because Python starts at 0.
    ax = fig.add_subplot(top[0, 1])
    # Set the plot height to 95% of its width.
    ax.set_box_aspect(0.95)
    # Color each combination of exponents by its fold change. A value of 2 means twice the
    # baseline median excursion.
    mesh = heatmap(ax, lh, amplitude, fold)
    # Each tuple gives a horizontal coordinate, a symbol and a legend name. Use a circle
    # for baseline and a square for the comparison.
    for exponent, marker, label in [
        (LH_DEFAULT, "o", "Baseline"),
        (MENOPAUSE_LH_EXPONENT, "s", "Comparison"),
    ]:
        # Keep the vertical coordinate fixed at the reference pulse exponent. Use a white
        # fill, dark edge and no clipping for both markers.
        ax.plot(
            exponent,
            AMPLITUDE_DEFAULT,
            marker,
            color="white",
            markeredgecolor="black",
            clip_on=False,
            label=label,
        )
    # Each axis runs half a cell beyond the first and last centers. Label the two
    # exponents separately so the reader can tell which one changed.
    ax.set(
        xlim=(0.975, 5.025),
        ylim=(0.975, 5.025),
        xlabel="Steepness (Ovarian Sensitivity to LH)",
        ylabel="Steepness (GnRH pulse amplitude\nto KNDy neuropeptides)",
    )
    # Remove the upper and right plot borders.
    ax.spines[["top", "right"]].set_visible(False)
    # Pass the colored grid to the shared colorbar function with this figure's measurement
    # name.
    add_colorbar(fig, ax, mesh, "Median nighttime E2 amplitude / baseline")
    # Add the panel heading at the upper left.
    ax.set_title("A) Nighttime E2", loc="left", fontweight="bold")
    # Anchor the lower right corner of the two-column legend to the upper right of the
    # plot.
    ax.legend(
        frameon=False, loc="lower right", bbox_to_anchor=(1, 1), ncol=2, borderaxespad=0, fontsize=9
    )

    # Keep the two headings in data order. The f-string inserts the comparison exponent,
    # with :g removing unnecessary zeros.
    titles = (
        "B) Baseline",
        f"C) Menopause (ovarian sensitivity steepness = {MENOPAUSE_LH_EXPONENT:g})",
    )
    # Keep the scales identical so differences in E2 and R are directly comparable.
    # enumerate gives (0, first title) and (1, second title). run selects both the plot
    # column and the matching row of data.
    for run, title in enumerate(titles):
        # Divide this bottom panel into two stacked plots.
        rows = panels[1, run].subgridspec(2, 1)
        # Put E2 above R and link their time axes using sharex.
        e2_ax = fig.add_subplot(rows[0])
        r_ax = fig.add_subplot(rows[1], sharex=e2_ax)
        # Use the heading for the current run above the pair.
        e2_ax.set_title(title, loc="left", fontweight="bold")
        # Plot this run's E2 in blue and its sensitivity in purple. lw is the line width.
        e2_ax.plot(hours, estradiol[run], color=E2_COLOR, lw=1.2)
        r_ax.plot(hours, sensitivity[run], color="#71468c", lw=1.2)
        # max() searches both runs together. Leave 5% above the largest E2 reading for
        # each panel.
        e2_ax.set(ylabel="Ovarian E2 (pg/mL)", ylim=(0, 1.05 * estradiol.max()))
        # Show sensitivity from zero to just above one and put the clock label below it.
        r_ax.set(ylabel="Ovarian sensitivity (R)", ylim=(0, 1.05), xlabel="Clock time")
        # Mark zero, half sensitivity and full sensitivity.
        r_ax.set_yticks([0, 0.5, 1])
        # Hide duplicate time labels on the upper plot.
        e2_ax.tick_params(labelbottom=False)
        # Apply the same clock labels, nighttime shading and border choices to both plots.
        for trace_ax in (e2_ax, r_ax):
            clock_axis(trace_ax)
            trace_ax.spines[["top", "right"]].set_visible(False)

    # Save the figure in the script folder and close it to free memory.
    fig.savefig(HERE / "figure4.pdf", dpi=300)
    plt.close(fig)


# Call main for a direct run. Importing this file alone leaves the function uncalled.
if __name__ == "__main__":
    main()
