"""Figure 3. Compare baseline with two fixed doses of added estradiol."""

# Use plt for drawing plots and np for working with numeric arrays.
import matplotlib.pyplot as plt
import numpy as np

# Read the dose values in the same order used to generate the data.
from MODEL import ADDED_E2_DOSES
# Bring in the shared colors, folder path and helpers for time axes, bars and CSVs.
from plotting import E2_COLOR, HERE, clock_axis, power_bars, read_csv

# Use orange for each added-dose comparison.
ADDED_COLOR = "#d88732"


# main groups all the steps needed to make the PDF.
def main():
    """Plot total E2 on the left and ovarian E2 rhythm power on the right."""
    # read_csv returns columns. Keep time and baseline E2, then let *_ collect the
    # remaining columns we will skip.
    hours, baseline, *_ = read_csv("baseline.csv")
    # Keep the first column as time. *added gathers the remaining columns into a list, one
    # total E2 series per dose.
    added_hours, *added = read_csv("added_e2.csv")
    # array_equal checks that every pair of times matches. "not" makes the next line run
    # only on a mismatch.
    if not np.array_equal(hours, added_hours):
        # Stop with a message because both curves below will use the baseline time axis.
        raise ValueError("Baseline and added E2 must share the same clock.")

    # Show long periods first and skip the last column, which holds the Licinio data.
    # : keeps all series. ::-1 reads each series backward so 24 hours comes first.
    # *added_power gathers the middle dose series and _ takes the unused last one.
    periods, baseline_power, *added_power, _ = read_csv("fft_power.csv")[:, ::-1]
    # Create a page and a two-by-two array of plots. Plots in the same column share their
    # horizontal scale.
    fig, axes = plt.subplots(2, 2, figsize=(14, 7.2), sharex="col", layout="constrained")

    # Each row compares a single dose with the same baseline.
    # enumerate gives row numbers i = 0 and 1. Unpack each row into the left time plot and
    # the right power plot.
    for i, (trace_ax, power_ax) in enumerate(axes):
        # Use the row number to look up the dose for this comparison.
        dose = ADDED_E2_DOSES[i]
        # Draw the blue baseline. lw sets the line width and label provides the legend
        # text.
        trace_ax.plot(hours, baseline, color=E2_COLOR, label="Baseline model", lw=1.5)
        # Overlay the matching total E2 series, which already includes the fixed dose.
        trace_ax.plot(hours, added[i], color=ADDED_COLOR, label="added E2 + ovarian E2", lw=1.3)
        # Add the 08:00 to 08:00 clock labels and sleep shading.
        clock_axis(trace_ax)
        # Find each curve's highest point, take the larger one and allow 20% extra space
        # above it.
        trace_ax.set(ylabel="E2 (pg/mL)", ylim=(0, 1.2 * max(baseline.max(), added[i].max())))
        # Put the two line names side by side in the upper right corner.
        trace_ax.legend(frameon=False, ncol=2, loc="upper right")

        # Draw paired bars for ovarian E2 power. astype(int) makes whole-hour labels. Use
        # the same i to match this dose's bars to its time plot.
        power_bars(
            power_ax,
            periods.astype(int),
            baseline_power,
            added_power[i],
            "Baseline model",
            # An f-string inserts the current dose into the legend text.
            f"+{dose} pg/mL added E2",
            ADDED_COLOR,
        )
        # The high dose nearly suppresses ovarian production. Scale each log axis separately.
        # Convert both sets of powers to base-10 exponents to calculate spacing on a log
        # scale.
        log_power = np.log10([baseline_power, added_power[i]])
        # Find the smallest and largest exponent across both sets.
        low, high = log_power.min(), log_power.max()
        # Allow at least one unit of log space in the padding calculation. One unit
        # corresponds to a factor of ten.
        span = max(high - low, 1.0)
        # Pad below by 8% and above by 24% of that span. Raising 10 to each limit converts
        # it back to power units.
        power_ax.set_ylim(10 ** (low - 0.08 * span), 10 ** (high + 0.24 * span))
        # Strings can be indexed too. Position 0 gives A and position 1 gives B.
        letter = "AB"[i]
        # Insert the letter and dose into the left title and label the right panel with
        # the analysis used.
        trace_ax.set_title(f"{letter}. Added E2 (+{dose} pg/mL)", loc="left", fontweight="bold")
        power_ax.set_title("Ovarian Estradiol 3-Day FFT", loc="left", fontweight="bold")

    # [1, 0] is the bottom left plot and [1, 1] is the bottom right. Label each column
    # once.
    axes[1, 0].set_xlabel("Clock time")
    axes[1, 1].set_xlabel("Target period (h) with ±10% bands")
    # .flat visits all four plots one at a time.
    for ax in axes.flat:
        # Hide the top and right edges of each plot.
        ax.spines[["top", "right"]].set_visible(False)

    # Save the page beside this script, then free the figure from memory.
    fig.savefig(HERE / "figure3.pdf", dpi=300)
    plt.close(fig)


# Run main only when this file is launched directly.
if __name__ == "__main__":
    main()
