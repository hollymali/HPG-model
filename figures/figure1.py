"""Figure 1. Compare model and Licinio hormone traces and three-day E2 power."""

# Use plt to create the figure and np to work with arrays of measurements.
import matplotlib.pyplot as plt
import numpy as np

# Import the shared color, output folder and functions for clocks, bars and reading
# tables.
from plotting import E2_COLOR, HERE, clock_axis, power_bars, read_csv

# These color codes give observations a gray line and modeled LH a red line.
LICINIO_COLOR = "#606060"
LH_COLOR = "#b62932"


# The indented lines inside main run together to build and save the figure.
def main():
    # read_csv returns columns in file order. Keep the first three and collect the unused
    # columns in *_.
    hours, e2, lh, *_ = read_csv("baseline.csv")
    # Here we want all three columns, so give each one a name.
    observed_hours, observed_e2, observed_lh = read_csv("licinio_7min.csv")
    # Keep the first two and last columns. *_ absorbs the added-dose columns in between.
    periods, model_power, *_, observed_power = read_csv("fft_power.csv")

    # Repeat the first measurement at 08:00 the next morning for interpolation.
    # append returns a new array. Hour 24 is the right edge of the plot.
    observed_hours = np.append(observed_hours, 24)
    # [0] selects the first reading. Reuse it for both hormones to close the curves
    # without claiming another observation.
    observed_e2 = np.append(observed_e2, observed_e2[0])
    observed_lh = np.append(observed_lh, observed_lh[0])

    # fig is the entire 12 by 7 inch page. Constrained layout makes room for labels.
    fig = plt.figure(figsize=(12, 7), layout="constrained")
    # Split the page into two rows and two columns.
    grid = fig.add_gridspec(2, 2)
    # Positions are [row, column], starting at zero. Put E2 at top left and LH at top
    # right.
    e2_ax = fig.add_subplot(grid[0, 0])
    lh_ax = fig.add_subplot(grid[0, 1])
    # The colon means all columns, so the lower panel spans the full width.
    power_ax = fig.add_subplot(grid[1, :])
    # Keep the two hormone plots on the same horizontal time scale.
    e2_ax.sharex(lh_ax)
    # The loop runs twice. Each tuple supplies a plot, two series, line color, units and
    # legend location. The first pass draws E2 and the second draws LH.
    for ax, model, observed, color, units, location in [
        (e2_ax, e2, observed_e2, E2_COLOR, "E2 (pg/mL)", "upper right"),
        (lh_ax, lh, observed_lh, LH_COLOR, "LH (IU/L)", "upper left"),
    ]:
        # Plot model time against concentration. lw sets line width and label supplies the
        # legend text.
        ax.plot(hours, model, color=color, label="Model", lw=2.5)
        # Use the same horizontal positions for the gray curve. interp joins the
        # seven-minute observations with straight lines to estimate values at those
        # positions.
        ax.plot(
            hours,
            np.interp(hours, observed_hours, observed),
            color=LICINIO_COLOR,
            label="Licinio et al.",
            lw=1.3,
        )
        # Add clock labels and shade the sleep interval using plotting.py.
        clock_axis(ax)
        # Start at zero and leave 20% space above the higher of the two peaks.
        ax.set(xlabel="Clock time", ylabel=units, ylim=(0, 1.2 * max(model.max(), observed.max())))
        # Put both line labels in a single row at the location chosen for this hormone.
        ax.legend(frameon=False, ncol=2, loc=location)

    # The observed spectrum uses one recorded day repeated three times.
    # [::-1] reads each array backward so 24 h comes first. Reverse both power
    # arrays with the periods to keep each pair of bars under the correct label.
    power_bars(
        power_ax,
        periods[::-1].astype(int),
        model_power[::-1],
        observed_power[::-1],
        "Model",
        "Licinio et al. (one day repeated)",
        LICINIO_COLOR,
    )
    # Center the legend so it clears the label above the 24-hour model bar.
    power_ax.get_legend().set_loc("upper center")
    # Explain the range of periods included in each bar.
    power_ax.set_xlabel("Target period (h) with ±10% bands")
    # Leave room above and below the bars for their labels.
    power_ax.margins(y=0.15)
    # Store the three headings in the same order as the panels.
    titles = ("A. Estradiol", "B. Luteinizing Hormone", "C. Estradiol Rhythm Power (3-Day FFT)")
    # zip pairs each plot with its heading, one pair per loop.
    for ax, title in zip((e2_ax, lh_ax, power_ax), titles):
        # Place a bold title at the left edge.
        ax.set_title(title, loc="left", fontweight="bold")
        # Spines are plot borders. Hide the upper and right borders.
        ax.spines[["top", "right"]].set_visible(False)

    # / joins the script folder and filename. Save the complete page as a PDF.
    fig.savefig(HERE / "figure1.pdf", dpi=300)
    # Release the figure now that it is saved.
    plt.close(fig)


# Run main when Python starts this script directly. Importing it leaves main available to
# call later.
if __name__ == "__main__":
    main()
