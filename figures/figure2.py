"""Figure 2. E2 rhythm power across steepness, SCN and sleep sweeps."""

# Use plt for plotting and np for calculations on rows and columns of numbers.
import matplotlib.pyplot as plt
import numpy as np
# withStroke draws the outline around a line.
from matplotlib.patheffects import withStroke

# Import the dictionary of default model settings.
from MODEL import REFERENCE
# Reuse the baseline coordinates, output directory and functions from plotting.py.
from plotting import (
    AMPLITUDE_DEFAULT,
    HERE,
    LH_DEFAULT,
    add_colorbar,
    heatmap,
    read_csv,
    steepness_grid,
)
# Read the cycle lengths in the same order used to calculate power.
from rhythm_fft import PERIODS

# Use dictionary keys to look up the reference minimum, maximum and sleep factor.
SCN_DEFAULT = REFERENCE["scn_min"]
SCN_MAX = REFERENCE["scn_max"]
SLEEP_DEFAULT = REFERENCE["sleep_multiplier"]


# A sweep changes one setting at a time. name tells us which CSV to read and baseline
# tells us which setting to compare against.
def sweep(name, baseline):
    """Divide each period's power by its value at the baseline setting."""
    # read_csv returns a separate array for each CSV column.
    table = read_csv(name)
    # [0] gives the first row, containing the tested parameter settings.
    # [1:] gives the remaining six rows, each containing the power
    # values for a different rhythm.
    axis, power = table[0], table[1:]
    # == checks each setting. flatnonzero gives its position in the settings row.
    # For example, if the third setting matches, item() extracts 2 (we count from 0).
    index = np.flatnonzero(axis == baseline).item()
    # : selects all periods. [index] keeps the baseline as a column with six rows. NumPy
    # divides each row by its own baseline across every setting. For instance, 30 divided
    # by 15 gives a twofold change.
    return axis, power / power[:, [index]]


# The * means that when calling this function, every argument
# after the * must be specified by name (e.g. ticks=[1, 2, 3]).
def plot_sweep(panel, x, fold, *, ticks, labels, baseline, note, title, pad, xlabel):
    """Draw one row per period and one column per parameter value."""
    # panel is one section of the page. ax is the plot we draw inside it.
    ax = panel.subplots()
    # Remove the borders on the top and right.
    ax.spines[["top", "right"]].set_visible(False)
    # Align the heading to the left. Scale the gap above the plot by the same 1.2
    # factor as the title (18 points × 1.2 = 21.6 points).
    ax.set_title(title, loc="left", fontsize=21.6, fontweight="bold", pad=pad * 1.2)

    # Each row represents one period, with the one-hour rhythm at the top.
    # Make row positions 0 through 5, regardless of how far apart the actual periods are.
    rows = np.arange(len(PERIODS))
    # Each color shows a ratio to baseline. Keep the returned grid for the colorbar.
    mesh = heatmap(ax, x, rows, fold)
    # Put the actual hours beside the row numbers. :g prints compact numbers.
    ax.set_yticks(rows, [f"{period:g}" for period in PERIODS])
    # Pair the horizontal tick positions with the text supplied by the caller.
    ax.set_xticks(ticks, labels)
    # ylim lists the bottom and top of the plot in that order. With six periods,
    # 5.5 goes at the bottom and -0.5 at the top, so row numbers increase downward.
    # Row 0 is centered at 0 and extends from -0.5 to 0.5. The extra half unit at
    # each end keeps the first and last rows fully visible.
    ax.set(ylim=(len(PERIODS) - 0.5, -0.5), xlabel=xlabel, ylabel="E2 rhythm period (h)")

    # A wider white line underneath keeps the dashed baseline visible on dark cells.
    ax.axvline(
        baseline,
        color="#333333",
        linestyle="--",
        linewidth=1.2,
        path_effects=[withStroke(linewidth=2.4, foreground="white")],
    )
    # Use the data value for x and a fraction of the plot height for y. 1.02 places the
    # note just above the line.
    ax.text(baseline, 1.02, note, transform=ax.get_xaxis_transform(), ha="center", va="bottom")
    # Add the color key. pad controls its gap from the plot and aspect controls its
    # proportions.
    add_colorbar(panel, ax, mesh, pad=0.025, aspect=19)


def steepness_panel(panel):
    """Show one map per period on a shared fold-change scale."""
    # Unpack the two axes and six power maps. _ holds the unused nighttime amplitude map.
    lh, amplitude, fold, _ = steepness_grid()
    # Arrange six plots in two rows of three. sharex and sharey keep the scales aligned.
    axes = panel.subplots(2, 3, sharex=True, sharey=True)
    # axes.flat visits the plots in row order. zip pairs each one with a period. enumerate
    # adds an index called band, starting at 0.
    for band, (ax, period) in enumerate(zip(axes.flat, PERIODS)):
        # Keep all rows and columns with the two colons, selecting just this period along
        # the last dimension.
        mesh = heatmap(ax, lh, amplitude, fold[:, :, band])
        # Mark the two reference exponents with a white circle ("o") outlined in black.
        # clip_on=False keeps the whole marker visible near a boundary.
        ax.plot(
            LH_DEFAULT,
            AMPLITUDE_DEFAULT,
            "o",
            color="white",
            markeredgecolor="black",
            clip_on=False,
            # Insert the actual baseline numbers in the legend so it follows the model
            # settings.
            label=f"Baseline: LH {LH_DEFAULT:g}, amplitude {AMPLITUDE_DEFAULT:g}",
        )
        # These limits add half a cell (0.025) beyond the outer centers at 1 and 5.
        ax.set(xlim=(0.975, 5.025), ylim=(0.975, 5.025))
        # Insert the current period into the heading, for example "2 h".
        ax.set_title(f"{period:g} h", loc="left", fontweight="bold")
        # Hide two edges of each plot.
        ax.spines[["top", "right"]].set_visible(False)
    # The maps use the same scale, so the final mesh can supply the key for all six.
    add_colorbar(panel, axes, mesh)
    # Give the whole group one x label, one y label and one title. The backslash-n starts
    # a new line in the y label.
    panel.supxlabel("Steepness (Ovarian Sensitivity to LH)")
    panel.supylabel("Steepness (GnRH pulse amplitude\nto KNDy neuropeptides)")
    panel.suptitle("A. Steepness of Pulse Amplitude and Ovarian Sensitivity", fontweight="bold")
    # Index [0, 1] is the middle plot in the first row. Center the legend just above it.
    axes[0, 1].legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.08))


def scn_panel(panel):
    """Convert SCN minima to multiples of the baseline cosine amplitude."""
    # Read the minimum values and the power ratios relative to the default minimum.
    minima, fold = sweep("scn_sweep.csv", SCN_DEFAULT)
    # Amplitude is half the range. The factor of two cancels in the ratio.
    # With the maximum fixed, a smaller minimum produces a larger wave. The reference
    # minimum gives a ratio of 1.
    amplitude = (SCN_MAX - minima) / (SCN_MAX - SCN_DEFAULT)
    # Make tick marks every 0.02 from 0.90 through 1.08. arange stops before 1.09.
    ticks = np.arange(0.9, 1.09, 0.02)

    # As the SCN minimum increases, amplitude decreases. We want smaller amplitudes
    # on the left, so we reverse the amplitudes and their matching power columns.
    plot_sweep(
        panel,
        # In [start:stop:step], the first colon separates start from stop, and
        # the second separates stop from step. The stop index is excluded.
        # In [::-1], start and stop are blank, so we use the whole array.
        # The step of -1 means start at the last value and move backward one at a time.
        # Example: [1.08, 1.00, 0.92] becomes [0.92, 1.00, 1.08].
        amplitude[::-1],
        # In fold[rows, columns], the comma separates the row and column selections.
        # Before the comma, : keeps every rhythm row in its original order.
        # After the comma, ::-1 reverses the columns within each row.
        # Example: a power row [4, 1, 0.2] becomes [0.2, 1, 4], so the power of 4
        # stays paired with the amplitude 1.08 even though both moved to the right.
        fold[:, ::-1],
        # Label these positions as multiples and put the dashed reference line at 1.
        ticks=ticks,
        labels=[f"{t:g}×" for t in ticks],
        baseline=1,
        note="Baseline amplitude = 1×",
        # Set the panel heading, its spacing and the horizontal axis text.
        title="B. SCN Effect",
        pad=23,
        xlabel="SCN amplitude",
    )


def sleep_panel(panel):
    """A multiplier of 2 doubles the interval between pulses during sleep."""
    # Load the sleep multipliers and power ratios for the second sweep.
    multipliers, fold = sweep("sleep_sweep.csv", SLEEP_DEFAULT)
    # linspace gives 11 equally spaced marks including both endpoints, 1.0 through 2.0.
    ticks = np.linspace(1, 2, 11)
    # The multipliers already increase from left to right. Keep the matching power columns
    # in their original order.
    plot_sweep(
        panel,
        multipliers,
        fold,
        ticks=ticks,
        # Print one decimal place on ticks and two in the note at the model's default
        # multiplier.
        labels=[f"{t:.1f}×" for t in ticks],
        baseline=SLEEP_DEFAULT,
        note=f"Baseline value = {SLEEP_DEFAULT:.2f}×",
        # Supply the heading, gap and axis label for this panel.
        title="C. Sleep Effect",
        pad=10,
        xlabel="Sleep multiplier of GnRH inter-pulse interval",
    )


def main():
    """Draw all three panels on one page and save it once."""
    # The original page was 12 inches wide. Panel A was 7 inches tall, and the
    # two sweeps were each 5.4 inches tall after resizing them to the same width.
    width = 12
    top_height = 7
    sweep_height = 5.4
    height = top_height + 2 * sweep_height
    # figsize takes (width, height) in inches. "constrained" leaves room for labels.
    fig = plt.figure(figsize=(width, height), layout="constrained")
    # A tall page can make Matplotlib add extra space between the two rows of maps.
    # Use the normal label padding without that extra gap.
    fig.get_layout_engine().set(hspace=0)

    # The original sweeps grew from 10 to 12 inches wide. Their 3-point margins
    # grew by 20% too, so add 0.6 points of white space on each side.
    # Divide by 72 to convert points to inches. The gap between them has two margins.
    margin = 0.6 / 72
    inner_height = sweep_height - 2 * margin

    # GridSpec divides the page into 6 rows and 3 columns. We specify the gaps
    # ourselves, so set automatic vertical and horizontal spacing to zero.
    grid = fig.add_gridspec(
        6, 3, hspace=0, wspace=0,
        height_ratios=[top_height, margin, inner_height, 2 * margin, inner_height, margin],
        width_ratios=[margin, width - 2 * margin, margin],
    )
    # A subfigure is part of the same page with its own title, plots and colorbar.
    # In grid[row, column], counting starts at 0. The colon takes all three columns.
    top = fig.add_subfigure(grid[0, :])
    # B and C use the middle column. Rows 1, 3 and 5 are the blank margins.
    middle = fig.add_subfigure(grid[2, 1])
    bottom = fig.add_subfigure(grid[4, 1])
    steepness_panel(top)

    # Keep the same 20% increase for the text, axes and ticks in B and C.
    # For example, a 10-point tick label becomes 12 points. rc_context applies
    # these settings only inside the indented block, so panel A stays unchanged.
    with plt.rc_context({
        "font.size": 12, "axes.linewidth": 0.96, "axes.labelpad": 4.8,
        # size is the tick length, width is its thickness and pad is the gap to its label.
        "xtick.major.size": 4.2, "ytick.major.size": 4.2,
        "xtick.major.width": 0.96, "ytick.major.width": 0.96,
        "xtick.major.pad": 4.2, "ytick.major.pad": 4.2,
    }):
        scn_panel(middle)
        sleep_panel(bottom)

    # Save all three panels at once. The colored cells use 300 dots per inch.
    # Text and lines stay sharp when you zoom in. Close the figure to free memory.
    fig.savefig(HERE / "figure2.pdf", dpi=300)
    plt.close(fig)


# Only build the PDF when this script is run directly.
if __name__ == "__main__":
    main()
