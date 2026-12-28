"""Figure 2. E2 rhythm power across steepness, SCN and sleep sweeps."""

# BytesIO acts like a temporary file in memory while we assemble the three panels.
from io import BytesIO

# Use plt for plotting and np for calculations on rows and columns of numbers.
import matplotlib.pyplot as plt
import numpy as np
# withStroke draws the outline around a line.
from matplotlib.patheffects import withStroke
# These tools read, assemble, resize and position PDF pages.
from pypdf import PdfReader, PdfWriter, Transformation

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
    # == checks every setting for equality. flatnonzero finds the matching index and
    # item() extracts that one number.
    index = np.flatnonzero(axis == baseline).item()
    # : selects all periods. [index] keeps the baseline as a column with six rows. NumPy
    # divides each row by its own baseline across every setting. For instance, 30 divided
    # by 15 gives a twofold change.
    return axis, power / power[:, [index]]


# The * means that when calling this function, every argument
# after the * must be specified by name (e.g. ticks=[1, 2, 3]).
def plot_sweep(x, fold, *, ticks, labels, baseline, note, title, pad, xlabel):
    """Draw one row per period and one column per parameter value."""
    # fig is the page and ax is the plotting area. Let Matplotlib fit labels around it.
    fig, ax = plt.subplots(figsize=(10, 4.5), layout="constrained")
    # Remove the borders on the top and right.
    ax.spines[["top", "right"]].set_visible(False)
    # Align the heading to the left. pad controls the gap above the plot.
    ax.set_title(title, loc="left", fontsize=18, fontweight="bold", pad=pad)

    # Each row represents one period, with the one-hour rhythm at the top.
    # Make row positions 0 through 5, regardless of how far apart the actual periods are.
    rows = np.arange(len(PERIODS))
    # Each color shows a ratio to baseline. Keep the returned grid for the colorbar.
    mesh = heatmap(ax, x, rows, fold)
    # Put the actual hours beside the row numbers. :g prints compact numbers.
    ax.set_yticks(rows, [f"{period:g}" for period in PERIODS])
    # Pair the horizontal tick positions with the text supplied by the caller.
    ax.set_xticks(ticks, labels)
    # Reversing the vertical limits puts row zero at the top. Half a unit on each end
    # keeps the outer cells fully visible.
    ax.set(ylim=(len(PERIODS) - 0.5, -0.5), xlabel=xlabel, ylabel="E2 rhythm period (h)")

    # A white outline keeps the baseline visible on dark cells.
    # Draw a thin dark dashed line at the baseline x value. A wider white stroke
    # underneath outlines it.
    ax.axvline(
        baseline,
        color="#333333",
        linestyle="--",
        linewidth=1,
        path_effects=[withStroke(linewidth=2, foreground="white")],
    )
    # Use the data value for x and a fraction of the plot height for y. 1.02 places the
    # note just above the line.
    ax.text(baseline, 1.02, note, transform=ax.get_xaxis_transform(), ha="center", va="bottom")
    # Add the color key. pad controls its gap from the plot and aspect controls its
    # proportions.
    add_colorbar(fig, ax, mesh, pad=0.025, aspect=19)
    # Give this figure back to the function building the PDF.
    return fig


def steepness_panel():
    """Show one map per period on a shared fold-change scale."""
    # Unpack the two axes and six power maps. _ holds the unused nighttime amplitude map.
    lh, amplitude, fold, _ = steepness_grid()
    # Arrange six plots in two rows of three. sharex and sharey keep the scales aligned.
    fig, axes = plt.subplots(2, 3, figsize=(12, 7), sharex=True, sharey=True, layout="constrained")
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
    add_colorbar(fig, axes, mesh)
    # Give the whole group one x label, one y label and one title. The backslash-n starts
    # a new line in the y label.
    fig.supxlabel("Steepness (Ovarian Sensitivity to LH)")
    fig.supylabel("Steepness (GnRH pulse amplitude\nto KNDy neuropeptides)")
    fig.suptitle("A. Steepness of Pulse Amplitude and Ovarian Sensitivity", fontweight="bold")
    # Index [0, 1] is the middle plot in the first row. Center the legend just above it.
    axes[0, 1].legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.08))
    # Return the complete six-plot panel.
    return fig


def scn_panel():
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
    return plot_sweep(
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


def sleep_panel():
    """A multiplier of 2 doubles the interval between pulses during sleep."""
    # Load the sleep multipliers and power ratios for the second sweep.
    multipliers, fold = sweep("sleep_sweep.csv", SLEEP_DEFAULT)
    # linspace gives 11 equally spaced marks including both endpoints, 1.0 through 2.0.
    ticks = np.linspace(1, 2, 11)
    # The multipliers already increase from left to right. Keep the matching power columns
    # in their original order.
    return plot_sweep(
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


def panel_page(fig):
    """Keep the vector labels and original panel dimensions without writing a file."""
    # Create an empty in-memory file.
    buffer = BytesIO()
    # Draw this figure into it as a PDF with 300 dots per inch for the colored cells.
    fig.savefig(buffer, format="pdf", dpi=300)
    # Free the plot once its contents are in the buffer.
    plt.close(fig)
    # PDF pages are counted from zero. Return the first (and only) page.
    return PdfReader(buffer).pages[0]


def main():
    """Stack panels A, B and C at equal width on a single page."""
    # Build the three figures in reading order. Each inner call draws a figure and
    # panel_page converts it to one PDF page.
    pages = [
        panel_page(steepness_panel()),
        panel_page(scn_panel()),
        panel_page(sleep_panel()),
    ]
    # Use the first page's width as the target. float converts the PDF measurement to a
    # number Python can divide.
    width = float(pages[0].mediabox.width)
    # Calculate one resize factor per page. A half-width page would need a factor of 2.
    scales = [width / float(page.mediabox.width) for page in pages]
    # Pair pages with their factors and scale each height by the same amount as its width
    # to preserve proportions.
    heights = [scale * float(page.mediabox.height) for page, scale in zip(pages, scales)]

    # PDF coordinates start at the bottom left. Work downward from the top edge.
    # Start a new PDF document.
    writer = PdfWriter()
    # The sum of the scaled heights is the height of the final page.
    top = sum(heights)
    # Create a blank page large enough to hold all three panels.
    sheet = writer.add_blank_page(width=width, height=top)
    # zip keeps each panel with its own scale and final height.
    for page, scale, height in zip(pages, scales, heights):
        # -= subtracts the panel height from top. This gives the bottom edge of this panel
        # and the top edge for the next one.
        top -= height
        # Resize the panel and move it upward from the page origin to the calculated
        # position.
        placement = Transformation().scale(scale).translate(ty=top)
        # Draw that panel on the shared sheet.
        sheet.merge_transformed_page(page, placement)

    # Join the script folder with the filename and write the assembled PDF.
    writer.write(HERE / "figure2.pdf")


# Only build the PDF when this script is run directly.
if __name__ == "__main__":
    main()
