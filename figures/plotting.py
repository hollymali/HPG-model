"""Read saved figure data and share plot styling across Figures 1–6."""

# Path lets us build filenames relative to the script's location.
from pathlib import Path

# NumPy (np) reads tables and performs calculations on arrays.
import numpy as np
# LogNorm maps equal ratios to equal steps along a color scale.
from matplotlib.colors import LogNorm

# Use the same settings as the simulation for the baseline markers and sleep shading.
from MODEL import REFERENCE, SLEEP_END_CLOCK_H, SLEEP_START_CLOCK_H, START_CLOCK_H

# __file__ is this script's path. resolve makes it absolute and parent gives its folder.
HERE = Path(__file__).resolve().parent
# HERE is figures/. Go up one level to the project folder, then into data/.
DATA = HERE.parent / "data"
# Look up the two reference exponents by name in the model's dictionary.
LH_DEFAULT = REFERENCE["inhibition_exponent"]
AMPLITUDE_DEFAULT = REFERENCE["n_amplitude_exponent"]
# The quoted # codes specify colors. Use this blue for E2.
E2_COLOR = "#2166a0"
# Tick marks on the color scale run from a quarter of baseline to four times baseline.
COLOR_TICKS = (0.25, 0.5, 1, 2, 4)

# Use consistent colors for the recorded mice, model bars, two temperature conditions and
# the shaded activity interval.
IVY_COLOR = "#828282"
MODEL_BAR_COLOR = "#2775ce"
NONPREGNANT_COLOR = "#118943"
PREGNANT_COLOR = "#e23c88"
ACTIVITY_SHADE = "#fff4bf"


# def defines a function. For example, read_csv("baseline.csv") uses that filename as
# name.
def read_csv(name):
    """Return numeric columns in header order."""
    # Split each line at commas and skip the header. unpack=True gives one array per
    # column, so the caller can assign a different variable to each column in order.
    return np.loadtxt(DATA / name, delimiter=",", skiprows=1, unpack=True)


def read_named_csv(name):
    """Load a generated CSV so the figures can refer to columns by name."""
    # names=True reads the first line as column names. dtype=None lets NumPy infer each
    # type. For example, table["period_h"] selects every entry in that column. UTF-8 tells
    # Python how to read the text.
    return np.genfromtxt(DATA / name, delimiter=",", names=True, dtype=None, encoding="utf-8")


def steepness_grid():
    """Return the two axes, six power maps and nighttime amplitude relative to baseline."""
    # The first two columns become lh and amplitude. *values gathers all remaining columns
    # into a list (six powers and a nighttime median).
    lh, amplitude, *values = read_csv("steepness_grid.csv")
    # unique removes duplicates and sorts the values to give the two heatmap axes.
    x, y = np.unique(lh), np.unique(amplitude)
    # For a complete grid, the row count must equal the product of the axis lengths. zip
    # pairs the two settings in each row. set removes duplicate pairs, so a smaller count
    # means a pair was repeated.
    if len(lh) != len(x) * len(y) or len(set(zip(lh, amplitude))) != len(lh):
        # Stop here if we cannot place exactly one result in every cell.
        raise ValueError("Expected one row per steepness pair")
    # & requires both settings to match. flatnonzero finds the matching row index and
    # item() extracts the single number from its array.
    baseline = np.flatnonzero((lh == LH_DEFAULT) & (amplitude == AMPLITUDE_DEFAULT)).item()
    # .T swaps rows and columns. Now each row contains all seven results for one pair of
    # settings.
    raw = np.array(values).T
    # Each row holds one amplitude exponent, with LH increasing across columns.
    # lexsort returns row indices. The last key is sorted first, so we group by amplitude,
    # then sort by LH exponent inside each group.
    order = np.lexsort((lh, amplitude))
    # Reorder rows and divide each measurement by its own baseline. reshape makes a grid
    # with one dimension each for y, x and measurement. -1 lets NumPy infer the seven
    # measurements.
    relative = (raw[order] / raw[baseline]).reshape(len(y), len(x), -1)
    # Each : keeps a whole dimension. :-1 takes all but the final measurement (the powers)
    # and -1 alone picks the last one (the median ratio).
    return x, y, relative[:, :, :-1], relative[:, :, -1]


# ax is the plot to draw on. Each entry of values supplies a color at an x and y position.
def heatmap(ax, x, y, values):
    """Use the same log scale for all fold changes in Figures 2 and 4."""
    # Return the colored grid so the caller can pass it to add_colorbar.
    return ax.pcolormesh(
        x,
        y,
        values,
        # Center each cell on the supplied coordinates.
        shading="nearest",
        # The _r reverses the red-blue palette so higher ratios appear red.
        cmap="RdBu_r",
        # [0] and [-1] select the first and last limits. On this scale 0.5 and 2 lie
        # equally far from 1.
        norm=LogNorm(vmin=COLOR_TICKS[0], vmax=COLOR_TICKS[-1]),
        # Store the dense grid as an image inside the PDF to keep the file smaller.
        rasterized=True,
    )


# The caller can replace the label. **options collects extra named settings such as pad
# into a dictionary.
def add_colorbar(fig, axes, mesh, label="Band power / baseline (±10%)", **options):
    """Use the same powers of two on every fold-change color scale."""
    # Use the grid's colors, add end markers for out-of-range values and pass the extra
    # settings along.
    bar = fig.colorbar(mesh, ax=axes, extend="both", ticks=COLOR_TICKS, **options)
    # Make one label per tick. The f inserts a value into the text and :g avoids
    # unnecessary trailing zeros.
    bar.ax.set_yticklabels([f"{tick:g}×" for tick in COLOR_TICKS])
    # Hide the smaller ticks between labeled ratios.
    bar.minorticks_off()
    # Explain which measurement the colors represent.
    bar.set_label(label)


def clock_axis(ax):
    """Label a day starting at 08:00 and shade sleep from 23:00 to 07:00."""
    # Find the elapsed hour at bedtime. 23 - 8 gives 15 hours after the plot begins.
    start = (SLEEP_START_CLOCK_H - START_CLOCK_H) % 24
    # % takes the remainder after whole days. It converts 7 - 23 into an 8-hour sleep
    # interval.
    duration = (SLEEP_END_CLOCK_H - SLEEP_START_CLOCK_H) % 24
    # Shade elapsed hours 15 to 23 light gray. A low zorder puts the strip behind the
    # data.
    ax.axvspan(start, start + duration, color="0.92", zorder=0)
    # range excludes its stop, so the four-hour spacing gives 0, 4, ... through 24.
    ticks = range(0, 25, 4)
    # Add 8 to each elapsed hour, wrap at midnight and use :02d to print two digits. For
    # example, elapsed hour 16 gets the label 00:00.
    ax.set_xticks(ticks, [f"{(START_CLOCK_H + h) % 24:02d}:00" for h in ticks])
    # Show the full day, from one 08:00 to the next.
    ax.set_xlim(0, 24)


def power_bars(ax, periods, left, right, left_label, right_label, right_color):
    """Pair each blue reference bar with its comparison on a common log scale."""
    # len counts the periods. arange gives evenly spaced positions starting at zero.
    positions = np.arange(len(periods))
    # Display the actual period at each position so even widely separated periods get
    # equal space.
    ax.set_xticks(positions, periods)
    # On a logarithmic axis a tenfold increase always moves the same distance.
    ax.set(ylabel="Power", yscale="log")
    # Each tuple supplies four variables for one pass. First shift every reference bar
    # left, then shift every comparison bar right.
    for offset, values, label, color in [
        (-0.22, left, left_label, E2_COLOR),
        (0.22, right, right_label, right_color),
    ]:
        # NumPy adds the offset to all positions. One bar call draws a whole series and
        # returns the objects needed to label it.
        bars = ax.bar(positions + offset, values, width=0.36, color=color, label=label)
        # Display the exponent, keeping full precision for each bar height.
        # log10 finds the exponent. For 100 it gives 2. Format to two decimals and use
        # Matplotlib's dollar signs and braces to display 2.00 as a superscript on 10.
        labels = [rf"$10^{{{np.log10(value):.2f}}}$" for value in values]
        # Put each label three points above its bar.
        ax.bar_label(bars, labels=labels, padding=3, fontsize=8)
    # Once both series exist, show their labels in two columns without a surrounding box.
    ax.legend(frameon=False, loc="upper left", ncol=2)
