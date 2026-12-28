"""Figure 5. Compare temperature rhythm power before and during pregnancy."""

# plt is the short name for the plotting library. np supplies arrays we can shift with one
# addition.
import matplotlib.pyplot as plt
import numpy as np

# Reuse the script folder, bar colors and table reader from plotting.py.
from plotting import HERE, IVY_COLOR, MODEL_BAR_COLOR, read_named_csv


# This function draws one panel. ax tells it where to draw. The other inputs supply the
# periods, percentages and text.
def bars(ax, periods, model, mice, title, ylabel):
    """Show mouse and model percentages side by side at each period."""
    # Give each rhythm an equally spaced horizontal position (0, 1, 2, ...).
    x = np.arange(len(periods))
    # Each tuple holds the shift, full percentage array, color and label for one dataset.
    # Put the model on the left of each pair, as in Figure 1.
    # The loop runs twice. Python assigns the four items in the current tuple to the four
    # names after "for", in order.
    for shift, power, color, label in [
        (-0.23, model, MODEL_BAR_COLOR, "Model"),
        (0.23, mice, IVY_COLOR, "Cortes et al."),
    ]:
        # One call pairs all shifted x-positions with their percentages to create the bars.
        # group stores the graphical bars, not their numeric percentage values.
        # Centers at -0.23 and +0.23 with a width of 0.38 leave a gap of 0.08
        # inside each pair and 0.16 between neighboring rhythms.
        group = ax.bar(x + shift, power, 0.38, color=color, label=label)
        # Format each bar's percentage and place its label above the corresponding bar.
        # The expression in brackets builds a list. Each value gets either the short label
        # 100% or a label with two decimal places from :.2f.
        labels = ["100%" if value == 100 else f"{value:.2f}%" for value in power]
        # Match the labels to the drawn bars in order and leave a three-point gap.
        # A white background keeps horizontal grid lines out of the numbers.
        numbers = ax.bar_label(
            group, labels=labels, padding=3, fontsize=11.5,
            bbox=dict(facecolor="white", edgecolor="none", pad=0.4),
        )
        # Nudge each number outward by two points so long percentages stay separate.
        for number in numbers:
            number.set_x(-2 if shift < 0 else 2)
    # Keep each outer pair just inside its end of the axis.
    ax.set_xlim(-0.52, len(periods) - 0.48)
    # Shift both headings left by 15% of the plot width to make room for the legend.
    ax.set_title(title, loc="left", x=-0.15, pad=10, fontsize=16, weight="bold")
    ax.set_ylabel(ylabel, fontsize=13)
    # At each position in x, print the actual period followed by h. :g drops trailing
    # zeros.
    ax.set_xticks(x, [f"{p:g} h" for p in periods], weight="bold")
    # Draw grid lines behind the bars and restrict them to the y ticks.
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dbe4e9")
    # Hide three plot borders, leaving the bottom edge.
    ax.spines[["top", "right", "left"]].set_visible(False)
    # Hide the small tick marks while keeping their text seven points away.
    ax.tick_params(length=0, pad=7, labelsize=12)


# main reads the table once and calls bars separately for each comparison.
def main():
    # Load already-calculated FFT percentages; columns are accessible by their CSV names.
    power = read_named_csv("rhythm_power.csv")
    # Select the entire period column by the exact spelling of its header.
    periods = power["period_h"]
    # The wide, short page fits the manuscript row at the existing font sizes.
    # figsize gives the full width and height in inches.
    fig, (left, right) = plt.subplots(1, 2, figsize=(16.07, 3.24))
    # Reserve space for the headings and hour labels. The middle gap leaves
    # room for the manuscript's second panel letter.
    fig.subplots_adjust(left=0.072, right=0.988, top=0.86, bottom=0.125, wspace=0.29)

    # The left plot uses a linear scale with the 24-hour rhythm set to 100%.
    # Pass the left plot and both strength columns in model-first order. Each number
    # compares a period's power with that same group's 24-hour power.
    bars(
        left,
        periods,
        power["model_strength_pct"],
        power["mouse_strength_pct"],
        "Nonpregnant Power Relative to 24 h",
        "Power Relative to 24 h",
    )
    # The first list gives numeric positions and the second list gives the labels to show
    # there.
    left.set_yticks([50, 100], ["50%", "100%"])
    left.set_ylim(0, 112)  # Leave space for labels above the 100% bars.

    # The right plot shows the percentage of control power retained in pregnancy.
    # Reuse the drawing function with different columns. Each percentage now compares
    # pregnancy with control at the same period.
    bars(
        right,
        periods,
        power["model_retained_pct"],
        power["mouse_retained_pct"],
        "Power Retained in Late Pregnancy",
        "Power Retained",
    )
    # Use fixed 5-percentage-point intervals from 0% through 30%.
    # arange starts at 0, adds 5 each time and stops before 31, so 30 is included.
    ticks = np.arange(0, 31, 5)
    # Pair the tick positions with labels like 5% and 10%.
    right.set_yticks(ticks, [f"{v:g}%" for v in ticks])
    # Extend the axis above the highest tick to leave room for bar labels.
    right.set_ylim(0, 34)
    # Both panels use the same colors. Take the legend entries from the left
    # panel and place them beside the right heading.
    fig.legend(
        *left.get_legend_handles_labels(),
        loc="center right",
        bbox_to_anchor=(0.988, 0.927),
        borderaxespad=0,
        borderpad=0,
        handlelength=1.3,
        handletextpad=0.45,
        columnspacing=1,
        ncol=2,
        frameon=False,
        fontsize=15,
    )

    # Embed TrueType fonts so the text stays scalable when the PDF is resized.
    with plt.rc_context({"pdf.fonttype": 42}):
        fig.savefig(HERE / "figure5.pdf")
    plt.close(fig)


# Run main only when this file is executed directly.
if __name__ == "__main__":
    main()
