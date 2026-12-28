"""Figure 5. Plot temperature rhythm power as panels C and D of the manuscript figure."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

# Use the repository's colors, output folder and CSV reader.
from plotting import HERE, IVY_COLOR, MODEL_BAR_COLOR, read_named_csv


def bars(ax, periods, model, mice):
    """Draw one pair of bars per rhythm, with the model on the left."""
    # Put the five pairs at equally spaced positions, even though the periods
    # themselves are unevenly spaced (24, 12, 8, 6 and 4 hours).
    x = np.arange(len(periods))
    # Each pass draws one data series. The shift moves each bar away from
    # the center of its pair so the two numbers above it have room.
    for shift, power, color, label in [
        (-0.224, model, MODEL_BAR_COLOR, "Model"),
        (0.224, mice, IVY_COLOR, "Cortes et al."),
    ]:
        group = ax.bar(x + shift, power, width=0.385, color=color, label=label)
        # The y-axis carries the percent signs. Keep two decimal places so
        # small values such as 0.04 remain visible even on a very short bar.
        labels = ["100" if value == 100 else f"{value:.2f}" for value in power]
        ax.bar_label(group, labels=labels, padding=1.85, fontsize=7)

    # Leave a small margin outside the first and last pairs.
    ax.set_xlim(-0.49, len(periods) - 0.51)
    ax.set_xticks(x, [f"{period:g}" for period in periods])
    ax.set_xlabel("Rhythm period (h)", labelpad=1.7, fontsize=8.7)
    # The table already stores percentages, so a value of 100 means 100%.
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
    ax.tick_params(length=2.5, width=0.55, pad=2.6, labelsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_linewidth(0.58)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dbe4e9", linewidth=0.42)


def panel(fig, start, letter, title):
    """Make one plot and its heading in the left or right half of the page."""
    # All positions are fractions of the full page. The left half starts at
    # 0 and the right half at 0.5. Align the title with the vertical axis.
    left = start + 0.057
    fig.text(start + 0.007, 0.978, letter, fontsize=19.5, weight="bold", va="top")
    fig.text(left, 0.95, title, fontsize=10.45, weight="bold", va="top")
    # The four entries give the plot's left edge, bottom edge, width and height.
    return fig.add_axes([left, 0.187, 0.429, 0.638])


def main():
    # Read the saved percentages once. Both panels use the same rhythm periods.
    power = read_named_csv("rhythm_power.csv")
    periods = power["period_h"]
    # Keep the font settings local to this figure. Use an available sans-serif
    # font on each computer and embed TrueType text in the vector PDF.
    style = {
        "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"],
        "pdf.fonttype": 42,
    }
    with plt.rc_context(style):
        # The two panels together occupy one full-width manuscript row, in inches.
        fig = plt.figure(figsize=(7.2, 1.98))

        # C compares each nonpregnant rhythm with the same group's 24-hour power.
        left = panel(fig, 0, "C", "Nonpregnant power relative to 24 h")
        bars(left, periods, power["model_strength_pct"], power["mouse_strength_pct"])
        left.set_yticks([0, 50, 100])
        left.set_ylim(0, 116)  # Leave room for both numbers above the 100% bars.

        # D compares late pregnancy with nonpregnancy at each individual period.
        right = panel(fig, 0.5, "D", "Power retained in late pregnancy")
        bars(right, periods, power["model_retained_pct"], power["mouse_retained_pct"])
        right.set_yticks([0, 10, 20, 30])
        right.set_ylim(0, 30)

        # Keep each legend away from its panel's tallest bars. The anchor
        # coordinates are fractions of the plot area, with y=1 at the top.
        for ax, corner, anchor_x in [
            (left, "upper right", 0.988),
            (right, "upper left", 0.015),
        ]:
            ax.legend(
                loc=corner,
                bbox_to_anchor=(anchor_x, 1.005),
                ncol=2,
                fontsize=8.6,
                handlelength=1.35,
                handletextpad=0.46,
                columnspacing=1.15,
                borderpad=0.2,
                borderaxespad=0,
                facecolor="white",
                edgecolor="none",
                framealpha=1,
            )

        # Save beside this script so the output path stays the same in any IDE.
        fig.savefig(HERE / "figure5.pdf")
        plt.close(fig)


if __name__ == "__main__":
    main()
