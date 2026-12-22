"""Figure 5. Compare temperature rhythm power before and during pregnancy."""

import matplotlib.pyplot as plt
import numpy as np

from plotting import HERE, IVY_COLOR, MODEL_BAR_COLOR, read_named_csv


def bars(ax, periods, model, mice, title, ylabel):
    """Show mouse and model percentages side by side at each period."""
    # Give each rhythm an equally spaced horizontal position (0, 1, 2, ...).
    x = np.arange(len(periods))
    # Each tuple holds the shift, full percentage array, color and label for one dataset.
    # Put the model on the left of each pair, as in Figure 1.
    for shift, power, color, label in [
        (-0.18, model, MODEL_BAR_COLOR, "Model"),
        (0.18, mice, IVY_COLOR, "Cortes et al."),
    ]:
        # One call pairs all shifted x-positions with their percentages to create the bars.
        # group stores the graphical bars, not their numeric percentage values.
        group = ax.bar(x + shift, power, 0.32, color=color, label=label)
        # Format each bar's percentage and place its label above the corresponding bar.
        labels = ["100%" if value == 100 else f"{value:.2f}%" for value in power]
        ax.bar_label(group, labels=labels, padding=4, fontsize=10)
    ax.set_title(title, loc="left", pad=15, weight="bold")
    ax.set_ylabel(ylabel)
    ax.set_xticks(x, [f"{p:g} h" for p in periods], weight="bold")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dbe4e9")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(length=0, pad=7)


def main():
    # Load already-calculated FFT percentages; columns are accessible by their CSV names.
    power = read_named_csv("rhythm_power.csv")
    periods = power["period_h"]
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(12, 9.5))
    fig.subplots_adjust(left=0.105, right=0.97, top=0.80, bottom=0.06, hspace=0.42)
    fig.suptitle(
        "Core temperature rhythms before and during pregnancy",
        x=0.045,
        y=0.965,
        ha="left",
        fontsize=20,
        weight="bold",
    )

    # Panel A uses a linear scale with the 24-hour rhythm set to 100%.
    bars(
        top,
        periods,
        power["model_strength_pct"],
        power["mouse_strength_pct"],
        "A    Nonpregnant power relative to 24 h",
        "Power relative to 24 h",
    )
    top.set_yticks([50, 100], ["50%", "100%"])
    top.set_ylim(0, 112)  # Leave space for labels above the 100% bars.

    # Panel B shows the percentage of control power retained in pregnancy.
    bars(
        bottom,
        periods,
        power["model_retained_pct"],
        power["mouse_retained_pct"],
        "B    Power retained in late pregnancy",
        "Power retained",
    )
    # Use fixed 5-percentage-point intervals from 0% through 30%.
    ticks = np.arange(0, 31, 5)
    bottom.set_yticks(ticks, [f"{v:g}%" for v in ticks])
    # Extend the axis above the highest tick to leave room for bar labels.
    bottom.set_ylim(0, 34)
    # Retrieve Panel A's graphical objects and labels; * unpacks them for a shared legend.
    fig.legend(
        *top.get_legend_handles_labels(),
        loc="upper left",
        bbox_to_anchor=(0.035, 0.924),
        ncol=2,
        frameon=False,
        fontsize=12,
    )

    # Save the completed figure in the script's directory, then release it from memory.
    fig.savefig(HERE / "figure5.pdf", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
