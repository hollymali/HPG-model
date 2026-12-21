"""Figure 1. Compare temperature rhythm power before and during pregnancy."""

import matplotlib.pyplot as plt
import numpy as np

import TEMPERATURE_MODEL as thermal
from plotting import HERE, IVY_COLOR, MODEL_BAR_COLOR, read_csv


def bars(ax, periods, ivy, model, title, ylabel):
    """Show mouse and model percentages side by side at each period."""
    x = np.arange(len(periods))
    for shift, power, color, label in [
        (-0.18, ivy, IVY_COLOR, "Ivy’s mice"),
        (0.18, model, MODEL_BAR_COLOR, "Model"),
    ]:
        group = ax.bar(x + shift, power, 0.32, color=color, label=label)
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
    power = read_csv("rhythm_power.csv")
    periods = power["period_h"]
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(12, 9.5))
    fig.subplots_adjust(left=0.105, right=0.97, top=0.80, bottom=0.13, hspace=0.48)
    fig.suptitle(
        "Core temperature rhythms before and during pregnancy",
        x=0.045,
        y=0.965,
        ha="left",
        fontsize=20,
        weight="bold",
    )

    # Panel A uses a log scale to keep the weakest rhythms visible.
    bars(
        top,
        periods,
        power["mouse_strength_pct"],
        power["model_strength_pct"],
        "A    Nonpregnant power relative to 24 h",
        "Power relative to 24 h (log₂ scale)",
    )
    ticks = 100 / 2 ** np.arange(13)
    top.set_yscale("log", base=2)
    top.set_yticks(ticks, [f"{v:.3f}".rstrip("0").rstrip(".") + "%" for v in ticks])
    top.set_ylim(ticks[-1] / 2, 210)
    top.tick_params(axis="y", labelsize=8)

    # Panel B shows the percentage of control power retained in pregnancy.
    ivy_retained = power["mouse_retained_pct"]
    model_retained = power["model_retained_pct"]
    bars(
        bottom,
        periods,
        ivy_retained,
        model_retained,
        "B    Power retained in late pregnancy",
        "Power retained",
    )
    largest = max(model_retained.max(), ivy_retained.max())
    step = 5 * max(1, np.ceil(largest / 25))
    ticks = np.arange(6) * step
    bottom.set_yticks(ticks, [f"{v:g}%" for v in ticks])
    bottom.set_ylim(0, step * 5.5)
    fig.legend(
        *top.get_legend_handles_labels(),
        loc="upper left",
        bbox_to_anchor=(0.035, 0.924),
        ncol=2,
        frameon=False,
        fontsize=12,
    )

    # Pull the heat and activity labels from the temperature model.
    fig.text(0.965, 0.892, "Model · Days 4–6 after warmup", ha="right", fontsize=11)
    fig.text(
        0.045,
        0.066,
        f"Ambient temperature {thermal.AMBIENT_TEMPERATURE_C:g} °C    ·    "
        f"Basal heat {thermal.OVX_BACKGROUND_HEAT_KCAL_H:g} kcal/h    ·    "
        f"Maximum E₂ heat {thermal.E2_WHOLE_BODY_THERMOGENIC_FRACTION:.1%} of basal heat    ·    "
        f"E₂ half-saturation {thermal.E2_HEAT_HALF_PG_ML:g} pg/mL",
        fontsize=10,
    )
    fig.text(
        0.045,
        0.038,
        f"Pregnancy adds {thermal.PREGNANT_ADDED_E2:g} pg/mL E₂ and retains "
        f"{thermal.PREGNANT_ACTIVITY_MULTIPLIER:.1%} of activity heat.  "
        "Mouse data from Cortes, Xiong et al., Table S1 (7 mice per group).",
        fontsize=10,
    )
    fig.savefig(HERE / "fit_c_baseline_retention.pdf", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
