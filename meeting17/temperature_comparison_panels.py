"""Compare Ivy's temperature rhythms with the Meeting 17 model."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import TEMPERATURE_MODEL as thermal
from mouse_traces import (
    CLOCK_ADVANCE_H,
    IVY,
    comparison_traces,
    select_traces,
)

HERE = Path(__file__).resolve().parent
PERIODS = np.array([24, 12, 8, 6, 4])
START_HOUR = 72  # Day 4 after warmup
WINDOW_HOURS = 72
COMPARISON_DAY = 6  # Keep the original figure's model day fixed for all mice
SAMPLES_PER_HOUR = 12  # One sample every five minutes
IVY_COLOR = "#828282"
MODEL_BAR_COLOR = "#2775ce"
NONPREGNANT_COLOR = "#118943"
PREGNANT_COLOR = "#e23c88"
ACTIVITY_SHADE = "#edf1f5"


def ivy_powers():
    """Average the seven mice in each group from Table S1, Fig. 1F–G."""
    # Match columns by period and compute group means before taking ratios.
    if IVY["periods_h"] != PERIODS.tolist():
        raise ValueError("The mouse and model periods must be in the same order.")
    control = list(IVY["CTL"]["power"].values())
    pregnant = list(IVY["PRE"]["power"].values())
    return np.mean(control, axis=0), np.mean(pregnant, axis=0)


def model_temperatures():
    """Keep the 72 hours on days 4–6 after warmup, sampled every five minutes."""
    model = thermal.run(output_h=START_HOUR + WINDOW_HOURS)
    hours = np.arange(WINDOW_HOURS * SAMPLES_PER_HOUR) / SAMPLES_PER_HOUR
    # Include hour 72 and exclude hour 144, giving exactly 864 samples per condition.
    sample_times = START_HOUR + hours
    nonpregnant = np.interp(sample_times, model["hour"], model["cycling_temperature_c"])
    pregnant = np.interp(sample_times, model["hour"], model["pregnant_temperature_c"])
    return hours, nonpregnant, pregnant


def rhythm_power(temperature):
    """Use exact FFT bins here. Meeting 16 instead sums ±10% period bands."""
    # In a 72-hour FFT, the bin number is the number of cycles in 72 hours.
    bins = np.rint(WINDOW_HOURS / PERIODS).astype(int)
    return abs(np.fft.rfft(temperature)[bins]) ** 2


def bars(ax, ivy, model, title, ylabel):
    """Keep mice on the left and model predictions on the right at every period."""
    x = np.arange(len(PERIODS))
    for shift, power, color, label in [
        (-0.18, ivy, IVY_COLOR, "Ivy’s mice"),
        (0.18, model, MODEL_BAR_COLOR, "Model"),
    ]:
        group = ax.bar(x + shift, power, 0.32, color=color, label=label)
        labels = ["100%" if value == 100 else f"{value:.2f}%" for value in power]
        ax.bar_label(group, labels=labels, padding=4, fontsize=10)
    ax.set_title(title, loc="left", pad=15, weight="bold")
    ax.set_ylabel(ylabel)
    ax.set_xticks(x, [f"{p:g} h" for p in PERIODS], weight="bold")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dbe4e9")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(length=0, pad=7)


def plot_comparison(ivy_strength, model_strength, ivy_retained, model_retained):
    """Draw the group comparison independently of the individual mouse traces."""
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
    bars(
        top,
        ivy_strength,
        model_strength,
        "A    Nonpregnant power relative to 24 h",
        "Power relative to 24 h (log₂ scale)",
    )
    # Each tick halves the reference power. This keeps the smallest bands visible.
    ticks = 100 / 2 ** np.arange(13)
    top.set_yscale("log", base=2)
    top.set_yticks(ticks, [f"{v:.3f}".rstrip("0").rstrip(".") + "%" for v in ticks])
    top.set_ylim(ticks[-1] / 2, 210)
    top.tick_params(axis="y", labelsize=8)
    bars(
        bottom,
        ivy_retained,
        model_retained,
        "B    Power retained in late pregnancy",
        "Power retained",
    )
    # Keep five equal intervals and leave room for the printed percentages.
    step = 5 * max(1, np.ceil(max(max(model_retained), max(ivy_retained)) / 25))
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


def plot_temperature_trace(hours, nonpregnant, pregnant, mouse_zip=None):
    """Compare one day for each group, then overlay just the two predictions."""
    # Hours are relative to the start of day 4. Day 6 occupies hours [48, 72).
    day_start = (COMPARISON_DAY - 1) * 24 - START_HOUR
    selected = (hours >= day_start) & (hours < day_start + 24)
    models = {"CTL": nonpregnant[selected], "PRE": pregnant[selected]}
    clock_start = thermal.hpg_model.START_CLOCK_H
    # A raw ZIP repeats the search. Otherwise verify the published pair against this run.
    if mouse_zip:
        matches = select_traces(mouse_zip, models, clock_start)
    else:
        matches = comparison_traces(models, clock_start)
    ink, muted = "#152638", "#425669"
    title = {"loc": "left", "fontsize": 15, "weight": "bold", "pad": 39, "color": ink}
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(17, 5.4))
    fig.subplots_adjust(left=0.052, right=0.98, top=0.78, bottom=0.24, wspace=0.15)
    x = hours[selected] - day_start
    axes[2].set_title("Model comparison", **title)
    for ax, group, name, color in [
        (axes[0], "CTL", "Nonpregnant", NONPREGNANT_COLOR),
        (axes[1], "PRE", "Late pregnancy", PREGNANT_COLOR),
    ]:
        observed, label, error = matches[group]
        ax.set_title(name, **title)
        ax.annotate(
            f"RMSE  {error:.3f} °C",
            xy=(1, 1),
            xycoords="axes fraction",
            xytext=(0, 39),
            textcoords="offset points",
            ha="right",
            fontsize=10.5,
            color=muted,
        )
        ax.plot(x, models[group], color=color, lw=2.1, zorder=3, label="Model")
        ax.plot(x, observed, color=IVY_COLOR, lw=1.05, label=label)
        axes[2].plot(x, models[group], color=color, lw=2.1, label=name)

    # All three panels share clock labels, activity shading and temperature limits.
    lower = min(35.55, min(record[0].min() for record in matches.values()) - 0.12)
    for ax in axes:
        for start, end, _ in thermal.ACTIVITY_BOUTS_ZT:
            ax.axvspan(start, end, color=ACTIVITY_SHADE, linewidth=0, zorder=-1)
        ticks = range(0, 25, 4)
        ax.set_xticks(ticks, [f"{(clock_start + h) % 24:02d}:00" for h in ticks])
        ax.set(xlim=(0, 24), ylim=(lower, 39.85), yticks=range(int(np.ceil(lower)), 40))
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#d7e1e6", lw=0.8)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#9cabb5")
        ax.tick_params(colors=muted, length=0, pad=7, labelsize=10.5)
        ax.legend(
            loc="lower left",
            bbox_to_anchor=(0, 1.04),
            borderaxespad=0,
            frameon=False,
            ncol=2,
            fontsize=10.5,
            labelcolor=ink,
            columnspacing=1.25,
            handlelength=1.9,
            handletextpad=0.6,
        )
    axes[0].set_ylabel("Core temperature (°C)", color=muted, labelpad=10, fontsize=11)
    fig.supxlabel(
        f"Model clock time on day {COMPARISON_DAY}", x=0.518, y=0.112, color=muted, fontsize=12
    )
    fig.text(
        0.518,
        0.038,
        "Lowest RMSE among seven mice per group, using all control days and pregnancy days 14–17.  "
        f"Both traces shifted {CLOCK_ADVANCE_H} h earlier.  Shading marks model activity from 12:00 to 17:00.",
        ha="center",
        fontsize=10.5,
        color=muted,
    )
    fig.savefig(HERE / "temperature_trace.pdf", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mouse-zip", type=Path, help="Repeat selection from the original CTL and PRE files"
    )
    parser.add_argument(
        "--trace-only", action="store_true", help="Redraw only the 24 h trace comparison"
    )
    args = parser.parse_args()
    # Simulate once so the trace and power plots use identical model trajectories.
    hours, nonpregnant, pregnant = model_temperatures()
    plot_temperature_trace(hours, nonpregnant, pregnant, args.mouse_zip)
    if args.trace_only:
        return
    ivy_control, ivy_pregnant = ivy_powers()
    model_control = rhythm_power(nonpregnant)
    model_pregnant = rhythm_power(pregnant)

    # Panel A divides the nonpregnant powers by the 24 h power.
    ivy_strength = 100 * ivy_control / ivy_control[0]
    model_strength = 100 * model_control / model_control[0]
    # Panel B divides pregnant by nonpregnant power at each period.
    ivy_retained = 100 * ivy_pregnant / ivy_control
    model_retained = 100 * model_pregnant / model_control

    plot_comparison(ivy_strength, model_strength, ivy_retained, model_retained)


if __name__ == "__main__":
    main()
