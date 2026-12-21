"""Figure 3. Compare baseline with two fixed doses of added estradiol."""

import matplotlib.pyplot as plt
import numpy as np

from MODEL import ADDED_E2_DOSES
from plotting import E2_COLOR, HERE, clock_axis, power_bars, read_csv

ADDED_COLOR = "#d88732"


def main():
    """Plot total E2 on the left and ovarian E2 rhythm power on the right."""
    hours, baseline, *_ = read_csv("baseline.csv")
    added_hours, *added = read_csv("added_e2.csv")
    if not np.array_equal(hours, added_hours):
        raise ValueError("Baseline and added E2 must share the same clock.")

    # Show long periods first and skip the last column, which holds the Licinio data.
    periods, baseline_power, *added_power, _ = read_csv("fft_power.csv")[:, ::-1]
    fig, axes = plt.subplots(2, 2, figsize=(14, 7.2), sharex="col", layout="constrained")

    # Each row compares a single dose with the same baseline.
    for i, (trace_ax, power_ax) in enumerate(axes):
        dose = ADDED_E2_DOSES[i]
        trace_ax.plot(hours, baseline, color=E2_COLOR, label="Baseline model", lw=1.5)
        trace_ax.plot(hours, added[i], color=ADDED_COLOR, label="added E2 + ovarian E2", lw=1.3)
        clock_axis(trace_ax)
        trace_ax.set(ylabel="E2 (pg/mL)", ylim=(0, 1.2 * max(baseline.max(), added[i].max())))
        trace_ax.legend(frameon=False, ncol=2, loc="upper right")

        power_bars(
            power_ax,
            periods.astype(int),
            baseline_power,
            added_power[i],
            "Baseline model",
            f"+{dose} pg/mL added E2",
            ADDED_COLOR,
        )
        # The high dose nearly suppresses ovarian production. Scale each log axis separately.
        log_power = np.log10([baseline_power, added_power[i]])
        low, high = log_power.min(), log_power.max()
        span = max(high - low, 1.0)
        power_ax.set_ylim(10 ** (low - 0.08 * span), 10 ** (high + 0.24 * span))
        letter = "AB"[i]
        trace_ax.set_title(f"{letter}. Added E2 (+{dose} pg/mL)", loc="left", fontweight="bold")
        power_ax.set_title("Ovarian Estradiol 3-Day FFT", loc="left", fontweight="bold")

    axes[1, 0].set_xlabel("Clock time")
    axes[1, 1].set_xlabel("Target period (h) with ±10% bands")
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)

    fig.savefig(HERE / "figure3.pdf", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
