"""Figure 3. Compare baseline with two fixed doses of added estradiol."""

from pathlib import Path
from shutil import copyfile

import matplotlib.pyplot as plt
import numpy as np

from rhythm_fft import PERIODS, band_power, fft_power
from trace_plots import E2_COLOR, clock_axis, day_and_samples, power_bars

HERE = Path(__file__).resolve().parent
DOSES = np.array([0, 30, 100])  # pg/mL, with the untreated case first.
ADDED_COLOR = "#d88732"


def create_figure():
    """Plot total E2 on the left and ovarian E2 rhythm power on the right."""
    # Only one parameter changes across the three simulations.
    runs = [day_and_samples(added_e2=float(dose)) for dose in DOSES]
    hours = runs[0][0]
    ovarian = np.stack([run[1] for run in runs])
    samples = np.stack([run[3] for run in runs])
    total = ovarian + DOSES[:, None]

    # Keep ovarian E2 alone for the FFT. Figure 3 orders periods from long to short.
    periods, power = fft_power(samples)
    powers = band_power(periods, power)[:, ::-1]
    fig, axes = plt.subplots(2, 2, figsize=(14, 7.2), sharex="col", layout="constrained")

    # Each row compares a single dose with the same baseline.
    for i, (trace_ax, power_ax) in enumerate(axes, start=1):
        dose = DOSES[i]
        trace_ax.plot(hours, total[0], color=E2_COLOR, label="Baseline model", lw=1.5)
        trace_ax.plot(hours, total[i], color=ADDED_COLOR, label="added E2 + ovarian E2", lw=1.3)
        clock_axis(trace_ax)
        trace_ax.set(ylabel="E2 (pg/mL)", ylim=(0, 1.2 * max(total[0].max(), total[i].max())))
        trace_ax.legend(frameon=False, ncol=2, loc="upper right")

        power_bars(
            power_ax,
            PERIODS[::-1],
            powers[0],
            powers[i],
            "Baseline model",
            f"+{dose} pg/mL added E2",
            ADDED_COLOR,
        )
        # The high dose nearly suppresses ovarian production. Scale each log axis separately.
        log_power = np.log10(powers[[0, i]])
        low, high = log_power.min(), log_power.max()
        span = max(high - low, 1.0)
        power_ax.set_ylim(10 ** (low - 0.08 * span), 10 ** (high + 0.24 * span))
        letter = "AB"[i - 1]
        trace_ax.set_title(f"{letter}. Added E2 (+{dose} pg/mL)", loc="left", fontweight="bold")
        power_ax.set_title("Ovarian Estradiol 3-Day FFT", loc="left", fontweight="bold")
        print(
            f"Added E2 {dose:3d} pg/mL, mean ovarian E2 {samples[i].mean():.2f} pg/mL, "
            f"log10 FFT band powers {np.round(np.log10(powers[i]), 2)}"
        )

    axes[1, 0].set_xlabel("Clock time")
    axes[1, 1].set_xlabel("Target period (h) with ±10% bands")
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)

    # Both filenames in the repository refer to the same plot.
    out = HERE / "added_e2_30_100.pdf"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    copyfile(out, HERE / "figure3.pdf")
    print(f"Baseline mean {samples[0].mean():.2f} pg/mL")
    return out


def main():
    print(create_figure())


if __name__ == "__main__":
    main()
