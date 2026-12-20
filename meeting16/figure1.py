"""Figure 1. Compare modeled E2 and LH with Licinio Subject 2 and compare E2 rhythms."""

import matplotlib.pyplot as plt
import numpy as np

from plot_utils import E2_COLOR, HERE, clock_axis, power_bars, read_csv

LICINIO_COLOR = "#606060"
LH_COLOR = "#b62932"


def main():
    hours, e2, lh, *_ = read_csv("baseline.csv")
    t, observed_e2, observed_lh = read_csv("licinio_7min.csv")
    periods, model_power, *_, observed_power = read_csv("fft_power.csv")
    # Close the observed day at the next 08:00.
    observed_hours = np.append(t, 24)
    observed_e2 = np.append(observed_e2, observed_e2[0])
    observed_lh = np.append(observed_lh, observed_lh[0])

    # Top panels share the clock but have separate hormone units and scales.
    fig = plt.figure(figsize=(12, 7), layout="constrained")
    grid = fig.add_gridspec(2, 2)
    e2_ax = fig.add_subplot(grid[0, 0])
    lh_ax = fig.add_subplot(grid[0, 1])
    power_ax = fig.add_subplot(grid[1, :])
    e2_ax.sharex(lh_ax)
    for ax, model, observed, color, units, location in [
        (e2_ax, e2, observed_e2, E2_COLOR, "E2 (pg/mL)", "upper right"),
        (lh_ax, lh, observed_lh, LH_COLOR, "LH (IU/L)", "upper left"),
    ]:
        ax.plot(hours, model, color=color, label="Model", lw=1.5)
        ax.plot(
            hours,
            np.interp(hours, observed_hours, observed),
            color=LICINIO_COLOR,
            label="Licinio et al.",
            lw=1.3,
        )
        clock_axis(ax)
        ax.set(xlabel="Clock time", ylabel=units, ylim=(0, 1.2 * max(model.max(), observed.max())))
        ax.legend(frameon=False, ncol=2, loc=location)

    # The repeated observation supplies the same duration as the model FFT.
    power_bars(
        power_ax,
        periods.astype(int),
        model_power,
        observed_power,
        "Model",
        "Licinio et al. (one day repeated)",
        LICINIO_COLOR,
    )
    power_ax.set_xlabel("Target period (h) with ±10% bands")
    power_ax.margins(y=0.15)
    titles = ("A. Estradiol", "B. Luteinizing Hormone", "C. Estradiol Rhythm Power (3-Day FFT)")
    for ax, title in zip((e2_ax, lh_ax, power_ax), titles):
        ax.set_title(title, loc="left", fontweight="bold")
        ax.spines[["top", "right"]].set_visible(False)

    fig.savefig(HERE / "figure1.pdf", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
