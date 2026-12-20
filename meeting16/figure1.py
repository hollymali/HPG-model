"""Figure 1. Compare modeled E2 and LH with Licinio Subject 2 and compare E2 rhythms."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from rhythm_fft import PERIODS, SAMPLE_MINUTES, band_power, fft_power
from trace_plots import E2_COLOR, FFT_DAYS, clock_axis, day_and_samples, power_bars

HERE = Path(__file__).resolve().parent
LICINIO_COLOR = "#606060"
LH_COLOR = "#b62932"


def licinio_traces():
    """Repeat the archived 24 h observation at exact day boundaries."""
    # Only measured data come from the input file. MODEL computes both simulated curves.
    data = json.loads((HERE / "licinio.json").read_text(encoding="utf-8"))
    hours = np.array(data["time_h_from_0800"])
    e2 = np.array(data["estradiol_pg_mL"])
    lh = np.array(data["lh_IU_L"])

    # Seven minutes does not divide a day evenly. Start each repeat at 08:00
    # and add one final point so interpolation covers the last interval.
    repeated = np.concatenate([hours + 24 * day for day in range(FFT_DAYS)])
    return (
        np.append(repeated, FFT_DAYS * 24),
        np.append(np.tile(e2, FFT_DAYS), e2[0]),
        np.append(np.tile(lh, FFT_DAYS), lh[0]),
    )


def main():
    # Use the first post-warmup day for the traces and all three days for power.
    hours, e2, lh, samples = day_and_samples()
    observed_hours, observed_e2, observed_lh = licinio_traces()
    sample_hours = np.arange(len(samples)) * SAMPLE_MINUTES / 60
    observed_samples = np.interp(sample_hours, observed_hours, observed_e2)
    periods, power = fft_power([samples, observed_samples])
    model_power, observed_power = band_power(periods, power)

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
        PERIODS,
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
