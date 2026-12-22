"""Figure 7. Test E2 heat half-saturation in the menopause simulation only."""
import matplotlib.pyplot as plt
import numpy as np

import MODEL as hpg
from TEMPERATURE_MODEL import ACTIVITY_BOUTS_ZT, simulate_temperature, E2_HEAT_HILL_COEFFICIENT
from plotting import ACTIVITY_SHADE, HERE, LH_DEFAULT, NONPREGNANT_COLOR


def main():
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(12, 5.3))
    fig.subplots_adjust(left=.078, right=.976, top=.73, bottom=.215, wspace=.12)
    hours = np.arange(24 * 12) / 12
    # Sample every five minutes starting at 08:00 on day 6 after warmup.
    start = hpg.WARMUP_H + 5 * 24
    ticks = range(0, 25, 4)
    labels = [f"{(hpg.START_CLOCK_H + h) % 24:02d}:00" for h in ticks]
    ink, muted = "#152638", "#425669"

    for ax, title, exponent, curves in [
        (axes[0], "A) Baseline", LH_DEFAULT, [(14, NONPREGNANT_COLOR)]),
        (axes[1], "B) Menopause simulation", hpg.MENOPAUSE_LH_EXPONENT,
         [(14, "#7542a8"), (28, "#c45511")]),
    ]:
        # Reuse the same ovarian E2 trace for both heat half-saturations in panel B.
        model = hpg.simulate_endocrine(output_h=6 * 24, inhibition_exponent=exponent)
        time = model["time_h"]
        for half, color in curves:
            temp = simulate_temperature(time, model["E2"], half_saturation=half)
            day = np.interp(start + hours, time, temp)
            ax.plot(hours, day, lw=2, color=color, label=f"{half} pg/mL")
        for begin, end, _ in ACTIVITY_BOUTS_ZT:
            ax.axvspan(begin, end, color=ACTIVITY_SHADE, lw=0, zorder=-1)
        ax.set_title(title, loc="left", fontsize=15, weight="bold", pad=54, color=ink)
        ax.text(0, 1.132, f"Steepness of ovarian sensitivity to LH = {exponent:g}",
                transform=ax.transAxes, color=muted, fontsize=11)
        ax.legend(loc="lower left", bbox_to_anchor=(0, 1.012), borderaxespad=0,
                  borderpad=0, frameon=False, ncol=2, fontsize=10.5, labelcolor=ink)
        ax.set_xticks(ticks, labels)
        ax.set_xlim(0, 24)
        ax.margins(y=.09)
        ax.grid(axis="y", color="#d7e1e6", lw=.8)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#9cabb5")
        ax.tick_params(colors=muted, length=0, pad=7)
    axes[0].set_ylabel("Core temperature (°C)", fontsize=11, labelpad=10)
    fig.supxlabel("Model clock time on day 6", y=.094, fontsize=12)
    fig.text(.52, .033, f"Line labels give the E2 half-saturation for heat production.    Hill exponent = {E2_HEAT_HILL_COEFFICIENT:g}.    Shading marks activity from 12:00 to 17:00.",
             ha="center", color=muted, fontsize=10)
    fig.savefig(HERE / "figure7.pdf", metadata={"Title":"Figure 7 | E2 heat half-saturation in the menopause simulation"})
    plt.close(fig)


if __name__ == "__main__":
    main()
