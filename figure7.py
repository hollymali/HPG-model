"""Figure 7. Compare baseline and menopause at different E2 heat half-saturations."""
# plt draws the figure. np creates sampling times and estimates temperatures between model
# points.
import matplotlib.pyplot as plt
import numpy as np

# Use hpg as a short name for the hormone model. This figure runs the simulations
# directly.
import MODEL as hpg
# Import the activity schedule and the function that turns an E2 series into temperatures.
from TEMPERATURE_MODEL import ACTIVITY_BOUTS_ZT, simulate_temperature
# Reuse the figure colors, output folder and baseline sensitivity exponent.
from plotting import ACTIVITY_SHADE, HERE, LH_DEFAULT, NONPREGNANT_COLOR


# main builds both panels and writes them to a single PDF.
def main():
    # Make one row of two plots. axes[0] is the left plot, axes[1] the right. sharey makes
    # their temperature scales match.
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(12, 5.3))
    # Reserve room above for the legends and below for the clock labels. wspace sets the
    # gap between plots.
    fig.subplots_adjust(left=.078, right=.976, top=.80, bottom=.16, wspace=.12)
    # arange gives the integers 0 through 287. Divide by 12 readings per hour for a
    # five-minute spacing, ending at 23 hours and 55 minutes.
    hours = np.arange(24 * 12) / 12
    # Sample every five minutes starting at 08:00 on day 6 after warmup.
    # Skip the warmup and five complete days to reach the beginning of day 6.
    start = hpg.WARMUP_H + 5 * 24
    # Mark every four hours from 0 through 24. range stops before 25.
    ticks = range(0, 25, 4)
    # Make a label for each mark. % 24 wraps the clock at midnight and :02d adds a leading
    # zero when needed. At elapsed hour 16 we get 00:00.
    labels = [f"{(hpg.START_CLOCK_H + h) % 24:02d}:00" for h in ticks]
    # Assign a darker color for headings and a lighter one for the tick labels.
    ink, muted = "#152638", "#425669"

    # Each tuple supplies the plot, heading, ovarian sensitivity exponent and a list of
    # (K, color) pairs. The baseline gets one curve and menopause gets two.
    for ax, title, exponent, curves in [
        (axes[0], "Baseline", LH_DEFAULT, [(14, NONPREGNANT_COLOR)]),
        (axes[1], "Menopause", hpg.MENOPAUSE_LH_EXPONENT,
         [(14, "#7542a8"), (28, "#c45511")]),
    ]:
        # Reuse the same ovarian E2 trace for both heat half-saturations in the menopause panel.
        # Run six days after warmup with this panel's exponent. This changes how strongly
        # LH affects ovarian sensitivity.
        model = hpg.simulate_endocrine(output_h=6 * 24, inhibition_exponent=exponent)
        # Read the full time array, including warmup, from the returned dictionary.
        time = model["time_h"]
        # Unpack each pair. K (called half here) is the E2 concentration giving half the
        # maximum E2 heat contribution.
        for half, color in curves:
            # Run the temperature model with this K and the panel's ovarian E2 history.
            # Changing K here leaves the hormone simulation untouched.
            temp = simulate_temperature(time, model["E2"], half_saturation=half)
            # Add start to request day 6 in the full simulation. interp finds temperatures
            # at those times using the nearest surrounding model points.
            day = np.interp(start + hours, time, temp)
            # Plot against hours within the day. lw sets line thickness. The f-string
            # inserts the current K into the legend.
            ax.plot(hours, day, lw=2, color=color, label=f"K = {half} pg/mL")
        # Take the start and end of each activity interval. _ holds the intensity, which
        # this shading does not use.
        for begin, end, _ in ACTIVITY_BOUTS_ZT:
            # Draw a yellow strip behind the curves, with no outline. Times are hours
            # since 08:00.
            ax.axvspan(begin, end, color=ACTIVITY_SHADE, lw=0, zorder=-1)
        # Put a bold heading on the left and leave space for the legend.
        ax.set_title(title, loc="left", fontsize=15, weight="bold", pad=33, color=ink)
        # Anchor the legend just above the plot with room for two entries side by side.
        ax.legend(loc="lower left", bbox_to_anchor=(0, 1.012), borderaxespad=0,
                  borderpad=0, frameon=False, ncol=2, fontsize=10.5, labelcolor=ink)
        # Pair each numeric tick position with its clock label.
        ax.set_xticks(ticks, labels)
        # Show the entire day, including the final 08:00 tick.
        ax.set_xlim(0, 24)
        # Add vertical space equal to 9% of the data range on either side.
        ax.margins(y=.09)
        # Draw light horizontal guides at the temperature ticks.
        ax.grid(axis="y", color="#d7e1e6", lw=.8)
        # Hide three plot borders and lighten the remaining bottom edge.
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#9cabb5")
        # Hide tick marks while leaving a gap between the tick labels and the plot.
        ax.tick_params(colors=muted, length=0, pad=7)
    # Put a single temperature label on the left of the shared scale.
    axes[0].set_ylabel("Core Temperature (°C)", fontsize=11, labelpad=10)
    # Center a time label below both panels.
    fig.supxlabel("Clock Time", y=.033, fontsize=12)
    # Save the PDF in the script's directory. metadata sets the document title a PDF
    # reader can display.
    fig.savefig(HERE / "figure7.pdf", metadata={"Title":"Figure 7 | Baseline and Menopause"})
    # Release the finished figure from memory.
    plt.close(fig)


# Run main for a direct launch. An import alone skips the simulations.
if __name__ == "__main__":
    main()
