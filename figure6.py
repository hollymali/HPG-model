"""Figure 6. Compare fixed mouse recordings with the two model day 6 traces."""

# csv reads rows of comma-separated text from the original recordings.
import csv

# plt creates the plots and np provides numeric arrays and math functions.
import matplotlib.pyplot as plt
import numpy as np

# Use thermal as a short name for the module that defines the activity schedule.
import TEMPERATURE_MODEL as thermal
# Import the color choices, script folder, time-axis helper and table reader from
# plotting.py.
from plotting import (
    ACTIVITY_SHADE,
    HERE,
    IVY_COLOR,
    NONPREGNANT_COLOR,
    PREGNANT_COLOR,
    clock_axis,
    read_named_csv,
)

# There are 12 five-minute readings per hour, giving 288 in a day.
SAMPLES_PER_DAY = 24 * 12  # Five-minute readings.


# filename selects the mouse. start_day is the day number in that mouse's recording.
def mouse_day(filename, start_day):
    """Read one 24-hour recording from 15:00, aligned to 08:00 on the model clock."""
    # Start with an empty list. Each temperature we keep will add one entry.
    values = []
    # Join the folder names and filename with /. "with" closes the file for us. utf-8-sig
    # handles an optional text marker at the start of the header.
    with (HERE / "data" / filename).open(encoding="utf-8-sig", newline="") as file:
        # DictReader uses the column headings as keys so we can ask for row["days"] by
        # name.
        rows = csv.DictReader(file)

        # Start at 15:00, seven hours after the model's 08:00 start.
        # Keep only the temperature so values[0] is the 15:00 reading.
        # Read one row at a time, moving forward through the file.
        for row in rows:
            # Convert the day text to an integer. Both the day and the last part of the
            # timestamp must match. endswith lets us check the time without needing the
            # date prefix.
            if int(row["days"]) == start_day and row["Timestamp"].endswith("15:00:00"):
                # Convert the temperature from text to a decimal number and save it as our
                # first reading.
                values.append(float(row["data"]))
                # break leaves this loop as soon as the start is found. It leaves the file
                # open at the next row.
                break

        # The same CSV reader resumes at 15:05. Collect the remaining 287
        # five-minute readings through 14:55 the next day.
        for row in rows:
            # Add each successive temperature to the same list.
            values.append(float(row["data"]))
            # len counts saved readings, including the first one. Stop as soon as we have
            # a full day's worth.
            if len(values) == SAMPLES_PER_DAY:
                break

    # != means "is different from". This catches both a missing start and a recording that
    # ends too soon.
    if len(values) != SAMPLES_PER_DAY:
        # Insert the filename into the error message so the incomplete recording is easy
        # to identify.
        raise ValueError(f"Expected a full day of five-minute samples from {filename}")
    # Return the readings as a NumPy array, which lets us find the minimum later.
    return np.array(values)


# main loads the model and mouse data, draws the comparison and saves the result.
def main():
    # Load all saved model days as a table with named columns.
    model = read_named_csv("model_temperature.csv")
    # The inner comparison makes one True/False value per row. The outer brackets keep
    # only True rows, replacing the local table with day 6.
    model = model[model["model_day"] == 6]
    # Both traces use hours since 08:00 on model day 6, in five-minute steps.
    x = model["time_h_from_0800"]

    # These two fixed examples are independent of the group means in Figure 5.
    # Start the control recording on day 2 and the pregnancy recording on day 14. Each
    # 24-hour window crosses into the next day.
    control = mouse_day("CTL_CIR12.csv", 2)
    pregnant = mouse_day("PRE_CIR15.csv", 14)

    # Assign two text colors in order, one for headings and one for secondary labels.
    ink, muted = "#152638", "#425669"
    # A dictionary stores the common title settings as pairs of names and values.
    title = {"loc": "left", "fontsize": 15, "weight": "bold", "pad": 39, "color": ink}
    # Create three side-by-side plots. sharey=True keeps the same temperature scale on all
    # three.
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(17, 5.4))
    # Set the page margins and the horizontal gap between panels.
    fig.subplots_adjust(left=0.052, right=0.98, top=0.78, bottom=0.18, wspace=0.15)

    # Python counts from zero, so axes[2] is the third panel. **title passes each
    # dictionary entry as a named setting such as fontsize=15.
    axes[2].set_title("Model Comparison", **title)

    # This function lives inside main, so it can use x, axes and title from the
    # surrounding code. Each call draws one condition in two places.
    def plot_pair(ax, name, prediction, observed, color, label):
        """Show each model with its mouse trace and again in the overlay."""
        # Set the heading of the current condition's plot using the shared style.
        ax.set_title(name, **title)
        # Draw the predicted temperatures. lw controls thickness and zorder=3 keeps the
        # model line above the recording.
        ax.plot(x, prediction, color=color, lw=2.1, zorder=3, label="Model")
        # Pair each mouse temperature with the model time at the same index.
        # This displays 15:00 at 08:00 and 15:05 at 08:05, shifting the trace
        # seven hours earlier without changing the original timestamps.
        # Use a thinner gray line and the mouse identifier for its legend entry.
        ax.plot(x, observed, color=IVY_COLOR, lw=1.05, label=label)
        # Each call adds one model trace to the comparison panel.
        axes[2].plot(x, prediction, color=color, lw=2.1, label=name)

    # The first call uses the left plot, the nonpregnant model column and the control
    # recording.
    plot_pair(
        axes[0],
        "Nonpregnant",
        model["nonpregnant_c"],
        control,
        NONPREGNANT_COLOR,
        "CIR12  ·  days 2–3",
    )
    # The second call uses the middle plot, the pregnancy model column and the pregnant
    # mouse recording.
    plot_pair(
        axes[1],
        "Late Pregnancy",
        model["pregnant_c"],
        pregnant,
        PREGNANT_COLOR,
        "CIR15  ·  days 14–15",
    )

    # All three panels share clock labels, activity shading and temperature limits.
    # Find the lower recorded minimum and subtract 0.12 °C. Use that value if it is below
    # 35.55, otherwise keep 35.55 as the lower limit.
    lower = min(35.55, min(control.min(), pregnant.min()) - 0.12)
    # Repeat the formatting inside this loop for each panel.
    for ax in axes:
        # Use the human clock for both nighttime (23:00–07:00) and activity (12:00–17:00).
        clock_axis(ax)
        # Unpack the start and end of each scheduled bout. _ holds the intensity because
        # only timing matters for shading.
        for start, end, _ in thermal.ACTIVITY_BOUTS_ZT:
            # Draw a pale band behind the curves. The limits are elapsed hours, so 4 to 9
            # means noon to 17:00.
            ax.axvspan(start, end, color=ACTIVITY_SHADE, linewidth=0, zorder=-1)
        # ceil rounds up to the first whole degree in view. range stops before 40, making
        # 39 the last tick.
        ax.set(ylim=(lower, 39.85), yticks=range(int(np.ceil(lower)), 40))
        # Keep the horizontal temperature guides behind the data.
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#d7e1e6", lw=0.8)
        # Hide three borders and give the remaining bottom edge a lighter color.
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#9cabb5")
        # Keep tick text while hiding tick marks and adding space around the labels.
        ax.tick_params(colors=muted, length=0, pad=7, labelsize=10.5)
        # Place a two-column legend just above the plot. The anchor uses fractions of the
        # plot width and height, so y = 1.04 is slightly above the top.
        ax.legend(
            loc="lower left",
            bbox_to_anchor=(0, 1.04),
            borderaxespad=0,
            frameon=False,
            ncol=2,
            fontsize=10.5,
            labelcolor=ink,
            # Set the gaps between entries, the line sample length and the space between
            # each sample and its label.
            columnspacing=1.25,
            handlelength=1.9,
            handletextpad=0.6,
        )
    # Label the shared temperature scale once at the left.
    axes[0].set_ylabel("Core Temperature (°C)", color=muted, labelpad=10, fontsize=11)
    # Put a common time label below the entire row.
    fig.supxlabel("Clock Time", x=0.518, y=0.035, color=muted, fontsize=12)
    # Save the PDF beside this script and release the figure from memory.
    fig.savefig(HERE / "figure6.pdf", dpi=180)
    plt.close(fig)


# Run main only when Python launches this file directly.
if __name__ == "__main__":
    main()
