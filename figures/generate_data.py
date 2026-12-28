"""Generate the hormone and temperature CSVs for Figures 1–6."""

# csv writes tables as text with commas between fields.
import csv
# Path builds file locations using the correct separators for this computer.
from pathlib import Path

# np is short for NumPy, which does math on whole arrays of values.
import numpy as np
# delayed describes one job. Parallel distributes those jobs across CPU workers.
from joblib import Parallel, delayed
# imread turns the pixels in a saved image into an array of numbers.
from matplotlib.image import imread

# Use thermal as a shorter name for the temperature model file.
import TEMPERATURE_MODEL as thermal
# Import the doses, clock settings, time step and simulation function by name. Parentheses
# let the list span several lines.
from MODEL import (
    ADDED_E2_DOSES,
    MENOPAUSE_LH_EXPONENT,
    SLEEP_END_CLOCK_H,
    SLEEP_START_CLOCK_H,
    START_CLOCK_H,
    STEP_H,
    WARMUP_H,
    simulate_endocrine,
)
# Bring in the target periods, sample spacing and two stages of frequency analysis.
from rhythm_fft import PERIODS, SAMPLE_MINUTES, band_power, fft_power

# The first .parent gives the figures/ folder containing this script. The second
# goes up to the project folder, where / joins the path to the data/ folder.
DATA = Path(__file__).resolve().parent.parent / "data"
# arange(start, stop, step) gives 0, 7, 14, ... minutes and stops before minute 1440.
LICINIO_MINUTES = np.arange(0, 24 * 60, 7)  # Observations start at 08:00.
# Show the first day of each trace and use all three days for its spectrum.
TRACE_DAYS = 3
# Convert minutes to hours and divide by hours per simulation step. At the default step we
# keep every 280th point for frequency analysis.
FFT_STRIDE = round(SAMPLE_MINUTES / 60 / STEP_H)
# Count the steps to skip before analyzing the settled model.
WARMUP_STEPS = round(WARMUP_H / STEP_H)
# Save a reusable slice. Python excludes the stop index, so +1 includes the reading
# exactly 24 hours after the starting point.
FIRST_DAY = slice(WARMUP_STEPS, WARMUP_STEPS + round(24 / STEP_H) + 1)

# Figures 2 and 4 share a 42-day analysis window and the same steepness grid.
SWEEP_DAYS = 42
# Multiply days by hours per day and divide by hours per step.
SWEEP_STEPS = round(SWEEP_DAYS * 24 / STEP_H)
# linspace includes both ends. These 81 choices run from 1 to 5 in steps of 0.05. Round to
# two decimals for consistent comparisons with baseline.
STEEPNESS = np.linspace(1, 5, 81).round(2)
# Test 501 minimum values of the daily SCN signal, spaced 0.1 apart.
MINIMA = np.linspace(0, 50, 501)
# Test 101 sleep factors, spaced 0.01 apart.
MULTIPLIERS = np.linspace(1, 2, 101)
# This list comprehension makes one column name per period. The f before the quotes
# inserts the current value into the text, giving power_1h, power_2h and so on.
BANDS = [f"power_{period}h" for period in PERIODS]

# Figures 5 and 6 use model days 4–6 and the periods in Table S1.
# Keep 24 hours first because it will be the denominator for relative strength.
TEMP_PERIODS = np.array([24, 12, 8, 6, 4])
# Day 4 starts after three complete days. The next 72 hours cover days 4, 5 and 6.
TEMP_FIRST_DAY = 4
TEMP_WINDOW_H = 72
TEMP_SAMPLES_PER_HOUR = 12  # One temperature every five minutes.


# The panel is a rectangular part of the image. top and left tell us where that rectangle
# begins in the original. x_start and x_end mark the full day's horizontal scale.
def sample_trace(panel, top, left, x_start, x_end):
    """Find each column's darkness-weighted center and sample every seven minutes."""
    # Darker pixels have lower values. Subtract from 0.5 and replace negative answers with
    # zero so the light background contributes no weight.
    weights = np.maximum(0.5 - panel, 0)
    # any(axis=0) looks down each column for at least one nonzero weight. all() requires
    # every column to pass. The word "not" catches a missing column.
    if not weights.any(axis=0).all():
        # Stop before attempting a weighted average with no usable pixels.
        raise ValueError("Missing trace pixels. Check the image and crop.")

    # shape[0] counts rows. Adding top converts row numbers inside the crop to rows in the
    # original image.
    pixel_rows = top + np.arange(panel.shape[0])
    # .T swaps rows and columns so the loop takes one vertical strip at a time. Give
    # darker pixels more influence when estimating the center of the line.
    centers = [np.average(pixel_rows, weights=column) for column in weights.T]
    # shape[1] counts columns. Add left to recover their original horizontal coordinates.
    columns = left + np.arange(panel.shape[1])
    # Convert all observation times from minutes to hours since 08:00.
    hours = LICINIO_MINUTES / 60
    # At hour 12 we are halfway across the day, so use the midpoint between the two x
    # limits. The same formula works at every other hour.
    sample_x = x_start + (x_end - x_start) * hours / 24
    # interp estimates the row between neighboring column centers. Outside the available
    # columns it uses the nearest end value.
    return np.interp(sample_x, columns, centers)


def digitize_lh(image):
    """Read the middle panel, where rows 513 and 353 mark 0 and 7 IU/L."""
    # A 2D slice is [rows, columns]. Keep rows 364 through 511 and columns 115 through
    # 350, excluding the stop numbers.
    panel = image[364:512, 115:351]
    # Use the crop location and the horizontal calibration to find one LH pixel row per
    # sample.
    rows = sample_trace(panel, top=364, left=115, x_start=114, x_end=350)
    # Image row numbers increase downward. Subtract from the zero line, then multiply by
    # the number of IU/L represented by one pixel.
    return (513 - rows) * 7 / (513 - 353)


def digitize_e2(image):
    """Read the bottom panel, where rows 745.5 and 579 mark 0 and 60 pg/mL."""
    # Crop the E2 curve separately because it sits below the LH curve.
    panel = image[592:743, 116:353]
    # Use this panel's own horizontal calibration with the same sampling times.
    rows = sample_trace(panel, top=592, left=116, x_start=114.25, x_end=351.25)
    # Convert upward distance from the E2 zero line to pg/mL using the 60 pg/mL mark.
    return (745.5 - rows) * 60 / (745.5 - 579)


def digitize_licinio():
    """Read both hormones from the same Subject 2 image."""
    # Each colon means "take all" for rows and columns. The final 0 selects the first
    # color channel as our brightness measurement.
    image = imread(DATA / "Licinio_E2_LH.png")[:, :, 0]
    # shape lists height first, then width. != tests whether this is a different size.
    if image.shape != (799, 441):
        # Stop if resizing would make the pixel coordinates above unreliable.
        raise ValueError("Calibration requires the original 441 × 799 image")
    # Express the sampling times in the same units as the model output.
    hours = LICINIO_MINUTES / 60
    # The commas return three arrays in order. Round each to eight decimal places for the
    # CSV.
    return hours.round(8), digitize_e2(image).round(8), digitize_lh(image).round(8)


def simulate_traces():
    """Run three days for the E2 spectra and one day for the menopause traces."""
    # Run the reference model for three days after warmup.
    baseline = simulate_endocrine(output_h=24 * TRACE_DAYS)
    # The expression inside [] runs once for each dose. Save the two resulting
    # dictionaries in a list in dose order.
    added = [simulate_endocrine(output_h=24 * TRACE_DAYS, added_e2=dose) for dose in ADDED_E2_DOSES]
    # For the one-day comparison, override only the exponent controlling sensitivity to
    # LH.
    comparison = simulate_endocrine(output_h=24, inhibition_exponent=MENOPAUSE_LH_EXPONENT)
    # Return the three sets of runs together so the caller can give each a name.
    return baseline, added, comparison


def rhythm_power(samples):
    """Sum FFT power around each target period for one or more E2 traces."""
    # Unpack the FFT result into the cycle lengths and the power at each length.
    periods, power = fft_power(samples)
    # Combine nearby lengths into one power measurement for each target period.
    return band_power(periods, power)


def trace_power(baseline, added, licinio):
    """Compare ovarian E2 with one observed day repeated at exact 24-hour boundaries."""
    # *added expands the list into individual runs. For each run, select ovarian E2 from
    # the end of warmup up to (but excluding) the last point, taking every FFT_STRIDE
    # steps.
    samples = [model["E2"][WARMUP_STEPS:-1:FFT_STRIDE] for model in [baseline, *added]]
    # Unpack the observed time, E2 and LH arrays. The name _ signals we will leave LH
    # unused here.
    hours, e2, _ = licinio
    # len(samples[0]) counts readings in the first model trace. Turn the indices into
    # evenly spaced times in hours.
    sample_hours = np.arange(len(samples[0])) * SAMPLE_MINUTES / 60
    # % 24 replays the observed day. Close the curve with the first E2 value at hour 24 so
    # times just before the boundary can be interpolated too.
    observed = np.interp(sample_hours % 24, np.append(hours, 24), np.append(e2, e2[0]))
    # Expand the simulated series and add the repeated observation as the final series.
    # Analyze them together in this order.
    return rhythm_power([*samples, observed])


def nighttime_excursions(e2):
    """Measure each nighttime E2 peak above the higher of its two neighboring troughs."""
    # On a plateau the first point is the extremum. Endpoints have only one neighbor.
    # [1:-1] excludes the first and last entries. This leaves a left and a right neighbor
    # for every candidate.
    middle = e2[1:-1]
    # Compare each candidate with its left neighbor ([:-2]) and right neighbor ([2:]). &
    # requires both tests. flatnonzero finds matching positions. Add 1 to undo the offset
    # of middle.
    peaks = np.flatnonzero((middle > e2[:-2]) & (middle >= e2[2:])) + 1
    # Reverse both comparisons for low points. The strict comparison on the left picks the
    # first point of a flat trough.
    troughs = np.flatnonzero((middle < e2[:-2]) & (middle <= e2[2:])) + 1

    # Use integer steps so 23:00 is included and 07:00 is excluded exactly.
    # Add the skipped warmup back to the indices to recover time since simulation start.
    peak_steps = peaks + WARMUP_STEPS
    # Count how many 1.5-second steps fit in one day.
    steps_per_day = round(24 / STEP_H)
    # Add the 08:00 start offset and take the remainder after whole days to get steps
    # since midnight.
    clock_steps = (peak_steps + round(START_CLOCK_H / STEP_H)) % steps_per_day
    # | joins two tests. A peak qualifies from 23:00 onward or before 07:00.
    asleep = (clock_steps >= round(SLEEP_START_CLOCK_H / STEP_H)) | (
        clock_steps < round(SLEEP_END_CLOCK_H / STEP_H)
    )
    # Exclude peaks from the extra day kept for finding troughs.
    in_window = peaks < SWEEP_STEPS
    # Keep only indices where both the sleep test and the time-window test are True.
    peaks = peaks[asleep & in_window]

    # A neighboring trough can fall outside the sleep window.
    # searchsorted gives the insertion position of each peak in the sorted trough list.
    # This points to the next trough, and one slot earlier gives the previous trough.
    right = np.searchsorted(troughs, peaks)
    # Position zero has no left neighbor. A position equal to the list length has no right
    # neighbor.
    paired = (right > 0) & (right < len(troughs))
    # Apply the same filter to both arrays so each peak stays paired with its trough
    # positions.
    peaks, right = peaks[paired], right[paired]
    # First look up the preceding trough's time index, then use it to read E2.
    left_trough = e2[troughs[right - 1]]
    # Repeat for the following trough.
    right_trough = e2[troughs[right]]
    # Compare the two lows for each peak separately. For a peak of 20 with lows of 8 and
    # 12, the excursion is 20 - 12 = 8 pg/mL.
    return e2[peaks] - np.maximum(left_trough, right_trough)


# One cell of the heatmap corresponds to one pair of exponents. Here lh is a steepness
# setting, not a hormone concentration.
def cell_statistics(amplitude, lh):
    """Calculate six FFT bands and one median from a single full-resolution E2 trace."""
    # Keep a 43rd day to locate the trough after the final eligible peak.
    # Run the model for this pair. Ask for only the E2 history to save memory.
    e2 = simulate_endocrine(
        output_h=(SWEEP_DAYS + 1) * 24,
        e2_only=True,
        # Set the ovarian response exponent and the GnRH pulse size exponent
        # independently.
        inhibition_exponent=lh,
        n_amplitude_exponent=amplitude,
    )
    # [start:] keeps every point from start onward, including the extra day.
    e2 = e2[WARMUP_STEPS:]

    # Figure 2 uses seven-minute samples. Figure 4 keeps every solver step.
    # [:stop:step] starts at the first kept time and takes evenly spaced readings for 42
    # days.
    samples = e2[:SWEEP_STEPS:FFT_STRIDE]
    # Calculate the six rhythm powers from those spaced readings.
    powers = rhythm_power(samples)
    # Use the original closely spaced readings to find the middle value of the nighttime
    # excursions.
    median = np.median(nighttime_excursions(e2))
    # Reject missing or infinite results and any amplitude that is zero or negative.
    if not np.isfinite(median) or median <= 0:
        # Show both parameter names and their values in the error so the failing cell is
        # identifiable.
        raise ValueError(f"Invalid nighttime amplitude at {amplitude=}, {lh=}")
    # Give the caller the six powers and the one amplitude statistic as a pair.
    return powers, median


def sweep_power(parameter, value):
    """Vary one SCN or sleep setting and keep the six power values."""
    # for_fft asks the model to return just the evenly spaced samples after warmup. **
    # expands a dictionary into named arguments. With parameter = "scn_min" and value = 21
    # this passes scn_min=21.0.
    samples = simulate_endocrine(
        for_fft=True, output_h=SWEEP_DAYS * 24, **{parameter: float(value)}
    )
    # Return the six band sums for this single parameter value.
    return rhythm_power(samples)


def simulate_sweeps():
    """Keep one row per setting, with raw powers and amplitudes for both heatmaps."""
    # "with" manages the workers and releases them at the end of the indented block. -1
    # asks joblib to use all available CPUs.
    with Parallel(n_jobs=-1) as parallel:
        # flush=True makes the progress message appear immediately.
        print("Running SCN sweep...", flush=True)
        # Queue one call per SCN minimum. parallel collects results in input order.
        scn = parallel(delayed(sweep_power)("scn_min", value) for value in MINIMA)
        # Announce the next set of jobs before starting it.
        print("Running sleep sweep...", flush=True)
        # Repeat for sleep, keeping the other parameters at their defaults.
        sleep = parallel(delayed(sweep_power)("sleep_multiplier", value) for value in MULTIPLIERS)
        # This empty list will hold one CSV row per pair of exponents.
        rows = []
        # enumerate pairs each pulse exponent with a counter. The 1 makes progress
        # messages start at row 1.
        for i, amplitude in enumerate(STEEPNESS, 1):
            # Hold this pulse exponent fixed and compute all 81 ovarian exponents in the
            # row.
            cells = parallel(delayed(cell_statistics)(amplitude, lh) for lh in STEEPNESS)
            # zip pairs each ovarian exponent with its result. The inner parentheses
            # unpack that result into powers and median.
            for lh, (powers, median) in zip(STEEPNESS, cells):
                # append adds one row. *powers places six numbers in separate columns
                # between the settings and the median.
                rows.append([lh, amplitude, *powers, median])
            # Insert the row number and total count into the progress message.
            print(f"Completed steepness row {i}/{len(STEEPNESS)}", flush=True)
    # Return all three tables after the workers finish.
    return scn, sleep, rows


def model_temperatures():
    """Sample days 4–6 after warmup every five minutes, excluding the closing endpoint."""
    # Subtract 1 because day 1 starts at hour 0. Day 4 therefore starts at hour 72.
    start = (TEMP_FIRST_DAY - 1) * 24
    # Simulate through the end of day 6 so the entire comparison window is available.
    model = thermal.run(output_h=start + TEMP_WINDOW_H)
    # Make 864 sample indices and divide by 12 to express them in hours from the window
    # start. The final time falls five minutes short of 72 hours.
    hours = np.arange(TEMP_WINDOW_H * TEMP_SAMPLES_PER_HOUR) / TEMP_SAMPLES_PER_HOUR
    # Add the offset back to get model times. interp estimates the control temperature at
    # each requested time using nearby model values.
    control = np.interp(start + hours, model["hour"], model["cycling_temperature_c"])
    # Read the pregnant series at those same times.
    pregnant = np.interp(start + hours, model["hour"], model["pregnant_temperature_c"])
    # Keep the time axis relative to the window for numbering days in the CSV.
    return hours, control, pregnant


def mouse_power():
    """Average the seven mice per group before computing percentages."""
    # Read a comma-separated table. names=True uses the header as field names and
    # dtype=None lets NumPy recognize both text and numeric fields.
    table = np.genfromtxt(
        DATA / "mouse_power.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    # Select one column per period by name. column_stack places them side by side, leaving
    # one row per mouse.
    powers = np.column_stack([table[f"power_{p}h"] for p in TEMP_PERIODS])
    # The equality test gives one True or False per mouse. Keep the rows marked CTL.
    control = powers[table["group"] == "CTL"]
    # Use the PRE rows for pregnancy.
    pregnant = powers[table["group"] == "PRE"]
    # axis=0 averages down the rows, giving one mean per period for each group.
    return control.mean(axis=0), pregnant.mean(axis=0)


def temperature_power_percentages(control, pregnant):
    """Use the exact FFT bin for each period and the group means from Table S1."""
    # Each FFT position counts cycles in 72 hours. // gives whole numbers. A 24-hour cycle
    # fits 3 times, so use position 3.
    bins = TEMP_WINDOW_H // TEMP_PERIODS
    # Transform both series. [:, bins] takes both rows and only the chosen frequencies.
    # Square the magnitudes, then unpack the two rows into separate variables.
    model_ctl, model_pre = abs(np.fft.rfft([control, pregnant])[:, bins]) ** 2
    # Retrieve the two sets of mouse means in the same period order.
    mouse_ctl, mouse_pre = mouse_power()

    # Panel A compares each control rhythm to 24 h. Panel B compares pregnancy to control.
    # zip takes the first item from each array for row one, then the second from each for
    # row two, and so on.
    return zip(
        TEMP_PERIODS,
        # Index 0 is 24 hours. Each group uses its own control reference, making both
        # 24-hour strengths 100%.
        100 * mouse_ctl / mouse_ctl[0],
        100 * model_ctl / model_ctl[0],
        # For retention, divide each pregnancy value by the control at that same period. A
        # result of 50 means half the control power remains.
        100 * mouse_pre / mouse_ctl,
        100 * model_pre / model_ctl,
    )


def save(name, header, rows):
    """Write a header followed by one row per time, period or parameter setting."""
    # Join folder and filename. "w" replaces the file contents. Let csv handle line
    # endings and close the file automatically when the block ends.
    with (DATA / name).open("w", newline="", encoding="utf-8") as file:
        # Make a CSV writer that ends each record with a single newline.
        writer = csv.writer(file, lineterminator="\n")
        # Write the column names once at the top.
        writer.writerow(header)
        # Write every remaining record in the supplied order.
        writer.writerows(rows)


def save_traces(licinio, baseline, added, comparison, power):
    """Keep the closing 08:00 point for line plots and add the fixed doses only to total E2."""
    # Select the first day after warmup. Subtracting warmup hours makes 08:00 time zero.
    hours = baseline["time_h"][FIRST_DAY] - WARMUP_H
    # Give every trace the same time column name.
    time = "time_h_from_0800"
    # *licinio passes three arrays to zip, which pairs time, E2 and LH into one row per
    # observation.
    save("licinio_7min.csv", [time, "estradiol_pg_mL", "lh_IU_L"], zip(*licinio))
    # For baseline, list column names in exactly the same order as the data below.
    save(
        "baseline.csv",
        [time, "ovarian_e2_pg_mL", "lh_IU_L", "GnRH", "N", "R"],
        # For each key k, look up its series and select day one. * passes those five
        # sequences separately to zip alongside time.
        zip(hours, *(baseline[k][FIRST_DAY] for k in ("E2", "LH", "GnRH", "N", "R"))),
    )
    # The menopause plot needs only time, ovarian E2 and sensitivity R.
    save(
        "menopause.csv",
        [time, "ovarian_e2_pg_mL", "R"],
        zip(hours, comparison["E2"][FIRST_DAY], comparison["R"][FIRST_DAY]),
    )
    # Create one column per dose. The inner zip pairs each run with its dose. Add that
    # dose to ovarian E2 to write total E2, then pair the columns with time.
    save(
        "added_e2.csv",
        [time, *(f"total_e2_plus_{dose}_pg_mL" for dose in ADDED_E2_DOSES)],
        zip(hours, *(model["E2"][FIRST_DAY] + dose for model, dose in zip(added, ADDED_E2_DOSES))),
    )

    # For the spectrum table, label each condition and put one period on each row. The
    # powers for the added-dose runs were calculated from ovarian E2.
    save(
        "fft_power.csv",
        ["period_h", "baseline", *(f"added_{d}" for d in ADDED_E2_DOSES), "licinio_repeated"],
        zip(PERIODS, *power),
    )


def save_sweeps(scn, sleep, rows):
    # column_stack puts the tested setting beside its six powers. *BANDS expands the six
    # matching headers.
    save("scn_sweep.csv", ["scn_min", *BANDS], np.column_stack((MINIMA, scn)))
    # Use the same column layout for the sleep multiplier.
    save("sleep_sweep.csv", ["sleep_multiplier", *BANDS], np.column_stack((MULTIPLIERS, sleep)))
    # The paired sweep already contains complete rows. The last column holds the nighttime
    # median.
    save(
        "steepness_grid.csv",
        ["inhibition_exponent", "n_amplitude_exponent", *BANDS, "median_night_e2_pg_mL"],
        rows,
    )


def save_temperatures(hours, control, pregnant, power):
    # // counts complete days elapsed. Convert to integers and add 4 so hours 0, 24 and 48
    # start days 4, 5 and 6.
    days = TEMP_FIRST_DAY + (hours // 24).astype(int)
    # Write one row per five-minute reading. % 24 restarts the elapsed-hour column at zero
    # each morning.
    save(
        "model_temperature.csv",
        ["model_day", "time_h_from_0800", "nonpregnant_c", "pregnant_c"],
        zip(days, hours % 24, control, pregnant),
    )
    # The five headers follow the order returned by temperature_power_percentages, one row
    # per period.
    save(
        "rhythm_power.csv",
        [
            "period_h",
            "mouse_strength_pct",
            "model_strength_pct",
            "mouse_retained_pct",
            "model_retained_pct",
        ],
        power,
    )


# Start here to follow the whole workflow. The functions above define the individual
# steps.
def main():
    # First turn both curves in the image into a shared time axis and two hormone series.
    licinio = digitize_licinio()
    # Finish every simulation before replacing any CSVs.
    # Unpack the simulated baseline, added-dose runs and menopause comparison.
    baseline, added, comparison = simulate_traces()
    # Compare the simulated E2 rhythms with the repeated observed day.
    power = trace_power(baseline, added, licinio)
    # Obtain the five-minute temperature traces for both conditions.
    hours, control, pregnant = model_temperatures()
    # Calculate the temperature comparisons for Figure 5.
    temp_power = temperature_power_percentages(control, pregnant)
    # Run the longer parameter experiments for Figures 2 and 4.
    sweeps = simulate_sweeps()

    # Write the hormone traces and their frequency analysis.
    save_traces(licinio, baseline, added, comparison, power)
    # *sweeps passes the three results as separate inputs to save_sweeps.
    save_sweeps(*sweeps)
    # Save both the temperature readings and the comparison percentages.
    save_temperatures(hours, control, pregnant, temp_power)
    # Report the output folder once all ten tables have been written.
    print(f"Saved ten CSVs in {DATA}")


# Python sets __name__ to "__main__" when you run this file directly. Importing its
# functions from another script skips this expensive workflow.
if __name__ == "__main__":
    main()
