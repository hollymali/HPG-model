"""Generate the hormone and temperature CSVs for Figures 1–6."""

import csv
from pathlib import Path

import numpy as np
from joblib import Parallel, delayed
from matplotlib.image import imread

import TEMPERATURE_MODEL as thermal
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
from rhythm_fft import PERIODS, SAMPLE_MINUTES, band_power, fft_power

DATA = Path(__file__).resolve().parent / "data"
LICINIO_MINUTES = np.arange(0, 24 * 60, 7)  # Observations start at 08:00.
# Show the first day of each trace and use all three days for its spectrum.
TRACE_DAYS = 3
FFT_STRIDE = round(SAMPLE_MINUTES / 60 / STEP_H)
WARMUP_STEPS = round(WARMUP_H / STEP_H)
FIRST_DAY = slice(WARMUP_STEPS, WARMUP_STEPS + round(24 / STEP_H) + 1)

# Figures 2 and 4 share a 42-day analysis window and the same steepness grid.
SWEEP_DAYS = 42
SWEEP_STEPS = round(SWEEP_DAYS * 24 / STEP_H)
STEEPNESS = np.linspace(1, 5, 81).round(2)
MINIMA = np.linspace(0, 50, 501)
MULTIPLIERS = np.linspace(1, 2, 101)
BANDS = [f"power_{period}h" for period in PERIODS]

# Figures 5 and 6 use model days 4–6 and the periods in Table S1.
TEMP_PERIODS = np.array([24, 12, 8, 6, 4])
TEMP_FIRST_DAY = 4
TEMP_WINDOW_H = 72
TEMP_SAMPLES_PER_HOUR = 12  # One temperature every five minutes.


def sample_trace(mask, left, top, x_start, x_end):
    """Find the center of the plotted line in each column and sample it every 7 min."""
    if not mask.any(axis=0).all():
        raise ValueError("Missing trace pixels. Check the source image and crop.")
    rows = [top + np.median(np.flatnonzero(column)) for column in mask.T]
    columns = left + np.arange(mask.shape[1])
    hours = LICINIO_MINUTES / 60
    sample_x = x_start + (x_end - x_start) * hours / 24
    # At 08:00 the vertical axis obscures the line. Use the first clear column.
    return np.interp(sample_x, columns, rows)


def digitize_lh():
    """Read the LH curve from the middle panel of the Subject 2 image."""
    image = imread(DATA / "Licinio_E2_LH.png")
    if image.shape[:2] != (799, 441):
        raise ValueError("LH calibration requires the original 441 × 799 image")
    # Exclude the axes and the LH label.
    panel = image[364:512, 115:351, 0]
    rows = sample_trace(panel < 128 / 255, left=115, top=364, x_start=114, x_end=350)
    # Rows 513 and 353 mark 0 and 7 IU/L.
    return (513 - rows) * 7 / (513 - 353)


def digitize_e2():
    """Read the black estradiol curve from the Meeting 12 source image."""
    image = imread(DATA / "licinio_e2_source.png")
    if image.shape[:2] != (1024, 1226):
        raise ValueError("E2 calibration requires the original 1226 × 1024 image")
    # The grayscale source has identical red, green and blue channels.
    panel = image[270:800, 291:1146, 0]
    rows = sample_trace(panel < 128 / 255, left=291, top=270, x_start=287, x_end=1145)
    # The zero and 60 pg/mL ticks are at rows 826 and 220.
    return (826 - rows) * 60 / (826 - 220)


def digitize_licinio():
    """Read both observed hormones on the same seven-minute clock."""
    hours = LICINIO_MINUTES / 60
    return hours.round(8), digitize_e2().round(8), digitize_lh().round(8)


def simulate_traces():
    """Run three days for the E2 spectra and one day for the menopause traces."""
    baseline = simulate_endocrine(output_h=24 * TRACE_DAYS)
    added = [simulate_endocrine(output_h=24 * TRACE_DAYS, added_e2=dose) for dose in ADDED_E2_DOSES]
    comparison = simulate_endocrine(output_h=24, inhibition_exponent=MENOPAUSE_LH_EXPONENT)
    return baseline, added, comparison


def rhythm_power(samples):
    """Sum FFT power around each target period for one or more E2 traces."""
    periods, power = fft_power(samples)
    return band_power(periods, power)


def trace_power(baseline, added, licinio):
    """Compare ovarian E2 with one observed day repeated at exact 24-hour boundaries."""
    samples = [model["E2"][WARMUP_STEPS:-1:FFT_STRIDE] for model in [baseline, *added]]
    hours, e2, _ = licinio
    sample_hours = np.arange(len(samples[0])) * SAMPLE_MINUTES / 60
    observed = np.interp(sample_hours % 24, np.append(hours, 24), np.append(e2, e2[0]))
    return rhythm_power([*samples, observed])


def nighttime_excursions(e2):
    """Measure each nighttime E2 peak above the higher of its two neighboring troughs."""
    # On a plateau the first point is the extremum. Endpoints have only one neighbor.
    middle = e2[1:-1]
    peaks = np.flatnonzero((middle > e2[:-2]) & (middle >= e2[2:])) + 1
    troughs = np.flatnonzero((middle < e2[:-2]) & (middle <= e2[2:])) + 1

    # Use integer steps so 23:00 is included and 07:00 is excluded exactly.
    peak_steps = peaks + WARMUP_STEPS
    steps_per_day = round(24 / STEP_H)
    clock_steps = (peak_steps + round(START_CLOCK_H / STEP_H)) % steps_per_day
    asleep = (clock_steps >= round(SLEEP_START_CLOCK_H / STEP_H)) | (
        clock_steps < round(SLEEP_END_CLOCK_H / STEP_H)
    )
    in_window = peaks < SWEEP_STEPS
    peaks = peaks[asleep & in_window]

    # A neighboring trough can fall outside the sleep window.
    right = np.searchsorted(troughs, peaks)
    paired = (right > 0) & (right < len(troughs))
    peaks, right = peaks[paired], right[paired]
    left_trough = e2[troughs[right - 1]]
    right_trough = e2[troughs[right]]
    return e2[peaks] - np.maximum(left_trough, right_trough)


def cell_statistics(amplitude, lh):
    """Calculate six FFT bands and one median from a single full-resolution E2 trace."""
    # Keep a 43rd day to locate the trough after the final eligible peak.
    e2 = simulate_endocrine(
        output_h=(SWEEP_DAYS + 1) * 24,
        e2_only=True,
        inhibition_exponent=lh,
        n_amplitude_exponent=amplitude,
    )
    e2 = e2[WARMUP_STEPS:]

    # Figure 2 uses seven-minute samples. Figure 4 keeps every solver step.
    samples = e2[:SWEEP_STEPS:FFT_STRIDE]
    powers = rhythm_power(samples)
    median = np.median(nighttime_excursions(e2))
    if not np.isfinite(median) or median <= 0:
        raise ValueError(f"Invalid nighttime amplitude at {amplitude=}, {lh=}")
    return powers, median


def sweep_power(parameter, value):
    """Vary one SCN or sleep setting and keep the six power values."""
    samples = simulate_endocrine(
        for_fft=True, output_h=SWEEP_DAYS * 24, **{parameter: float(value)}
    )
    return rhythm_power(samples)


def simulate_sweeps():
    """Keep one row per setting, with raw powers and amplitudes for both heatmaps."""
    with Parallel(n_jobs=-1) as parallel:
        print("Running SCN sweep...", flush=True)
        scn = parallel(delayed(sweep_power)("scn_min", value) for value in MINIMA)
        print("Running sleep sweep...", flush=True)
        sleep = parallel(delayed(sweep_power)("sleep_multiplier", value) for value in MULTIPLIERS)
        rows = []
        for i, amplitude in enumerate(STEEPNESS, 1):
            cells = parallel(delayed(cell_statistics)(amplitude, lh) for lh in STEEPNESS)
            for lh, (powers, median) in zip(STEEPNESS, cells):
                rows.append([lh, amplitude, *powers, median])
            print(f"Completed steepness row {i}/{len(STEEPNESS)}", flush=True)
    return scn, sleep, rows


def model_temperatures():
    """Sample days 4–6 after warmup every five minutes, excluding the closing endpoint."""
    start = (TEMP_FIRST_DAY - 1) * 24
    model = thermal.run(output_h=start + TEMP_WINDOW_H)
    hours = np.arange(TEMP_WINDOW_H * TEMP_SAMPLES_PER_HOUR) / TEMP_SAMPLES_PER_HOUR
    control = np.interp(start + hours, model["hour"], model["cycling_temperature_c"])
    pregnant = np.interp(start + hours, model["hour"], model["pregnant_temperature_c"])
    return hours, control, pregnant


def mouse_power():
    """Average the seven mice per group before computing percentages."""
    table = np.genfromtxt(
        DATA / "mouse_power.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    powers = np.column_stack([table[f"power_{p}h"] for p in TEMP_PERIODS])
    control = powers[table["group"] == "CTL"]
    pregnant = powers[table["group"] == "PRE"]
    return control.mean(axis=0), pregnant.mean(axis=0)


def temperature_power_percentages(control, pregnant):
    """Use the exact FFT bin for each period and the group means from Table S1."""
    bins = TEMP_WINDOW_H // TEMP_PERIODS
    model_ctl, model_pre = abs(np.fft.rfft([control, pregnant])[:, bins]) ** 2
    mouse_ctl, mouse_pre = mouse_power()

    # Panel A compares each control rhythm to 24 h. Panel B compares pregnancy to control.
    return zip(
        TEMP_PERIODS,
        100 * mouse_ctl / mouse_ctl[0],
        100 * model_ctl / model_ctl[0],
        100 * mouse_pre / mouse_ctl,
        100 * model_pre / model_ctl,
    )


def save(name, header, rows):
    """Write a header followed by one row per time, period or parameter setting."""
    with (DATA / name).open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def save_traces(licinio, baseline, added, comparison, power):
    """Keep the closing 08:00 point for line plots and add the fixed doses only to total E2."""
    hours = baseline["time_h"][FIRST_DAY] - WARMUP_H
    time = "time_h_from_0800"
    save("licinio_7min.csv", [time, "estradiol_pg_mL", "lh_IU_L"], zip(*licinio))
    save(
        "baseline.csv",
        [time, "ovarian_e2_pg_mL", "lh_IU_L", "GnRH", "N", "R"],
        zip(hours, *(baseline[k][FIRST_DAY] for k in ("E2", "LH", "GnRH", "N", "R"))),
    )
    save(
        "menopause.csv",
        [time, "ovarian_e2_pg_mL", "R"],
        zip(hours, comparison["E2"][FIRST_DAY], comparison["R"][FIRST_DAY]),
    )
    save(
        "added_e2.csv",
        [time, *(f"total_e2_plus_{dose}_pg_mL" for dose in ADDED_E2_DOSES)],
        zip(hours, *(model["E2"][FIRST_DAY] + dose for model, dose in zip(added, ADDED_E2_DOSES))),
    )

    save(
        "fft_power.csv",
        ["period_h", "baseline", *(f"added_{d}" for d in ADDED_E2_DOSES), "licinio_repeated"],
        zip(PERIODS, *power),
    )


def save_sweeps(scn, sleep, rows):
    save("scn_sweep.csv", ["scn_min", *BANDS], np.column_stack((MINIMA, scn)))
    save("sleep_sweep.csv", ["sleep_multiplier", *BANDS], np.column_stack((MULTIPLIERS, sleep)))
    save(
        "steepness_grid.csv",
        ["inhibition_exponent", "n_amplitude_exponent", *BANDS, "median_night_e2_pg_mL"],
        rows,
    )


def save_temperatures(hours, control, pregnant, power):
    days = TEMP_FIRST_DAY + (hours // 24).astype(int)
    save(
        "model_temperature.csv",
        ["model_day", "time_h_from_0800", "nonpregnant_c", "pregnant_c"],
        zip(days, hours % 24, control, pregnant),
    )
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


def main():
    licinio = digitize_licinio()
    # Finish every simulation before replacing any CSVs.
    baseline, added, comparison = simulate_traces()
    power = trace_power(baseline, added, licinio)
    hours, control, pregnant = model_temperatures()
    temp_power = temperature_power_percentages(control, pregnant)
    sweeps = simulate_sweeps()

    save_traces(licinio, baseline, added, comparison, power)
    save_sweeps(*sweeps)
    save_temperatures(hours, control, pregnant, temp_power)
    print(f"Saved ten CSVs in {DATA}")


if __name__ == "__main__":
    main()
