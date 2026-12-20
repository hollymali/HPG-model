"""Simulate Meeting 16 once and write the CSVs used by Figures 1–4."""

import csv
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
from pathlib import Path

import numpy as np

from MODEL import (
    REFERENCE,
    SLEEP_END_CLOCK_H,
    SLEEP_START_CLOCK_H,
    START_CLOCK_H,
    STEP_H,
    WARMUP_H,
    simulate_endocrine,
)
from rhythm_fft import PERIODS, SAMPLE_MINUTES, band_power, fft_power

DATA = Path(__file__).resolve().parent / "data"
DOSES = (30, 100)
COMPARISON = {"inhibition_exponent": 2.0, "n_amplitude_exponent": 4.5}
STEEPNESS = np.linspace(1, 5, 81).round(2)
MINIMA = np.linspace(0, 50, 501)
MULTIPLIERS = np.linspace(1, 2, 101)
TRACE_DAYS = 3
FFT_DAYS = 42
STOP_H = WARMUP_H + FFT_DAYS * 24
STRIDE = round(SAMPLE_MINUTES / 60 / STEP_H)
BANDS = [f"power_{period}h" for period in PERIODS]


def save(name, header, rows):
    with (DATA / name).open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def generate_traces():
    """Save day 1 at solver resolution and use three days for the E2 spectra."""
    baseline = simulate_endocrine(output_h=24 * TRACE_DAYS)
    added = [simulate_endocrine(output_h=24 * TRACE_DAYS, added_e2=dose) for dose in DOSES]
    comparison = simulate_endocrine(output_h=24, **COMPARISON)
    start = round(WARMUP_H / STEP_H)
    day = slice(start, start + round(24 / STEP_H) + 1)
    hours = baseline["time_h"][day] - WARMUP_H
    time = "time_h_from_0800"
    save(
        "baseline.csv",
        [time, "ovarian_e2_pg_mL", "lh_IU_L", "GnRH", "N", "R"],
        zip(hours, *(baseline[k][day] for k in ("E2", "LH", "GnRH", "N", "R"))),
    )
    save(
        "menopause.csv",
        [time, "ovarian_e2_pg_mL", "R"],
        zip(hours, comparison["E2"][day], comparison["R"][day]),
    )
    save(
        "added_e2.csv",
        [time, *(f"total_e2_plus_{dose}_pg_mL" for dose in DOSES)],
        zip(hours, *(model["E2"][day] + dose for model, dose in zip(added, DOSES))),
    )

    # The FFT uses ovarian E2 only. Repeat the observed day at exact 24 h boundaries.
    samples = [model["E2"][start:-1:STRIDE] for model in [baseline, *added]]
    t, e2, _ = np.loadtxt(DATA / "licinio_7min.csv", delimiter=",", skiprows=1, unpack=True)
    sample_hours = np.arange(len(samples[0])) * SAMPLE_MINUTES / 60
    observed = np.interp(sample_hours % 24, np.append(t, 24), np.append(e2, e2[0]))
    power = band_power(*fft_power([*samples, observed]))
    save(
        "fft_power.csv",
        ["period_h", "baseline", *(f"added_{d}" for d in DOSES), "licinio_repeated"],
        zip(PERIODS, *power),
    )


def nighttime_excursions(e2):
    """Measure peaks at 23:00–07:00 using the smaller of the two trough drops."""
    # On a plateau the first point is the extremum. Endpoints have only one neighbor.
    middle = e2[1:-1]
    peaks = np.flatnonzero((middle > e2[:-2]) & (middle >= e2[2:])) + 1
    troughs = np.flatnonzero((middle < e2[:-2]) & (middle <= e2[2:])) + 1

    # Use integer steps so 23:00 is included and 07:00 is excluded exactly.
    peak_steps = peaks + round(WARMUP_H / STEP_H)
    steps_per_day = round(24 / STEP_H)
    clock_steps = (peak_steps + round(START_CLOCK_H / STEP_H)) % steps_per_day
    asleep = (clock_steps >= round(SLEEP_START_CLOCK_H / STEP_H)) | (
        clock_steps < round(SLEEP_END_CLOCK_H / STEP_H)
    )
    in_window = peak_steps < round(STOP_H / STEP_H)
    peaks = peaks[asleep & in_window]

    # A neighboring trough can fall outside the sleep window.
    right = np.searchsorted(troughs, peaks)
    paired = (right > 0) & (right < len(troughs))
    peaks, right = peaks[paired], right[paired]
    return e2[peaks] - np.maximum(e2[troughs[right - 1]], e2[troughs[right]])


def cell_statistics(amplitude, lh):
    """Calculate six FFT bands and one median from a single full-resolution E2 trace."""
    # Keep a 43rd day to locate the trough after the final eligible peak.
    e2 = simulate_endocrine(
        output_h=(FFT_DAYS + 1) * 24,
        e2_only=True,
        inhibition_exponent=lh,
        n_amplitude_exponent=amplitude,
    )
    e2 = e2[round(WARMUP_H / STEP_H) :]

    # Only Figure 2A is downsampled. Both statistics use the same 42-day window.
    samples = e2[: round(FFT_DAYS * 24 / STEP_H) : STRIDE]
    powers = band_power(*fft_power(samples))
    median = np.median(nighttime_excursions(e2))
    if not np.isfinite(median) or median <= 0:
        raise ValueError(f"Invalid nighttime amplitude at {amplitude=}, {lh=}")
    return powers, median


def sweep_power(parameter, value):
    samples = simulate_endocrine(for_fft=True, output_h=FFT_DAYS * 24, **{parameter: float(value)})
    return band_power(*fft_power(samples))


def generate_sweeps():
    """Keep one row per setting, with raw powers and amplitudes for both heatmaps."""
    with ProcessPoolExecutor(max_workers=8) as pool:
        scn = list(pool.map(sweep_power, repeat("scn_min"), MINIMA))
        sleep = list(pool.map(sweep_power, repeat("sleep_multiplier"), MULTIPLIERS))
        rows = []
        for i, amplitude in enumerate(STEEPNESS, 1):
            cells = pool.map(cell_statistics, repeat(amplitude), STEEPNESS)
            for lh, (powers, median) in zip(STEEPNESS, cells):
                rows.append([lh, amplitude, *powers, median])
            print(f"Completed steepness row {i}/{len(STEEPNESS)}", flush=True)
    return scn, sleep, rows


def save_sweeps(scn, sleep, rows):
    save("scn_sweep.csv", ["scn_min", *BANDS], np.column_stack((MINIMA, scn)))
    save("sleep_sweep.csv", ["sleep_multiplier", *BANDS], np.column_stack((MULTIPLIERS, sleep)))
    save(
        "steepness_grid.csv",
        ["inhibition_exponent", "n_amplitude_exponent", *BANDS, "median_night_e2_pg_mL"],
        rows,
    )


def save_parameters():
    settings = {
        "baseline": REFERENCE,
        "menopause": COMPARISON,
        "added_e2_pg_mL": DOSES,
        "start_clock_h": START_CLOCK_H,
        "sleep_start_h": SLEEP_START_CLOCK_H,
        "sleep_end_h": SLEEP_END_CLOCK_H,
        "warmup_h": WARMUP_H,
        "step_h": STEP_H,
        "sample_minutes": SAMPLE_MINUTES,
        "trace_fft_days": TRACE_DAYS,
        "sweep_days": FFT_DAYS,
        "periods_h": PERIODS.tolist(),
    }
    (DATA / "parameters.json").write_text(json.dumps(settings, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    # Finish the slow sweeps before replacing any of the published CSVs.
    results = generate_sweeps()
    generate_traces()
    save_sweeps(*results)
    save_parameters()
