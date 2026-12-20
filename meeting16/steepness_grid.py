"""Calculate Figures 2A and 4 together, retaining only seven numbers per grid cell."""

from concurrent.futures import ThreadPoolExecutor
from itertools import product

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
from rhythm_fft import SAMPLE_MINUTES, band_power, fft_power

FFT_DAYS = 42
START_42_DAY_H = WARMUP_H
STOP_H = WARMUP_H + FFT_DAYS * 24
LH_DEFAULT = REFERENCE["inhibition_exponent"]
AMPLITUDE_DEFAULT = REFERENCE["n_amplitude_exponent"]
STEEPNESS = np.linspace(1, 5, 81).round(2)  # Both axes run from 1 to 5 in steps of 0.05.


def nighttime_excursions(e2, start_h):
    """Measure peaks at 23:00–07:00 using the smaller of the two trough drops."""
    # On a plateau the first point is the extremum. Endpoints have only one neighbor.
    middle = e2[1:-1]
    peaks = np.flatnonzero((middle > e2[:-2]) & (middle >= e2[2:])) + 1
    troughs = np.flatnonzero((middle < e2[:-2]) & (middle <= e2[2:])) + 1

    # Use integer steps so 23:00 is included and 07:00 is excluded exactly.
    peak_steps = peaks + round(start_h / STEP_H)
    steps_per_day = round(24 / STEP_H)
    clock_steps = (peak_steps + round(START_CLOCK_H / STEP_H)) % steps_per_day
    asleep = (clock_steps >= round(SLEEP_START_CLOCK_H / STEP_H)) | (
        clock_steps < round(SLEEP_END_CLOCK_H / STEP_H)
    )
    in_window = (round(START_42_DAY_H / STEP_H) <= peak_steps) & (
        peak_steps < round(STOP_H / STEP_H)
    )
    peaks = peaks[asleep & in_window]

    # A neighboring trough can fall outside the sleep window.
    right = np.searchsorted(troughs, peaks)
    paired = (right > 0) & (right < len(troughs))
    peaks, right = peaks[paired], right[paired]
    return e2[peaks] - np.maximum(e2[troughs[right - 1]], e2[troughs[right]])


def cell_statistics(pair):
    """Calculate six FFT bands and one median from a single full-resolution E2 trace."""
    amplitude, lh = pair
    # Keep a 43rd day to locate the trough after the final eligible peak.
    e2 = simulate_endocrine(
        output_h=(FFT_DAYS + 1) * 24,
        e2_only=True,
        inhibition_exponent=lh,
        n_amplitude_exponent=amplitude,
    )
    e2 = e2[round(WARMUP_H / STEP_H) :]

    # Only Figure 2A is downsampled. Both statistics use the same 42-day window.
    stride = round(SAMPLE_MINUTES / 60 / STEP_H)
    samples = e2[: round(FFT_DAYS * 24 / STEP_H) : stride]
    powers = band_power(*fft_power(samples))
    median = np.median(nighttime_excursions(e2, WARMUP_H))
    return powers, median


def steepness_grid():
    """Sweep independent settings in parallel, returning two arrays of fold changes."""
    size = len(STEEPNESS)
    powers = []
    medians = []
    # Rows vary GnRH amplitude steepness. Within each row, LH steepness changes fastest.
    pairs = product(STEEPNESS, STEEPNESS)
    with ThreadPoolExecutor(max_workers=10) as pool:
        for power, median in pool.map(cell_statistics, pairs):
            powers.append(power)
            medians.append(median)
            if len(medians) % size == 0:
                print(f"Completed {len(medians) // size}/{size} steepness rows", flush=True)

    power = np.array(powers).reshape(size, size, -1)
    median = np.array(medians).reshape(size, size)
    if not np.isfinite(median).all() or (median <= 0).any():
        raise ValueError("Expected finite positive nighttime amplitudes")

    # Normalize to the baseline already computed within this same grid.
    row = np.flatnonzero(STEEPNESS == AMPLITUDE_DEFAULT).item()
    col = np.flatnonzero(STEEPNESS == LH_DEFAULT).item()
    return power / power[row, col], median / median[row, col]
