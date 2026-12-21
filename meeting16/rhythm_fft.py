"""Measure how much E2 varies near each of the six target periods in hours."""

import numpy as np

from MODEL import FFT_SAMPLE_MINUTES as SAMPLE_MINUTES

PERIODS = np.array([1, 2, 4, 8, 12, 24])


def fft_power(samples, sample_minutes=SAMPLE_MINUTES):
    """Return periods in hours and squared FFT magnitudes. Time is the last axis."""
    samples = np.asarray(samples)
    count = samples.shape[-1]
    frequencies = np.fft.rfftfreq(count, d=sample_minutes / 60)
    # Skip the mean (zero frequency) before converting cycles/hour to hours/cycle.
    periods = 1 / frequencies[1:]
    coefficients = np.fft.rfft(samples, axis=-1)[..., 1:]
    return periods, np.abs(coefficients) ** 2


def band_power(periods, power, target_periods=PERIODS):
    """Sum power within ±10% of each target period, one sum per trace and target."""
    # Apply the 10% tolerance to hours per cycle, not cycles per hour.
    bands = []
    for target in target_periods:
        in_band = (0.90 * target <= periods) & (periods <= 1.10 * target)
        bands.append(power[..., in_band].sum(axis=-1))
    return np.stack(bands, axis=-1)
