"""FFT power by period for regularly sampled E2 traces."""

import numpy as np

from MODEL import FFT_SAMPLE_MINUTES as SAMPLE_MINUTES

PERIODS = np.array([1, 2, 4, 8, 12, 24])


def fft_power(samples, sample_minutes=SAMPLE_MINUTES):
    """Return shared periods (hours) and per-trace powers (|rFFT|^2).

    The last axis of samples is time. The last axis of power indexes FFT bins.
    The 1D periods array is shared by all traces. The zero-frequency bin is omitted.
    """
    samples = np.asarray(samples)
    count = samples.shape[-1]
    frequencies = np.fft.rfftfreq(count, d=sample_minutes / 60)
    # Skip the mean (zero frequency) before converting cycles/hour to hours/cycle.
    periods = 1 / frequencies[1:]
    coefficients = np.fft.rfft(samples, axis=-1)
    power = np.abs(coefficients[..., 1:]) ** 2
    return periods, power


def band_power(periods, power, target_periods=PERIODS):
    """Sum power within ±10% of each target period, one sum per trace and target."""
    # Apply the tolerance in hours of period, so these bounds are asymmetric in frequency.
    bands = []
    for target in target_periods:
        in_band = (0.90 * target <= periods) & (periods <= 1.10 * target)
        total = power[..., in_band].sum(axis=-1)
        bands.append(total)
    return np.stack(bands, axis=-1)
