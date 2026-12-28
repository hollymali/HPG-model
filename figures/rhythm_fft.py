"""Measure how much E2 varies near each of the six target periods in hours."""

# Import NumPy under the nickname np for array calculations and frequency analysis.
import numpy as np

# Reuse the hormone model's spacing between readings under the shorter name
# SAMPLE_MINUTES.
from MODEL import FFT_SAMPLE_MINUTES as SAMPLE_MINUTES

# These numbers are cycle lengths in hours. The order also sets the order of the output.
PERIODS = np.array([1, 2, 4, 8, 12, 24])


# A fast Fourier transform (FFT) breaks a signal into waves of different frequencies. This
# function measures their power. The next function groups nearby waves.
def fft_power(samples, sample_minutes=SAMPLE_MINUTES):
    """Return periods in hours and squared FFT magnitudes. Time is the last axis."""
    # Convert a Python list (or a list of traces) to a NumPy array so we can work on all
    # traces together.
    samples = np.asarray(samples)
    # shape lists the lengths of the dimensions. [-1] selects the last one. For three rows
    # of 618 samples each, count is 618.
    count = samples.shape[-1]
    # The spacing d is in hours, so rfftfreq gives the frequencies in cycles per hour for
    # this many samples.
    frequencies = np.fft.rfftfreq(count, d=sample_minutes / 60)
    # Skip the mean (zero frequency) before converting cycles/hour to hours/cycle.
    # [1:] keeps everything from index 1 onward. A frequency of 0.5 cycles per hour gives
    # a period of 1 / 0.5 = 2 hours.
    periods = 1 / frequencies[1:]
    # rfft analyzes real-valued readings along the last dimension. Each coefficient
    # describes the size and phase of a wave. ... keeps all earlier dimensions, and 1:
    # drops the same zero-frequency entry as above.
    coefficients = np.fft.rfft(samples, axis=-1)[..., 1:]
    # abs gives each coefficient's magnitude. ** 2 squares it to obtain raw power. The
    # comma returns periods and power together so their entries stay paired.
    return periods, np.abs(coefficients) ** 2


# The default targets are the six periods above. A caller can supply a different set.
def band_power(periods, power, target_periods=PERIODS):
    """Sum power within ±10% of each target period, one sum per trace and target."""
    # Apply the 10% tolerance to hours per cycle, not cycles per hour.
    # Start an empty list. Each loop adds one result per trace for the current target.
    bands = []
    # Take the targets one at a time, starting with 1 hour by default.
    for target in target_periods:
        # & requires both limits to hold. For a 2-hour target, entries from 1.8 through
        # 2.2 hours are True.
        in_band = (0.90 * target <= periods) & (periods <= 1.10 * target)
        # Use those True entries to select power values, sum across the selected
        # frequencies within each trace, then append that result to the list.
        bands.append(power[..., in_band].sum(axis=-1))
    # Stack the sums side by side. For three input traces and six targets the result has
    # three rows and six columns.
    return np.stack(bands, axis=-1)
