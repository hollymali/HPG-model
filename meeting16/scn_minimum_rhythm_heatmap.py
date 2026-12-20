"""Figure 2B. Vary the minimum SCN drive while holding the peak fixed."""

import numpy as np

from heatmaps import plot_sweep, relative_power
from MODEL import REFERENCE

SCN_DEFAULT = REFERENCE["scn_min"]
SCN_MAX = REFERENCE["scn_max"]
MINIMA = np.linspace(0, 50, 501)  # Step of 0.1.


def save_figure(fold):
    """Convert SCN minima to multiples of the baseline cosine amplitude."""
    # Amplitude is half the range. The factor of two cancels in the ratio.
    amplitude = (SCN_MAX - MINIMA) / (SCN_MAX - SCN_DEFAULT)
    ticks = np.arange(0.9, 1.09, 0.02)

    # Increasing the minimum reduces amplitude, so reverse both the axis and the data.
    plot_sweep(
        amplitude[::-1],
        fold[::-1],
        ticks=ticks,
        labels=[f"{t:g}×" for t in ticks],
        baseline=1,
        note="Baseline amplitude = 1×",
        title="B. SCN Effect",
        pad=23,
        xlabel="SCN amplitude",
        filename="scn_minimum_rhythm_heatmap.pdf",
    )


def main():
    # Normalize each period by its own power under the baseline model.
    fold = relative_power("scn_min", MINIMA)
    save_figure(fold)


if __name__ == "__main__":
    main()
