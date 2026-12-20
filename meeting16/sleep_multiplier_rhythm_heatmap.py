"""Figure 2C. Vary the multiplier on the GnRH interpulse interval during sleep."""

import numpy as np

from heatmaps import plot_sweep, relative_power
from MODEL import REFERENCE

SLEEP_DEFAULT = REFERENCE["sleep_multiplier"]
MULTIPLIERS = np.linspace(1, 2, 101)  # Step of 0.01.


def save_figure(fold):
    """Plot the actual sleep multiplier on the horizontal axis."""
    # A multiplier of 1 leaves the waking interval unchanged. A value of 2 doubles it.
    ticks = np.linspace(1, 2, 11)
    plot_sweep(
        MULTIPLIERS,
        fold,
        ticks=ticks,
        labels=[f"{t:.1f}×" for t in ticks],
        baseline=SLEEP_DEFAULT,
        note=f"Baseline value = {SLEEP_DEFAULT:.2f}×",
        title="C. Sleep Effect",
        pad=10,
        xlabel="Sleep multiplier of GnRH inter-pulse interval",
        filename="sleep_multiplier_rhythm_heatmap.pdf",
    )


def main():
    # Normalize each period by its own power under the baseline model.
    fold = relative_power("sleep_multiplier", MULTIPLIERS)
    save_figure(fold)


if __name__ == "__main__":
    main()
