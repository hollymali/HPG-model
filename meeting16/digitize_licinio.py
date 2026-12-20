"""Load and preview the original Licinio Subject 2 digitization used in Figure 1."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

CSV = Path(__file__).resolve().parent / "data" / "licinio_7min.csv"


def load_licinio():
    """Read the archived time, E2 and LH columns together, preserving their pairing."""
    # A later extraction from a smaller image gives different values for both hormones.
    data = np.genfromtxt(CSV, delimiter=",", names=True)
    hours = data["time_h_from_0800"]
    e2 = data["estradiol_pg_mL"]
    lh = data["lh_IU_L"]
    expected_hours = np.arange(0, 24 * 60, 7) / 60
    if hours.shape != expected_hours.shape or not np.allclose(hours, expected_hours, rtol=0, atol=5e-9):
        raise ValueError("Expected 206 seven-minute samples starting at 08:00")
    if not np.isfinite(e2).all() or not np.isfinite(lh).all():
        raise ValueError("Each sample must include both E2 and LH")
    return hours, e2, lh


if __name__ == "__main__":
    hours, e2, lh = load_licinio()
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(10, 5), layout="constrained")
    fig.suptitle("Licinio et al. (1998), Subject 2")
    for ax, values, label in zip(axes, (e2, lh), ("E2 (pg/mL)", "LH (IU/L)")):
        ax.plot(hours, values, ".-", color="#606060", markersize=3, linewidth=1)
        ax.set_ylabel(label)
        ax.set_ylim(bottom=0)
    ticks = np.arange(0, 25, 4)
    axes[1].set_xticks(ticks, [f"{(8 + h) % 24:02d}:00" for h in ticks])
    axes[1].set(xlim=(0, 24), xlabel="Clock time")
    plt.show()
