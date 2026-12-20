"""Reconstruct the paired seven-minute Licinio traces from the two source plots."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

DATA = Path(__file__).resolve().parent / "data"
MINUTES = np.arange(0, 24 * 60, 7)


def sample_trace(mask, left, top, x_start, x_end):
    """Find the center of the plotted line in each column and sample it every 7 min."""
    if not mask.any(axis=0).all():
        raise ValueError("Missing trace pixels. Check the source image and crop.")
    rows = [top + np.median(np.flatnonzero(column)) for column in mask.T]
    columns = left + np.arange(mask.shape[1])
    sample_x = x_start + (x_end - x_start) * MINUTES / 1440
    # At 08:00 the vertical axis obscures the line. Use the first clear column.
    return np.interp(sample_x, columns, rows)


def digitize_lh():
    """Read the first day of the gray Licinio curve in Meeting 15 Figure 1B."""
    with Image.open(DATA / "meeting15_figure1.png") as image:
        if image.size != (3240, 2400):
            raise ValueError("LH calibration requires the original 3240 × 2400 figure")
        panel = np.asarray(image.crop((184, 890, 1176, 1410)).convert("RGB"))
    # Exact gray excludes the red model, the sleep shading and antialiased edges.
    gray = np.all(panel == (96, 96, 96), axis=2)
    rows = sample_trace(gray, left=184, top=890, x_start=181, x_end=1176)
    # Row 1423 is zero. Each IU/L spans 84.16 pixels upward.
    return (1423 - rows) / 84.16


def digitize_e2():
    """Read the black estradiol curve from the Meeting 12 source image."""
    with Image.open(DATA / "licinio_e2_source.png") as image:
        if image.size != (1226, 1024):
            raise ValueError("E2 calibration requires the original 1226 × 1024 image")
        panel = np.asarray(image.crop((291, 270, 1146, 800)).convert("L"))
    rows = sample_trace(panel < 128, left=291, top=270, x_start=287, x_end=1145)
    # The zero and 60 pg/mL ticks are at rows 826 and 220.
    return (826 - rows) * 60 / (826 - 220)


def digitize_licinio():
    """Use the same eight-decimal precision for the CSV and Figure 1."""
    hours = MINUTES / 60
    return hours.round(8), digitize_e2().round(8), digitize_lh().round(8)


if __name__ == "__main__":
    hours, e2, lh = digitize_licinio()
    with (DATA / "licinio_7min.csv").open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["time_h_from_0800", "estradiol_pg_mL", "lh_IU_L"])
        writer.writerows(zip(hours, e2, lh))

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
