"""Shared CSV reader and colors for the two temperature figures."""

from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
IVY_COLOR = "#828282"
MODEL_BAR_COLOR = "#2775ce"
NONPREGNANT_COLOR = "#118943"
PREGNANT_COLOR = "#e23c88"
ACTIVITY_SHADE = "#edf1f5"


def read_csv(name):
    """Load a generated CSV so the figures can refer to columns by name."""
    return np.genfromtxt(
        HERE / "data" / name, delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
