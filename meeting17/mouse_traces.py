"""Select continuous recordings from all control days and pregnancy days 14–17."""

import csv
import json
from datetime import datetime, timedelta
from io import TextIOWrapper
from pathlib import Path
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
STEP = timedelta(minutes=5)
DAY = timedelta(days=1) // STEP  # 288 samples per complete window.
FIRST, LAST = 14, 17  # Only pregnant mice have a restricted range of days.
CLOCK_ADVANCE_H = 7  # Mouse 15:00 is plotted at model 08:00.

# The only bundled measurements are the group powers and the two published examples.
IVY = json.loads((HERE / "ivy.json").read_text(encoding="utf-8"))


def read_mouse(archive, filename, mouse, *, all_days=False):
    """Preserve missing samples on the original grid, including omitted rows."""
    first_day = 0 if all_days else FIRST
    readings = {}
    origin = None
    with archive.open(filename) as data, TextIOWrapper(data, encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            day = int(row["days"])
            if not all_days and not FIRST <= day <= LAST:
                continue
            stamp = datetime.fromisoformat(row["Timestamp"])
            # Recording days begin at 07:00. Keep the original day numbers even across gaps.
            if origin is None:
                origin = stamp.replace(hour=7, minute=0, second=0) - timedelta(days=day - first_day)
            index, remainder = divmod(stamp - origin, STEP)
            if row["mouse"] != mouse or remainder or index < 0 or index // DAY != day - first_day:
                raise ValueError(f"Inconsistent mouse, day or time in {filename} at {stamp}")
            if index in readings:
                raise ValueError(f"Duplicate timestamp in {filename} at {stamp}")
            readings[index] = float(row["data"] or "nan")
    if not readings:
        raise ValueError(f"No eligible observations in {filename}")
    # Preserve gaps as NaN so no selected window can silently skip missing time.
    size = max(readings) + 1 if all_days else (LAST - FIRST + 1) * DAY
    values = np.full(size, np.nan)
    values[list(readings)] = list(readings.values())
    if not all_days and not np.isfinite(values).all():
        raise ValueError(f"Incomplete recording in {filename} on days {FIRST}–{LAST}")
    return origin, values


def rmse(observed, model):
    """Compare absolute temperatures in °C with no smoothing or vertical shift."""
    return np.sqrt(np.mean((observed - model) ** 2))


def select_traces(source, models, model_start):
    """Rank complete 24 h windows at the same clock advance in both groups."""
    matches = {}
    with ZipFile(source) as archive:
        for group, model in models.items():
            fits = []
            first_day = 0 if group == "CTL" else FIRST
            for mouse in IVY[group]["power"]:
                origin, values = read_mouse(
                    archive, f"{group}_{mouse}.csv", mouse, all_days=group == "CTL"
                )
                # Moving the mouse trace earlier means reading a later mouse clock time.
                # Test one window per day. Never optimize a separate shift for a mouse.
                first = origin.replace(hour=model_start) + timedelta(hours=CLOCK_ADVANCE_H)
                for start in range((first - origin) // STEP, len(values) - DAY + 1, DAY):
                    observed = values[start : start + DAY]
                    if np.isfinite(observed).all():
                        error = rmse(observed, model)
                        fits.append((error, mouse, first_day + start // DAY, observed))
            if not fits:
                raise ValueError(f"No complete 24 h windows for {group}")
            # Choose one example per group. These winners do not determine the group bars.
            error, mouse, day, observed = min(fits, key=lambda item: item[0])
            print(
                f"{group}: {len(fits)} windows, {mouse}, days {day}–{day + 1}, RMSE {error:.4f} °C"
            )
            matches[group] = (observed, f"{mouse}  ·  days {day}–{day + 1}", error)
    return matches


def comparison_traces(models, model_start):
    """Pair the two published recordings with a newly computed model day."""
    # Each stored observation already corresponds to its plotted clock position.
    # Reject incompatible settings instead of silently moving or stretching the data.
    if (model_start + CLOCK_ADVANCE_H) % 24 != IVY["mouse_start_hour"]:
        raise ValueError("The clock alignment changed. Use --mouse-zip to repeat selection.")
    if CLOCK_ADVANCE_H != IVY["clock_advance_h"] or STEP != timedelta(
        minutes=IVY["sample_minutes"]
    ):
        raise ValueError("The stored recordings have a different sampling grid or shift.")

    matches = {}
    for group, model in models.items():
        record = IVY[group]
        observed = np.array(record["temperature_c"])
        if observed.shape != (DAY,) or not np.isfinite(observed).all():
            raise ValueError(f"Expected a complete 24-hour recording for {group}")
        day = record["start_day"]
        label = f"{record['mouse']}  ·  days {day}–{day + 1}"
        matches[group] = observed, label, rmse(observed, model)
    return matches
