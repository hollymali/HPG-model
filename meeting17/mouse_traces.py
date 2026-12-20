"""Select continuous recordings from all control days and pregnancy days 14–17."""

import csv
import subprocess
from datetime import datetime, timedelta
from io import StringIO, TextIOWrapper
from pathlib import Path
from zipfile import ZipFile

import numpy as np



ARCHIVE = "ac3bab41e0e4f34fef61eb3d3a6b9c5076e39a85"


def reference_data(name):
    """Read a local input or retrieve its archived bytes from a full Git checkout."""
    folder = Path(__file__).resolve().parent
    if (folder / name).is_file():
        return (folder / name).read_bytes()
    # The standalone VS Code workspace may sit alongside the HPG checkout.
    for repo in (folder.parent, folder.parent.parent.parent / "HPG-model"):
        if repo.is_dir():
            result = subprocess.run(["git", "-C", str(repo), "show", f"{ARCHIVE}:{folder.name}/{name}"],
                                    capture_output=True)
            if result.returncode == 0:
                return result.stdout
    raise FileNotFoundError(f"Restore {name} from https://github.com/hollymali/HPG-model/tree/{ARCHIVE}/{folder.name}")


def reference_rows(name):
    return list(csv.DictReader(StringIO(reference_data(name).decode("utf-8-sig"))))


STEP = timedelta(minutes=5)
DAY = 288
FIRST, LAST = 14, 17


def read_mouse(archive, filename, mouse, *, all_days=False):
    """Preserve missing samples on the original grid, including omitted rows."""
    first_day = 0 if all_days else FIRST
    readings = {}
    origin = None
    with archive.open(filename) as data, TextIOWrapper(data, encoding='utf-8-sig') as stream:
        for row in csv.DictReader(stream):
            day = int(row['days'])
            if not all_days and not FIRST <= day <= LAST:
                continue
            stamp = datetime.fromisoformat(row['Timestamp'])
            if origin is None:
                origin = stamp.replace(hour=7, minute=0, second=0) - timedelta(days=day - first_day)
            index, remainder = divmod(stamp - origin, STEP)
            if row['mouse'] != mouse or remainder or index < 0 or index // DAY != day - first_day:
                raise ValueError(f'Inconsistent mouse, day or time in {filename} at {stamp}')
            if index in readings:
                raise ValueError(f'Duplicate timestamp in {filename} at {stamp}')
            readings[index] = float(row['data'] or 'nan')
    if not readings:
        raise ValueError(f'No eligible observations in {filename}')
    size = max(readings) + 1 if all_days else (LAST - FIRST + 1) * DAY
    values = np.full(size, np.nan)
    values[list(readings)] = list(readings.values())
    if not all_days and not np.isfinite(values).all():
        raise ValueError(f'Incomplete recording in {filename} on days {FIRST}–{LAST}')
    return origin, values


CLOCK_ADVANCE_H = 7


def select_traces(source, models, model_start):
    """Rank complete 24 h windows at the same clock advance in both groups."""
    mice = [(r['group'], r['mouse']) for r in reference_rows('ivy_temperature_power.csv')]
    samples = []
    with ZipFile(source) as archive:
        for group, model in models.items():
            fits = []
            first_day = 0 if group == 'CTL' else FIRST
            for g, mouse in mice:
                if g != group:
                    continue
                origin, values = read_mouse(archive, f'{g}_{mouse}.csv', mouse, all_days=g == 'CTL')
                first = origin.replace(hour=model_start) + timedelta(hours=CLOCK_ADVANCE_H)
                for start in range((first-origin) // STEP, len(values)-DAY+1, DAY):
                    observed = values[start:start+DAY]
                    if np.isfinite(observed).all():
                        error = np.sqrt(np.mean((observed-model)**2))
                        fits.append((error, mouse, first_day + start // DAY, observed))
            if not fits:
                raise ValueError(f'No complete 24 h windows for {group}')
            error, mouse, day, observed = min(fits, key=lambda item: item[0])
            print(f'{group}: {len(fits)} windows, {mouse}, days {day}–{day+1}, RMSE {error:.4f} °C')
            for i, value in enumerate(observed):
                samples.append(dict(group=group, mouse=mouse, start_day=day, end_day=day+1,
                                    clock_advance_h=CLOCK_ADVANCE_H, elapsed_min=i*5,
                                    mouse_c=value, model_c=model[i]))
    return samples


def comparison_traces(models, rows=None):
    """Use the two published traces unless the original recordings were supplied."""
    if rows is None:
        rows = reference_rows('temperature_trace_samples.csv')
    result = {}
    for group, model in models.items():
        data = [r for r in rows if r['group'] == group and int(r['clock_advance_h']) == CLOCK_ADVANCE_H]
        if [int(r['elapsed_min']) for r in data] != list(range(0, 1440, 5)):
            raise ValueError(f'Invalid sample grid for {group}')
        if not np.allclose(model, [float(r['model_c']) for r in data], atol=1e-8, rtol=0):
            raise ValueError('Model changed. Rerun with --mouse-zip to reselect the traces.')
        observed = np.array([float(r['mouse_c']) for r in data])
        meta = data[0]
        label = f"{meta['mouse']}  ·  days {meta['start_day']}–{meta['end_day']}"
        result[group] = observed, label, np.sqrt(np.mean((observed - model) ** 2))
    return result
