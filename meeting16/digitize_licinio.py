"""Digitize the Subject 2 E2 and LH panels from Licinio et al. (1998)."""

from pathlib import Path
from io import BytesIO
import subprocess

import numpy as np
from PIL import Image

from rhythm_fft import SAMPLE_MINUTES


HERE = Path(__file__).resolve().parent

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


def _digitize_panel(*, x_crop, y_crop, x_axis, y_axis, axis_max):
    x_start, x_stop = x_crop
    y_start, y_stop = y_crop
    with Image.open(BytesIO(reference_data("Licinio_E2_LH.png"))) as image:
        gray = np.asarray(image.crop((x_start, y_start, x_stop, y_stop)).convert("L"))
    # The median dark pixel in each column estimates the center of the line.
    dark = gray < gray.max() / 2
    trace_y = np.array([np.median(np.flatnonzero(column)) for column in dark.T]) + y_start

    hours = np.arange(0, 24 * 60, SAMPLE_MINUTES) / 60
    x_first, x_last = x_axis
    sample_x = x_first + (x_last - x_first) * hours / 24
    # The 08:00 sample uses the first clear column, just right of the axis.
    sample_y = np.interp(sample_x, np.arange(x_start, x_stop), trace_y)
    y_zero, y_top = y_axis
    concentration = axis_max * (y_zero - sample_y) / (y_zero - y_top)
    return np.column_stack((hours, concentration))


def digitize_licinio():
    """Return two columns: hours since 08:00 and approximate E2 in pg/mL."""
    return _digitize_panel(x_crop=(116, 353), y_crop=(592, 743),
                           x_axis=(115, 351), y_axis=(745.5, 579), axis_max=60)


def digitize_licinio_lh():
    """Return two columns: hours since 08:00 and approximate LH in IU/L."""
    return _digitize_panel(x_crop=(115, 351), y_crop=(364, 512),
                           x_axis=(114, 350), y_axis=(513, 353), axis_max=7)


if __name__ == "__main__":
    np.save(HERE / "licinio_e2.npy", digitize_licinio())
    np.save(HERE / "licinio_lh.npy", digitize_licinio_lh())
