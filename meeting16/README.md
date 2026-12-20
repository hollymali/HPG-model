# Meeting 16 figures

## Redraw the figures

From the repo root, install the dependencies once with `python -m pip install -r meeting16/requirements.txt`. Python 3.12 was used for the published figures.

Run any of these commands to redraw a PDF from the saved [CSVs](data/). Each figure uses [plot_utils.py](plot_utils.py) to read the data and share plotting styles. Importing constants from [MODEL.py](MODEL.py) runs no simulations.

```sh
python -B meeting16/figure1.py
python -B meeting16/figure2.py
python -B meeting16/figure3.py
python -B meeting16/figure4.py
```

| Figure | Data files | What the panels show |
| --- | --- | --- |
| [1](figure1.pdf) | `baseline.csv`, `licinio_7min.csv`, `fft_power.csv` | Model and Licinio E2 and LH traces, then three-day E2 power |
| [2](figure2.pdf) | `steepness_grid.csv`, `scn_sweep.csv`, `sleep_sweep.csv` | Rhythm power relative to baseline |
| [3](figure3.pdf) | `baseline.csv`, `added_e2.csv`, `fft_power.csv` | Total E2 traces and ovarian E2 power with 30 or 100 pg/mL added |
| [4](figure4.pdf) | `steepness_grid.csv`, `baseline.csv`, `menopause.csv` | Median nighttime E2 amplitude relative to baseline, plus E2 and ovarian sensitivity traces |

The [feedback diagram](HPG_feedback.pdf) is a static image. The [mechanism viewer](visualize_rhythm_mechanisms.pdf) runs its own simulations. Use `python -B meeting16/visualize_rhythm_mechanisms.py --pdf` to export it or `--interactive` to explore conditions. [Meeting 17](../meeting17/README.md) has its own build.

## Generate all eight CSVs

The generator digitizes both Licinio images, runs the model and calculates power with [rhythm_fft.py](rhythm_fft.py). It writes all eight CSVs to [data/](data/) and needs no existing CSVs. **The full sweep can take many hours.**

```sh
python -B meeting16/generate_data.py
```

The generator and figures share the parameters in [MODEL.py](MODEL.py). After changing them, regenerate the CSVs before redrawing the figures so the labels and baseline comparisons match the data.

- Traces cover the first 24 hours after 96 hours of warmup, from 08:00 to 08:00 at 1.5-second intervals. The three-day FFT uses seven-minute samples and excludes the closing endpoint.
- [rhythm_fft.py](rhythm_fft.py) sums squared Fourier magnitudes within ±10% of each target period, excluding the mean. The sweep CSVs store raw power over 42 days. The plots divide each band by its baseline value.
- Figures 2A and 4 share 6,561 steepness pairs. Each nighttime E2 peak is measured from the higher of its neighboring troughs at full resolution. An extra day supplies the last trough. Only peaks from 23:00 to 07:00 in the 42-day window contribute to the median.

## Reproduce the Licinio traces

The [Figure 1 CSV](data/licinio_7min.csv) contains 206 paired E2 and LH samples for Subject 2 from Licinio et al. (1998), taken seven minutes apart starting at 08:00. It matches the [original Figure 1 input](https://github.com/hollymali/HPG-model/blob/ac3bab41e0e4f34fef61eb3d3a6b9c5076e39a85/meeting16/licinio_7min.csv) exactly.

Keep the two source images at their original resolution. To preview the digitized traces without running simulations or writing files, use `python -B meeting16/generate_data.py --preview-licinio`.

- **LH** comes from the gray Licinio line on the first day of [Meeting 15 Figure 1B](data/meeting15_figure1.png). This is a second digitization of a plotted reference curve. The script selects pixels with RGB (96, 96, 96), excluding the red model. One day spans columns 181–1176. Row 1423 marks zero and the scale is 84.16 pixels per IU/L.
- **E2** comes from the black curve in the [Meeting 12 estradiol image](data/licinio_e2_source.png). The script selects grayscale values below 128. One day spans columns 287–1145, and rows 826 and 220 mark 0 and 60 pg/mL.

For each column the script takes the median row of the selected pixels. It linearly interpolates those row positions every seven minutes. At 08:00 the axis obscures the line, so the first visible column supplies the starting value. The reconstructed method reproduces the original CSV exactly at eight decimal places. Figure 1 interpolates the paired values onto the model clock for panels A and B and repeats one day of E2 for the three-day spectrum in panel C.

The [Meeting 15 plotting code](https://github.com/hollymali/HPG-model/blob/ac3bab41e0e4f34fef61eb3d3a6b9c5076e39a85/figure1.py) drew its gray LH line using the [earlier image digitizer](https://github.com/hollymali/HPG-model/blob/ac3bab41e0e4f34fef61eb3d3a6b9c5076e39a85/digitize_licinio.py). Sampling that rendered line again accounts for the difference between Meeting 16 LH and the first extraction directly from the paper image.
