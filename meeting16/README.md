# Meeting 16 figures

From the repository root, install the dependencies and run the two builds. Python 3.12 was used for the published figures. The second command builds all Meeting 16 PDFs, and the third builds both [Meeting 17](../meeting17/README.md) PDFs.

```sh
python -m pip install -r meeting16/requirements.txt
python -B meeting16/regenerate.py
python -B meeting17/temperature_comparison_panels.py
```

The builds write only PDFs beside the plotting code. The `-B` option also suppresses Python bytecode files. Both builds work from a downloaded ZIP or from a clean clone without Git history. Figure 1 digitizes the two images below. Meeting 17 reads [ivy.json](../meeting17/ivy.json). Model predictions and grid summaries are calculated in memory.

## Reproduce the Licinio traces

The [Figure 1 CSV](data/licinio_7min.csv) contains 206 paired E2 and LH samples for Subject 2 from Licinio et al. (1998), taken seven minutes apart starting at 08:00. It matches the [original Figure 1 input](https://github.com/hollymali/HPG-model/blob/ac3bab41e0e4f34fef61eb3d3a6b9c5076e39a85/meeting16/licinio_7min.csv) exactly.

Run `python meeting16/digitize_licinio.py` to rebuild the CSV from pixels and preview both traces. Figure 1 calls the same functions directly and runs without the CSV. Keep both source images at their original resolution.

- **LH** comes from the gray Licinio line on the first day of [Meeting 15 Figure 1B](data/meeting15_figure1.png). This is a second digitization of a plotted reference curve. The script selects pixels with RGB (96, 96, 96), excluding the red model. One day spans columns 181–1176. Row 1423 marks zero and the scale is 84.16 pixels per IU/L.
- **E2** comes from the black curve in the [Meeting 12 estradiol image](data/licinio_e2_source.png). The script selects grayscale values below 128. One day spans columns 287–1145, and rows 826 and 220 mark 0 and 60 pg/mL.

For each column the script takes the median row of the selected pixels. It linearly interpolates those row positions every seven minutes. At 08:00 the axis obscures the line, so the first visible column supplies the starting value. The reconstructed method reproduces the original CSV exactly at eight decimal places. Figure 1 interpolates the paired values onto the model clock for panels A and B and repeats one day of E2 for the three-day spectrum in panel C.

The [Meeting 15 plotting code](https://github.com/hollymali/HPG-model/blob/ac3bab41e0e4f34fef61eb3d3a6b9c5076e39a85/figure1.py) drew its gray LH line using the [earlier image digitizer](https://github.com/hollymali/HPG-model/blob/ac3bab41e0e4f34fef61eb3d3a6b9c5076e39a85/digitize_licinio.py). Sampling that rendered line again accounts for the difference between Meeting 16 LH and the first extraction directly from the paper image.

In a spreadsheet, insert an XY scatter plot with lines. Use `time_h_from_0800` for the horizontal axis (hours since 08:00). Plot `estradiol_pg_mL` (E2 in pg/mL) and `lh_IU_L` (LH in IU/L) on separate charts so each hormone has its own scale.

## Build one figure at a time

Use these commands to review a single figure. For a complete run, `regenerate.py` saves time by calculating the grid for Figures 2A and 4 only once.

| Figure | Command | What to check |
| --- | --- | --- |
| Feedback diagram | `python meeting16/feedback.py` | Draws the pathway and arrow labels as vector graphics. |
| 1 | `python meeting16/figure1.py` | The top row shows day 1 after warmup. The spectrum compares three simulated days with one observed day repeated three times. |
| 2 | `python meeting16/figure2.py` | Runs the steepness (A), SCN amplitude (B) and sleep multiplier (C) sweeps and writes one combined PDF. |
| 3 | `python meeting16/figure3.py` | Traces show total E2. The FFT uses ovarian E2. |
| 4 | `python meeting16/figure4.py` | Each nighttime peak is measured from the higher of its two neighboring troughs. The heatmap shows the median relative to baseline. |
| Mechanism viewer | `python meeting16/visualize_rhythm_mechanisms.py --pdf` | Exports four baseline views. Use `--interactive` to explore the other conditions. |

The sweeps simulate 42 days after 96 hours of warmup. **Figures 2 and 4 can take many hours.** Their shared steepness grid tests 6,561 pairs. Figure 4 retains 1.5-second resolution and simulates an extra day to locate the last neighboring trough. The full grid involves about 17.8 billion Euler steps. The program prints progress once per completed grid row. Open [Figure 2](figure2.pdf) to inspect all three panels without running the sweeps.

## Inputs and calculations

- [MODEL.py](MODEL.py) contains the parameters, sleep timing and Euler updates. The copy in Meeting 17 uses the same equations.
- [rhythm_fft.py](rhythm_fft.py) sums squared Fourier magnitudes within ±10% of each target **period**. It drops the zero-frequency component. [trace_plots.py](trace_plots.py) prepares one-day plots and three-day FFT samples.
- [figure2.py](figure2.py) calculates E2 power and nighttime amplitudes from the same trace for each pair of steepness values. [figure4.py](figure4.py) uses the same grid and color scale.
