# Meeting 16 figures

From the repository root, install the dependencies and run the two builds. Python 3.12 was used for the published figures. The second command builds all Meeting 16 PDFs, and the third builds both [Meeting 17](../meeting17/README.md) PDFs.

```sh
python -m pip install -r meeting16/requirements.txt
python -B meeting16/regenerate.py
python -B meeting17/temperature_comparison_panels.py
```

The scripts write only PDFs beside the plotting code. The `-B` option also suppresses Python bytecode files. Both builds work from a downloaded ZIP or from a clean clone without Git history. Meeting 16 reads the [Figure 1 CSV](data/licinio_7min.csv) and Meeting 17 reads [ivy.json](../meeting17/ivy.json). Model predictions and grid summaries are calculated in memory.

## Plot the Licinio data

The [Figure 1 CSV](data/licinio_7min.csv) contains 206 paired E2 and LH samples for Subject 2 from Licinio et al. (1998), taken seven minutes apart starting at 08:00. It matches the [original Figure 1 input](https://github.com/hollymali/HPG-model/blob/ac3bab41e0e4f34fef61eb3d3a6b9c5076e39a85/meeting16/licinio_7min.csv) exactly.

Run `python meeting16/digitize_licinio.py` to preview the archived measurements. The script reads and checks the CSV. Figure 1 uses the same reader, interpolates the paired values onto the model clock for panels A and B, and repeats one day of E2 for the three-day spectrum in panel C. A separate extraction from the smaller image in the repository history produced different estimates for both hormones.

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
