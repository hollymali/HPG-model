# Meeting 16 figures

From the repository root, install the dependencies and run the two builds. Python 3.12 was used for the published figures. The second command builds all Meeting 16 PDFs, and the third builds both [Meeting 17](../meeting17/README.md) PDFs.

```sh
python -m pip install -r meeting16/requirements.txt
python -B meeting16/regenerate.py
python -B meeting17/temperature_comparison_panels.py
```

The scripts write only PDFs beside the plotting code. The `-B` option also suppresses Python bytecode files. Both builds work from a downloaded ZIP or from a clean clone without Git history. The two JSON files contain the observed data. Model predictions and grid summaries are calculated in memory.

## Build one figure at a time

Use these commands to review a single figure. For a complete run, `regenerate.py` saves time by calculating the grid for Figures 2A and 4 only once.

| Figure | Command | What to check |
| --- | --- | --- |
| Feedback diagram | `python meeting16/feedback.py` | Draws the pathway and arrow labels as vector graphics. |
| 1 | `python meeting16/figure1.py` | The top row shows day 1 after warmup. The spectrum compares three simulated days with one observed day repeated three times. |
| 2A | `python meeting16/steepness_2d_heatmaps.py` | Columns vary inhibition by LH. Rows vary the exponent for GnRH pulse amplitude. |
| 2B | `python meeting16/scn_minimum_rhythm_heatmap.py` | SCN maximum stays fixed as the minimum varies. The horizontal axis shows relative amplitude. |
| 2C | `python meeting16/sleep_multiplier_rhythm_heatmap.py` | The sleep multiplier changes the interval between GnRH pulses. |
| 2 combined | `python meeting16/figure2.py` | Stacks the three panel PDFs at equal width. Run this after changing any panel. |
| 3 | `python meeting16/plot_added_e2.py` | Traces show total E2. The FFT uses ovarian E2. The same page is saved as `figure3.pdf` and `added_e2_30_100.pdf`. |
| 4 | `python meeting16/figure4.py` | Each nighttime peak is measured from the higher of its two neighboring troughs. The heatmap shows the median relative to baseline. |
| Mechanism viewer | `python meeting16/visualize_rhythm_mechanisms.py --pdf` | Exports four baseline views. Use `--interactive` to explore the other conditions. |

The sweeps simulate 42 days after 96 hours of warmup. **Figures 2A and 4 are slow** because each tests 6,561 pairs. Figure 4 retains 1.5-second resolution and simulates an extra day to locate the last neighboring trough. The full grid involves about 17.8 billion Euler steps. The program prints progress once per completed row. To inspect the combined layout alone, run `figure2.py` with the existing panel PDFs.

## Inputs and calculations

- [MODEL.py](MODEL.py) contains the parameters, sleep timing and Euler updates. The copy in Meeting 17 uses the same equations.
- [rhythm_fft.py](rhythm_fft.py) sums squared Fourier magnitudes within ±10% of each target **period**. It drops the zero-frequency component. [trace_plots.py](trace_plots.py) prepares one-day plots and three-day FFT samples. [heatmaps.py](heatmaps.py) holds the shared sweep and color scale.
- [steepness_grid.py](steepness_grid.py) estimates E2 power and nighttime amplitudes from the same trace. The Euler loop runs in plain Python with NumPy, so a full grid can take many hours.
- [licinio.json](licinio.json) contains the 206 elapsed times and paired digitized E2 and LH values for Subject 2 from Licinio et al. (1998). The values come from the [published Figure 1 input](https://github.com/hollymali/HPG-model/blob/ac3bab41e0e4f34fef61eb3d3a6b9c5076e39a85/meeting16/licinio_7min.csv). The link records provenance. Building the figures requires no download of that file.
