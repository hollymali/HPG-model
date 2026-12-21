# HPG model and core temperature

[MODEL.py](MODEL.py) simulates GnRH, LH and ovarian estradiol (E2). [TEMPERATURE_MODEL.py](TEMPERATURE_MODEL.py) uses E2 and activity to simulate mouse core temperature.

[Feedback diagram](HPG_feedback.pdf) · [Hormone equations](MODEL.docx) · [Temperature equations](TEMPERATURE_MODEL.docx)

## Redraw a figure

Run `python -m pip install -r requirements.txt` once from the repository root. The figures use saved CSVs, so you can redraw any PDF without running a simulation. For example, `python -B figure5.py` writes `figure5.pdf`. All six scripts use [plotting.py](plotting.py).

| Figure | Script | What it shows |
| --- | --- | --- |
| [1](figure1.pdf) | [figure1.py](figure1.py) | Model and Licinio E2 and LH traces, plus three-day E2 power |
| [2](figure2.pdf) | [figure2.py](figure2.py) | E2 power across steepness, SCN and sleep settings |
| [3](figure3.pdf) | [figure3.py](figure3.py) | Total E2 and ovarian E2 power with 30 or 100 pg/mL added |
| [4](figure4.pdf) | [figure4.py](figure4.py) | Nighttime E2 amplitude, ovarian E2 and sensitivity to LH |
| [5](figure5.pdf) | [figure5.py](figure5.py) | Temperature rhythm power before and during pregnancy |
| [6](figure6.pdf) | [figure6.py](figure6.py) | Two mouse recordings compared with model day 6 |

## Recompute the data

Both generators write to [data/](data/). Run the one you need, then rerun the relevant figure scripts. After changing shared hormone parameters in `MODEL.py`, run both generators so that the plotted data and labels agree.

### Hormones · Figures 1–4

`python -B generate_data.py` digitizes the two Licinio images and runs the hormone simulations. **The full sweeps can take many hours.**

- `baseline.csv`, `added_e2.csv` and `menopause.csv` cover the first 24 hours after 96 hours of warmup. The interval is 1.5 seconds, from 08:00 to the next 08:00.
- `licinio_7min.csv` and `fft_power.csv` provide the observed traces and three-day power comparisons. The FFT uses seven-minute samples and excludes the closing endpoint. [rhythm_fft.py](rhythm_fft.py) sums power within ±10% of each target period.
- `steepness_grid.csv`, `scn_sweep.csv` and `sleep_sweep.csv` store raw power for 42 days. Figures 2 and 4 share the 6,561 steepness pairs. Figure 4 measures each nighttime peak above the higher of its two neighboring troughs at full resolution. An extra day supplies the final trough.

### Temperature · Figures 5–6

`python -B generate_temp_data.py` runs the temperature model and saves `model_temperature.csv` and `rhythm_power.csv`. It samples model days 4–6 every five minutes and uses the exact FFT bins for 24, 12, 8, 6 and 4 hours.

Figure 5 averages [mouse power](data/mouse_power.csv) across seven mice per group. Panel A compares nonpregnant power with 24-hour power. Panel B shows pregnancy power as a percentage of nonpregnant power at each period. [Table S1, Fig. 1F–G](data/table_s1_power.pdf) is included for reference (Cortes, Xiong et al., supplement page 20).

Figure 6 reads two fixed examples directly from [CIR12, days 2–3](data/CTL_CIR12.csv) and [CIR15, days 14–15](data/PRE_CIR15.csv). Mouse 15:00 aligns with model 08:00. Each trace spans 288 five-minute observations. These examples were chosen for their agreement with the original model. Figure 5 uses all 14 mice.

## Reproduce the Licinio traces

The [Figure 1 CSV](data/licinio_7min.csv) contains 206 paired E2 and LH samples for Subject 2 from Licinio et al. (1998), taken seven minutes apart starting at 08:00. It matches the [original Figure 1 input](https://github.com/hollymali/HPG-model/blob/ac3bab41e0e4f34fef61eb3d3a6b9c5076e39a85/meeting16/licinio_7min.csv) exactly.

Keep the two source images at their original resolution. To preview the digitized traces without running simulations or writing files, use `python -B generate_data.py --preview-licinio`.

- **LH** comes from the gray Licinio line on the first day of [Meeting 15 Figure 1B](data/meeting15_figure1.png). This is a second digitization of a plotted reference curve. The script selects pixels with RGB (96, 96, 96), excluding the red model. One day spans columns 181–1176. Row 1423 marks zero and the scale is 84.16 pixels per IU/L.
- **E2** comes from the black curve in the [Meeting 12 estradiol image](data/licinio_e2_source.png). The script selects grayscale values below 128. One day spans columns 287–1145, and rows 826 and 220 mark 0 and 60 pg/mL.

For each column the script takes the median row of the selected pixels. It linearly interpolates those row positions every seven minutes. At 08:00 the axis obscures the line, so the first visible column supplies the starting value. The reconstructed method reproduces the original CSV exactly at eight decimal places. Figure 1 interpolates the paired values onto the model clock for panels A and B and repeats one day of E2 for the three-day spectrum in panel C.

The [Meeting 15 plotting code](https://github.com/hollymali/HPG-model/blob/ac3bab41e0e4f34fef61eb3d3a6b9c5076e39a85/figure1.py) drew its gray LH line using the [earlier image digitizer](https://github.com/hollymali/HPG-model/blob/ac3bab41e0e4f34fef61eb3d3a6b9c5076e39a85/digitize_licinio.py). Sampling that rendered line again accounts for the difference between Meeting 16 LH and the first extraction directly from the paper image.
