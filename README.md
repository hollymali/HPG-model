# HPG model and core temperature

[MODEL.py](MODEL.py) simulates GnRH, LH and ovarian estradiol (E2). [TEMPERATURE_MODEL.py](TEMPERATURE_MODEL.py) uses E2 and activity to simulate mouse core temperature.

[Feedback diagram](HPG_feedback.pdf) · [Hormone and temperature equations, parameters and sources](MODEL.docx)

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

`python -B generate_data.py` digitizes the two Licinio images and runs the hormone simulations. The sweeps use joblib across all available CPU cores (`n_jobs=-1`). **The full sweeps can take many hours.**

- `baseline.csv`, `added_e2.csv` and `menopause.csv` cover the first 24 hours after 96 hours of warmup. The interval is 1.5 seconds, from 08:00 to the next 08:00.
- `licinio_7min.csv` contains the observed E2 and LH traces used in Figure 1. `fft_power.csv` contains the three-day E2 power comparisons. The FFT uses seven-minute samples and excludes the closing endpoint. [rhythm_fft.py](rhythm_fft.py) sums power within ±10% of each target period.
- `steepness_grid.csv`, `scn_sweep.csv` and `sleep_sweep.csv` store raw power for 42 days. Figures 2 and 4 share the 6,561 steepness pairs. Figure 4 measures each nighttime peak above the higher of its two neighboring troughs at full resolution. An extra day supplies the final trough.

### Temperature · Figures 5–6

`python -B generate_temp_data.py` runs the temperature model and saves `model_temperature.csv` and `rhythm_power.csv`. It samples model days 4–6 every five minutes and uses the exact FFT bins for 24, 12, 8, 6 and 4 hours.

Figure 5 averages [mouse power](data/mouse_power.csv) across seven mice per group. Panel A compares nonpregnant power with 24-hour power. Panel B shows pregnancy power as a percentage of nonpregnant power at each period. [Table S1, Fig. 1F–G](data/table_s1_power.pdf) is included for reference (Cortes, Xiong et al., supplement page 20).

Figure 6 reads two fixed examples directly from [CIR12, days 2–3](data/CTL_CIR12.csv) and [CIR15, days 14–15](data/PRE_CIR15.csv). Mouse 15:00 aligns with model 08:00. Each trace spans 288 five-minute observations. These examples were chosen for their agreement with the original model. Figure 5 uses all 14 mice.

## Reproduce the Licinio traces

[generate_data.py](generate_data.py) builds [the Figure 1 CSV](data/licinio_7min.csv) from two images of Subject 2 in Licinio et al. (1998). Keep both images at their original resolution. The generator reads no previous CSV or model figure to obtain the observations.

- **LH** comes from the middle panel of [Licinio_E2_LH.png](data/Licinio_E2_LH.png), which also shows leptin and estradiol. The 08:00 ticks span columns 114–350. Rows 513 and 353 mark 0 and 7 IU/L.
- **E2** comes from the [higher-resolution estradiol panel](data/licinio_e2_source.png). The 08:00 ticks span columns 287–1145. Rows 826 and 220 mark 0 and 60 pg/mL.

For each panel the generator finds the median row of dark pixels in each column and interpolates the positions every seven minutes, starting at 08:00. The first clear column supplies the starting value where the vertical axis obscures the line.

### Why Figure 1B uses a second sampling step

The original Figure 1B values include the effect of a 1.3-point line on a 300 dpi grid. To reproduce that trace, `digitize_lh()` applies the same line width and grid to the 206 points from `read_lh_panel()` in memory. It samples the center of the stroke using the historical scale of 84.16 pixels per IU/L. At one crossing, pixel (801, 1138) rounded to the line color in the earlier rendering. The code counts that pixel at 254/255 coverage to preserve the original rounding. This changes one sample by 0.00066 IU/L.

The resulting LH values differ from the first pass by 0.036 IU/L on average in absolute terms. Both panels A and B read the same generated CSV. Only E2 contributes to the three-day spectrum in panel C.
