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
- `licinio_direct_7min.csv` contains the two traces digitized from the paper. `fft_power.csv` contains the three-day E2 power comparisons. The FFT uses seven-minute samples and excludes the closing endpoint. [rhythm_fft.py](rhythm_fft.py) sums power within ±10% of each target period.
- `steepness_grid.csv`, `scn_sweep.csv` and `sleep_sweep.csv` store raw power for 42 days. Figures 2 and 4 share the 6,561 steepness pairs. Figure 4 measures each nighttime peak above the higher of its two neighboring troughs at full resolution. An extra day supplies the final trough.

### Temperature · Figures 5–6

`python -B generate_temp_data.py` runs the temperature model and saves `model_temperature.csv` and `rhythm_power.csv`. It samples model days 4–6 every five minutes and uses the exact FFT bins for 24, 12, 8, 6 and 4 hours.

Figure 5 averages [mouse power](data/mouse_power.csv) across seven mice per group. Panel A compares nonpregnant power with 24-hour power. Panel B shows pregnancy power as a percentage of nonpregnant power at each period. [Table S1, Fig. 1F–G](data/table_s1_power.pdf) is included for reference (Cortes, Xiong et al., supplement page 20).

Figure 6 reads two fixed examples directly from [CIR12, days 2–3](data/CTL_CIR12.csv) and [CIR15, days 14–15](data/PRE_CIR15.csv). Mouse 15:00 aligns with model 08:00. Each trace spans 288 five-minute observations. These examples were chosen for their agreement with the original model. Figure 5 uses all 14 mice.

## Licinio data and Figure 1

[Figure 1](figure1.pdf) uses the [archived seven-minute samples](data/licinio_7min.csv) for panels A and B. The generator leaves this file untouched. Its LH series was previously sampled from the gray line in Meeting 15 Figure 1B. The line width and pixel grid changed the values slightly.

For analysis, use the [direct digitization](data/licinio_direct_7min.csv). [generate_data.py](generate_data.py) reads both traces from Licinio et al. (1998), Subject 2. The 206 times and E2 values match the archived file exactly. The LH values differ by 0.036 IU/L on average in absolute terms, with a maximum difference of 0.320 IU/L. Only E2 enters the three-day spectrum in panel C.

- **LH** comes from the middle panel of the [Licinio Subject 2 image](data/licinio_lh_source.png). The 08:00 ticks span columns 114–350. Rows 513 and 353 mark 0 and 7 IU/L.
- **E2** comes from the [higher-resolution estradiol image](data/licinio_e2_source.png). The 08:00 ticks span columns 287–1145. Rows 826 and 220 mark 0 and 60 pg/mL.

Keep both images at their original resolution. For each trace the generator finds the median row of the dark pixels in each column and interpolates the row positions every seven minutes. At 08:00 the axis obscures the line, so the first clear column supplies the starting value.
