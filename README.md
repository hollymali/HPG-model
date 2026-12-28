# HPG model and core temperature

[MODEL.py](figures/MODEL.py) simulates GnRH, LH and ovarian estradiol (E2). [TEMPERATURE_MODEL.py](figures/TEMPERATURE_MODEL.py) uses E2 and activity to simulate mouse core temperature.

[Hormone and temperature equations, parameters and sources](MODEL.docx)

## Download and run the project

1. Open the [repository on GitHub](https://github.com/hollymali/HPG-model) and select **main**. Click **Code** → **Download ZIP** and extract the ZIP file.
2. In your IDE (for example, VS Code or PyCharm), open the extracted folder that contains `requirements.txt`, the `figures/` folder of Python scripts and the `data/` folder. Keep these files and folders together so the scripts can find the data.
3. Install [Python](https://www.python.org/downloads/) if needed, then select your Python interpreter in the IDE. Use Python 3.12 or newer. The example below was tested with Python 3.12. We recommend creating a virtual environment so the packages for this project stay separate from your other projects.
4. Open a new terminal in your IDE, using the same Python environment. From the folder containing `requirements.txt`, run this command once per environment to install NumPy, Matplotlib and Joblib.

   ```bash
   python -m pip install -r requirements.txt
   ```

5. Open [figure5.py](figures/figure5.py) and click **Run** in your IDE, or run the following command in the same terminal.

   ```bash
   python figures/figure5.py
   ```

   Open `figures/figure5.pdf` to see the result. Each script saves its PDF locally beside the script and replaces it on the next run. The repository excludes these generated PDFs.

If your terminal uses `python3` or `py` to launch the selected interpreter, use that command in place of `python` throughout this guide.

## Run another figure

Choose a script from the table and run it the same way. **Figures 1–6** use the saved CSV files in [data/](data/), so you can skip the lengthy simulations. **Figure 7** runs its own hormone and temperature simulations. All seven scripts use [plotting.py](figures/plotting.py).

| Figure | Script | What it shows |
| --- | --- | --- |
| 1 | [figure1.py](figures/figure1.py) | Model and Licinio E2 and LH traces, plus three-day E2 power |
| 2 | [figure2.py](figures/figure2.py) | E2 power across steepness, SCN and sleep settings |
| 3 | [figure3.py](figures/figure3.py) | Total E2 and ovarian E2 power with 30 or 100 pg/mL added |
| 4 | [figure4.py](figures/figure4.py) | Nighttime E2 amplitude, ovarian E2 and sensitivity to LH |
| 5 | [figure5.py](figures/figure5.py) | Temperature rhythm power before and during pregnancy |
| 6 | [figure6.py](figures/figure6.py) | Two mouse recordings compared with model day 6 |
| 7 | [figure7.py](figures/figure7.py) | Baseline and menopause core temperature at two E2 half-saturation values |

## Recompute the data for Figures 1–6 (optional)

Run `python figures/generate_data.py` to overwrite the ten generated hormone and temperature CSVs in [data/](data/), then rerun the relevant figure scripts. **The full sweeps can take many hours.**

### Hormones · Figures 1–4

The generator digitizes both hormone traces from one Licinio image and runs the hormone simulations. The sweeps use joblib across all available CPU cores (`n_jobs=-1`).

- `baseline.csv`, `added_e2.csv` and `menopause.csv` cover the first 24 hours after 96 hours of warmup. The interval is 1.5 seconds, from 08:00 to the next 08:00.
- `licinio_7min.csv` contains the observed E2 and LH traces used in Figure 1. `fft_power.csv` contains the three-day E2 power comparisons. The FFT uses seven-minute samples and excludes the closing endpoint. [rhythm_fft.py](figures/rhythm_fft.py) sums power within ±10% of each target period.
- `steepness_grid.csv`, `scn_sweep.csv` and `sleep_sweep.csv` store raw power for 42 days. Figures 2 and 4 share the 6,561 steepness pairs. Figure 4 measures each nighttime peak above the higher of its two neighboring troughs at full resolution. An extra day supplies the final trough.

### Temperature · Figures 5–6

The generator runs the temperature model and saves `model_temperature.csv` and `rhythm_power.csv`. It samples model days 4–6 every five minutes and uses the exact FFT bins for 24, 12, 8, 6 and 4 hours.

Figure 5 averages [mouse power](data/mouse_power.csv) across seven mice per group. Panel A compares nonpregnant power with 24-hour power. Panel B shows pregnancy power as a percentage of nonpregnant power at each period. The mouse power values come from Cortes, Xiong et al. (supplement page 20, Table S1, Fig. 1F–G).

Figure 6 reads two fixed examples directly from [CIR12, days 2–3](data/CTL_CIR12.csv) and [CIR15, days 14–15](data/PRE_CIR15.csv). Mouse 15:00 aligns with model 08:00. Each trace spans 288 five-minute observations. These examples were chosen for their agreement with the original model. Figure 5 uses all 14 mice.

## Reproduce the Licinio traces

[generate_data.py](figures/generate_data.py) reads both traces from [Subject 2 in Licinio et al. (1998)](data/Licinio_E2_LH.png). Keep the image at its original resolution of 441 × 799 pixels.

For both hormones, the generator finds the center of the plotted line in each column by averaging pixel row numbers. It ignores pixels at or above midgray and gives darker pixels more weight.

- **LH** comes from the middle panel. One day spans columns 114–350. Rows 513 and 353 mark 0 and 7 IU/L.
- **E2** comes from the bottom panel. One day spans columns 114.25–351.25. Rows 745.5 and 579 mark 0 and 60 pg/mL. The fractional columns account for the slight tilt of the axis. We selected this alignment by comparing the trace with the earlier high-resolution digitization.

The generator interpolates both curves every seven minutes starting at 08:00. Where the vertical axis obscures the line, it uses the first clear column. Figure 1 uses the [206 paired samples](data/licinio_7min.csv) in panels A and B. Only E2 contributes to the three-day spectrum in panel C.
