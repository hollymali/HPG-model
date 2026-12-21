# Meeting 17 core temperature

Run these commands from the repo root with NumPy and Matplotlib installed. To redraw the figures from saved data, skip the first command.

```sh
python -B meeting17/generate_temp_data.py
python -B meeting17/figure1.py
python -B meeting17/figure2.py
```

[MODEL.py](MODEL.py) supplies the hormones and [TEMPERATURE_MODEL.py](TEMPERATURE_MODEL.py) calculates temperature. [Model notes](MODEL.docx) describe both conditions. After changing the model, rerun the generator before plotting.

## [Figure 1. Temperature rhythms](fit_c_baseline_retention.pdf)

The generator averages [power values](data/mouse_power.csv) across seven mice per group at 24, 12, 8, 6 and 4 hours. It calculates model power at the exact Fourier bins for days 4–6. Panel A compares each nonpregnant power with 24-hour power. Panel B shows pregnancy power as a percentage of nonpregnant power at each period. Both panels read [rhythm_power.csv](data/rhythm_power.csv).

[Table S1, Fig. 1F–G](data/table_s1_power.pdf) is the reference page from the Cortes, Xiong et al. supplement (page 20). No script reads the PDF.

## [Figure 2. One day of temperature](temperature_trace.pdf)

Figure 2 overlays two fixed examples from the original recordings on day 6 of [model_temperature.csv](data/model_temperature.csv). Each trace starts at mouse 15:00, aligned to model 08:00, and spans 288 five-minute samples.

| Condition | Recording | Days |
| --- | --- | --- |
| Nonpregnant | [CTL_CIR12.csv](data/CTL_CIR12.csv) | 2–3 |
| Late pregnancy | [PRE_CIR15.csv](data/PRE_CIR15.csv) | 14–15 |

These examples were chosen for their agreement with the original model. Figure 1 uses all 14 mice.
