# Meeting 17 core temperature

[Panels A and B](fit_c_baseline_retention.pdf) compare rhythm power across groups. The [24-hour temperature figure](temperature_trace.pdf) compares two individual recordings with model day 6. [Model equations and parameters](MODEL.docx) describe both conditions.

## Temperature model

The model uses 22 °C ambient temperature, 0.31 kcal/h basal heat and a maximum estradiol (E₂) heat contribution of 14.5% of basal heat (0.04495 kcal/h). The E₂ half-saturation is 14 pg/mL and the Hill coefficient is 5. Activity runs from 12:00 to 17:00. Pregnancy adds 14 pg/mL E₂ to ovarian estradiol for both hypothalamic feedback and heat production, and lowers the activity heat input to 26.5% of its nonpregnant value.

## Panels A and B

We sampled model days 4–6 after warmup at five-minute intervals. We computed Fourier power at 24, 12, 8, 6 and 4 h. Mouse bars use ratios of group means from all seven mice per group (Cortes, Xiong et al., Table S1, Fig. 1F–G).

- Panel A expresses nonpregnant power relative to 24 h. The root mean square error (RMSE) is 4.03 percentage points across the four nonreference periods.
- Panel B expresses pregnancy power relative to nonpregnant power at each period. RMSE is 1.92 percentage points. The model retains 22.64% of 4 h power in pregnancy. The small nonpregnant denominator (0.0366% of 24 h power) makes this ratio sensitive to the analysis window.

## Individual traces

We advanced both mouse recordings by seven clock hours. Mouse 15:00 maps to model 08:00, and mouse 19:00 maps to the start of model activity at 12:00. This alignment was selected after comparing shifts.

| Group | Mouse | Recording days | RMSE |
| --- | --- | --- | --- |
| Nonpregnant | CIR12 | 2–3 | 0.596 °C |
| Late pregnancy | CIR15 | 14–15 | 0.439 °C |

For each group we chose the complete 24-hour window with the lowest RMSE against model day 6. The search covered all control days (153 windows) and pregnancy days 14–17 (21 windows). Each trace contains 288 consecutive five-minute observations without smoothing, rescaling or offsets. These examples describe the selected windows. The group comparisons use all mice independently of this selection.

## Reproduce the figures

From the repository root, run the following commands. The [Meeting 16 instructions](../meeting16/README.md) include the dependencies for both meetings.

```sh
python -m pip install numpy matplotlib numba
python -B meeting17/temperature_comparison_panels.py
```

This rebuilds both PDFs from the model and [ivy.json](ivy.json), with no saved model output, Git history or CSV files required. Use `--trace-only` for just the 24-hour comparison.

- [ivy.json](ivy.json) contains the five plotted powers for each of 14 mice and 288 observed temperatures for each of the two selected windows. The measurements match the [published inputs](https://github.com/hollymali/HPG-model/tree/ac3bab41e0e4f34fef61eb3d3a6b9c5076e39a85/meeting17). The two example windows stay fixed during a standard build.
- To repeat the search across mice, add `--mouse-zip path/to/archive.zip`. The script reads Ivy’s original recordings directly from the ZIP and writes only PDFs. The group bars always use all 14 mice. If you change the model or clock alignment, repeat the search before claiming a new best fit.
- [TEMPERATURE_MODEL.py](TEMPERATURE_MODEL.py) sets heat inputs and integrates temperature. [mouse_traces.py](mouse_traces.py) selects and checks individual windows. [temperature_comparison_panels.py](temperature_comparison_panels.py) computes the two power ratios and draws both figures.
