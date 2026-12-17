# Meeting 17 core temperature

Run `python temperature_comparison_panels.py` with NumPy and Matplotlib installed. The script runs the model, saves the [two-panel figure](fit_c_baseline_retention.png) and [temperature trace](temperature_trace.png), and exports the [bar values](fit_c_baseline_retention.csv).

`MODEL.py` simulates ovarian estradiol. `TEMPERATURE_MODEL.py` adds 14 pg/mL estradiol (E₂) in pregnancy and uses the total for hypothalamic feedback and heat production. The thermal half-saturation is 14 pg/mL in both conditions. Activity runs from noon to 5 pm (ZT4–9, with ZT0 at 8 am). The square bout has a temperature-equivalent amplitude of 1.9 °C before pregnancy. Pregnancy retains 26.5% of that heat input.

## Reading the comparison

The figure uses days 4–6 after warmup, sampled every five minutes. The analysis takes the exact 24, 12, 8, 6 and 4 h Fourier bins in that 72-hour window. Each error below is a root mean square error in percentage points with equal weight per rhythm.

- Panel A compares each nonpregnant rhythm with its own group’s 24 h power. With the reference bar excluded, the error is 4.04 points.
- Panel B compares pregnancy power with nonpregnant power at the same period. The error is 1.90 points. The pregnancy activity multiplier was constrained to 20–40%. We chose the rounded settings for lower sensitivity to small changes in added E₂.

At 26.5% activity, varying added E₂ from 13.9 to 14.1 pg/mL in 0.001 steps gave 21.17–25.30% retention at 4 h. This result depends strongly on the analysis window. With +14 pg/mL, simulated 4 h retention was 359.40% on days 1–3, 21.79% on days 4–6 and 940.67% on days 7–9. The small nonpregnant denominator (0.037% of 24 h power on days 4–6) makes this ratio sensitive to changes in power.

## Mouse data

[Ivy’s mouse powers](ivy_temperature_power.csv) are the individual values for seven nonpregnant (CTL) and seven late-pregnant (PRE) mice from Cortes, Xiong et al., Table S1, Fig. 1F–G.

Both panels use ratios of group means for the mouse data.

The lower two temperature panels use [individual 24 h traces](ivy_s11_p16_5.csv) digitized from the P16.5 column of Figure S11 (page 14 of the supplement). These are estimates from the plotted lines. For each mouse, the median vertical position of the colored line in each pixel column was calibrated against the axis ticks and interpolated onto a five-minute grid. At the edges, the nearest visible value was used if needed.

Both lower panels show model day 6, the final 24 hours of the top panel, at matching Zeitgeber times (ZT0 is lights on). The script uses the previously identified closest matches, CIR3 for the nonpregnant group and CIR6 for the late-pregnant group. Neither trace is shifted or rescaled.
