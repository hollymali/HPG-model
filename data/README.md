# Comparison data

## Human E2 and LH

Figure 1 reads [licinio_7min.csv](licinio/licinio_7min.csv), a single
day of digitized Subject 2 data from Licinio et al. (1998). Time is in hours
since 08:00. The other columns are E2 in pg/mL and LH in IU/L. The script
interpolates the seven-minute observations and repeats the same day for
the three-day Fourier comparison.

The [source image](licinio/Licinio_E2_LH.png) is included for reference.
The [earlier digitizer](https://github.com/hollymali/HPG-model/blob/f8315bac6c5d2f40a388746abdf90a9dac619c4a/meeting16/digitize_licinio.py)
produces different values from the supplied CSV. The exact calibration used
to make this CSV has yet to be verified. Use the supplied CSV for Figure 1.

## Mouse core temperature

[Temperature powers](cortes/ivy_temperature_power.csv) are individual
values for seven nonpregnant (CTL) and seven late-pregnant (PRE) mice
from Cortes, Xiong et al., Table S1, Figure 1F–G. Both Figure 5 panels
use ratios of group means. The 4.8-hour column is outside the five
periods selected for this comparison.

[Individual 24-hour traces](cortes/ivy_s11_p16_5.csv) are estimates
digitized from the P16.5 column of Figure S11, page 14 of the supplement.
The median vertical position of each colored line in each pixel column
was calibrated against the axis ticks and interpolated onto a five-minute
grid. Missing edge values use the nearest visible value.

The trace comparison uses the previously selected closest matches, CIR3
for the nonpregnant group and CIR6 for the late-pregnant group. Both are
shown alongside model day 6 at matching Zeitgeber times, with lights on
at ZT0. Neither mouse trace is shifted or rescaled.
