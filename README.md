# HPG model and estradiol rhythms

This repository simulates the hypothalamic–pituitary–gonadal (HPG) axis and
examines how ovarian feedback, circadian modulation and sleep shape estradiol
(E2) rhythms. A temperature model extends the simulations to compare
nonpregnant and late-pregnant mice.

**Start with [Figure 1](results/figures/figure1.pdf)** for the baseline E2 and
luteinizing hormone (LH) traces and their comparison with digitized observations.

![Baseline E2 and LH traces and E2 rhythm power](results/figures/figure1.png)

## Reproduce a figure

Run these commands from the repository root in a Python 3.12 environment.
The requirements file lists the NumPy and Matplotlib versions used for testing.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python figure1.py
```

Each script writes PDF and PNG files to [results/figures](results/figures),
replacing the saved copies. The scripts run without a graphical display.

| Command | Analysis | Saved figure |
| --- | --- | --- |
| `python figure1.py` | First day of E2 and LH, plus three-day E2 rhythm power | [Figure 1](results/figures/figure1.pdf) |
| `python figure2.py` | Joint steepness sweep, SCN amplitude and sleep effects | [Figure 2](results/figures/figure2.pdf) |
| `python figure3.py` | Baseline and added E2 at 30 and 100 pg/mL | [Figure 3](results/figures/figure3.pdf) |
| `python figure4.py` | Nighttime E2 excursions, baseline and reduced ovarian sensitivity steepness | [Figure 4](results/figures/figure4.pdf) |
| `python figure5.py` | Core temperature rhythm power and pregnancy retention | [Figure 5](results/figures/figure5.pdf) and [temperature traces](results/figures/temperature_trace.png) |

**Figures 2 and 4 are long computations.** Each evaluates an 81 × 81 grid
of Hill exponents from 1 to 5 in steps of 0.05, with a 42-day measurement
window after warmup. Figure 4 resolves individual peaks at 1.5-second intervals.
Use the linked figures to inspect the results without running the sweeps.

[Input data and provenance](data/README.md) describes the human and mouse
comparisons. [Saved numerical results](results/numerical) include reference
exports for Figures 1, 3 and 4. Those exports are snapshots and are not read
or rewritten by the plotting scripts. Figure 5 regenerates its
[bar values](results/numerical/figure5.csv).

## Endocrine model

[MODEL.py](MODEL.py) contains the solver and baseline parameters in
`REFERENCE`. The [feedback diagram](results/figures/HPG_feedback.pdf)
shows the connections. To run a simulation directly, use

```python
from MODEL import STEP_H, WARMUP_H, simulate_endocrine

trace = simulate_endocrine()
first = round(WARMUP_H / STEP_H)
hours = trace["time_h"][first:] - WARMUP_H
ovarian_e2 = trace["E2"][first:]
lh = trace["LH"][first:]
samples = simulate_endocrine(added_e2=30, for_fft=True)
```

Time is measured in hours from 08:00. Define activation and inhibition as

```math
H(x;K,h)=\frac{x^h}{K^h+x^h},\qquad I(x;K,h)=1-H(x;K,h).
```

The state variables are central regulation $N$, GnRH $G$, LH $L$, ovarian
responsiveness $R$, ovarian E2 $E$ and pulse phase $\phi$. Between pulses,

```math
\begin{aligned}
\dot N &= 1.23 I(E+E_{\rm added};37.92,4.21)-1.14N,\\
\dot G &= -10.94G,\\
\dot L &= 0.65G-2.08L,\\
\dot R &= I(L;0.54,4)-R,\\
\dot E &= 269.3 H(L;0.65,4.94)R-1.91E,\\
\dot\phi &= \frac{60}{(56.01+9.44 I(N;1,3.71))M_{\rm sleep}(t)}.
\end{aligned}
```

The waking pulse period is in minutes. Sleep multiplies the period by
1.60 from 23:00 up to 07:00. Each integer phase crossing adds
$H(N;1,4.5)S(t)$ to GnRH. The suprachiasmatic nucleus (SCN) signal
$S(t)$ is a 24-hour cosine with a minimum of 21 and a peak of 267.4
at midnight. The SCN sweep varies the minimum while holding the peak fixed.

The forward Euler solver evaluates each update at the beginning of a
1.5-second step and counts crossings using the updated phase. The initial
values are $G=0$, $L=3$, $E=15$ and $\phi=0$. The initial $N$ equals its
inhibited production rate and $R$ starts at its inhibitory target.
The default run includes 96 hours of warmup and 72 hours of output.
Full traces include warmup. The FFT mode returns ovarian E2 every seven
minutes after warmup and excludes the endpoint.

## Interpreting the analyses

- **Figure 1** repeats one digitized day on 24-hour boundaries for the three-day
  comparison. The reference contains one day of observations.
- **Figures 1–3** use [rhythm_fft.py](rhythm_fft.py) to sum squared magnitudes
  of the unnormalized real FFT in period bands within ±10% of 1, 2, 4, 8, 12
  and 24 hours. The zero-frequency bin is omitted. Compare raw powers only
  over matching durations and sample intervals. Figure 2 divides by the
  corresponding baseline power. Figure 3 plots total E2 and analyzes ovarian E2.
- **Figure 4** measures nighttime peaks relative to the higher of the two
  neighboring troughs, then divides the median excursion by its baseline value.
- **Figure 5** uses [TEMPERATURE_MODEL.py](TEMPERATURE_MODEL.py). Pregnancy
  adds 14 pg/mL E2 to feedback and heat production and retains 26.5% of the
  noon–17:00 activity heat input. The thermal half-saturation is 14 pg/mL.
  The baseline activity bout has a temperature-equivalent amplitude of 1.9 °C.
  The analysis uses exact 24, 12, 8, 6 and 4 hour Fourier bins on days 4–6
  after warmup, sampled every five minutes. Panel A normalizes nonpregnant
  power to 24-hour power. Panel B divides pregnancy power by nonpregnant
  power at each period.

The original temperature analysis reported root mean square errors of 4.04
percentage points for panel A (excluding the reference bar) and 1.90 for
panel B, weighting each rhythm equally. The pregnancy activity multiplier
was constrained to 20–40%. With activity fixed at 26.5%, varying added E2
from 13.9 to 14.1 pg/mL in 0.001 steps yielded 21.17–25.30% retention at
4 hours.

The 4-hour temperature ratio is sensitive to the analysis window. The
nonpregnant denominator is only 0.037% of 24-hour power on days 4–6.
At +14 pg/mL E2, the reported simulated retention values were 359.40% on
days 1–3, 21.79% on days 4–6 and 940.67% on days 7–9.

## Version history

This layout uses the endocrine model from Meeting 16 and the temperature
extension from Meeting 17. Both use the same endocrine solver.
The [previous snapshot](https://github.com/hollymali/HPG-model/tree/f8315bac6c5d2f40a388746abdf90a9dac619c4a)
preserves the meeting folders, notes and exploratory scripts. Its root
files use the earlier Meeting 15 equations and ±5% FFT bands.
