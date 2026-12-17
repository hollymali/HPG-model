"""Compare Ivy's temperature rhythms with the Meeting 17 model."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import TEMPERATURE_MODEL as thermal

FOLDER = Path(__file__).resolve().parent
PERIODS = np.array([24, 12, 8, 6, 4])
START_HOUR = 72  # Day 4 after warmup
WINDOW_HOURS = 72
COMPARISON_DAY = 6  # Lowest combined error against CIR3 and CIR6 on days 4–6
SAMPLES_PER_HOUR = 12  # One sample every five minutes
IVY_COLOR, MODEL_COLOR = '#087970', '#6847a4'


def ivy_powers():
    """Average the seven mice in each group from Table S1, Fig. 1F–G."""
    with (FOLDER / 'ivy_temperature_power.csv').open(newline='') as file:
        rows = list(csv.DictReader(file))
    control = [[float(row[f'{p:g}h']) for p in PERIODS] for row in rows if row['group'] == 'CTL']
    pregnant = [[float(row[f'{p:g}h']) for p in PERIODS] for row in rows if row['group'] == 'PRE']
    return np.mean(control, axis=0), np.mean(pregnant, axis=0)


def model_temperatures():
    """Keep the 72 hours on days 4–6 after warmup, sampled every five minutes."""
    model = thermal.run(output_h=START_HOUR + WINDOW_HOURS)
    hours = np.arange(WINDOW_HOURS * SAMPLES_PER_HOUR) / SAMPLES_PER_HOUR
    sample_times = START_HOUR + hours
    nonpregnant = np.interp(sample_times, model['hour'], model['cycling_temperature_c'])
    pregnant = np.interp(sample_times, model['hour'], model['pregnant_temperature_c'])
    return hours, nonpregnant, pregnant


def rhythm_power(temperature):
    # In a 72-hour FFT, the bin number is the number of cycles in 72 hours.
    bins = np.rint(WINDOW_HOURS / PERIODS).astype(int)
    return abs(np.fft.rfft(temperature)[bins]) ** 2


def bars(ax, ivy, model, title, ylabel):
    x = np.arange(len(PERIODS))
    for shift, power, color, label in [
        (-.18, ivy, IVY_COLOR, 'Ivy’s mice'),
        (.18, model, MODEL_COLOR, 'Model'),
    ]:
        group = ax.bar(x + shift, power, .32, color=color, label=label)
        labels = ['100%' if value == 100 else f'{value:.2f}%' for value in power]
        ax.bar_label(group, labels=labels, padding=4, fontsize=10)
    ax.set_title(title, loc='left', pad=15, weight='bold')
    ax.set_ylabel(ylabel)
    ax.set_xticks(x, [f'{p:g} h' for p in PERIODS], weight='bold')
    ax.set_axisbelow(True)
    ax.grid(axis='y', color='#dbe4e9')
    ax.spines[['top', 'right', 'left']].set_visible(False)
    ax.tick_params(length=0, pad=7)


def plot_comparison(ivy_strength, model_strength, ivy_retained, model_retained):
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(12, 9.5))
    fig.subplots_adjust(left=.105, right=.97, top=.80, bottom=.13, hspace=.48)
    fig.suptitle('Core temperature rhythms before and during pregnancy',
                 x=.045, y=.965, ha='left', fontsize=20, weight='bold')
    bars(top, ivy_strength, model_strength, 'A    Nonpregnant power relative to 24 h',
         'Power relative to 24 h (log₂ scale)')
    ticks = 100 / 2 ** np.arange(13)
    top.set_yscale('log', base=2)
    top.set_yticks(ticks, [f'{v:.3f}'.rstrip('0').rstrip('.') + '%' for v in ticks])
    top.set_ylim(ticks[-1] / 2, 210)
    top.tick_params(axis="y", labelsize=8)
    bars(bottom, ivy_retained, model_retained, 'B    Power retained in late pregnancy',
         'Power retained')
    bottom.set_yticks(range(0, 26, 5), [f'{v}%' for v in range(0, 26, 5)])
    if max(model_retained) > 25:
        step = 5 * np.ceil(max(model_retained) / 25)
        ticks = np.arange(6) * step
        bottom.set_yticks(ticks, [f'{v:g}%' for v in ticks])
        bottom.set_ylim(0, step * 5.5)
    else:
        bottom.set_ylim(0, 27.5)
    fig.legend(*top.get_legend_handles_labels(), loc='upper left', bbox_to_anchor=(.035, .924),
               ncol=2, frameon=False, fontsize=12)
    fig.text(.965, .892, 'Model · Days 4–6 after warmup', ha='right', fontsize=11)
    fig.text(.045, .061, 'Panel B uses each rhythm’s own nonpregnant baseline. '
             f'The model adds {thermal.PREGNANT_ADDED_E2:g} pg/mL E₂ and uses '
             f'{thermal.PREGNANT_ACTIVITY_MULTIPLIER:.1%} activity heat in pregnancy.', fontsize=10)
    fig.text(.045, .036, f'Thermal half-saturation is {thermal.E2_HEAT_HALF_PG_ML:g} pg/mL. '
             'Mouse data from Cortes, Xiong et al., Table S1 (7 mice per group).', fontsize=10)
    for ext in ('png', 'pdf'):
        fig.savefig(FOLDER / f'fit_c_baseline_retention.{ext}', dpi=180)
    plt.close(fig)


def plot_temperature_trace(hours, nonpregnant, pregnant):
    traces = np.genfromtxt(FOLDER / 'ivy_s11_p16_5.csv', delimiter=',', names=True)
    zt = traces['zt_min'] / 60
    start = (COMPARISON_DAY - 1) * 24
    selected = (START_HOUR + hours >= start) & (START_HOUR + hours < start + 24)
    if selected.sum() != len(zt) or not np.allclose(START_HOUR + hours[selected] - start, zt):
        raise ValueError('Mouse and model samples must align by Zeitgeber time')

    fig, axes = plt.subplots(3, 1, figsize=(12, 11.5), sharey=True)
    fig.subplots_adjust(left=.078, right=.975, top=.94, bottom=.105, hspace=.52)
    top = axes[0]
    title_style = dict(loc='left', fontsize=14, weight='bold', pad=14)
    top.set_title('Model core temperature on days 4–6', **title_style)
    for day in range(0, WINDOW_HOURS, 24):
        for start_h, end_h, _ in thermal.ACTIVITY_BOUTS_ZT:
            top.axvspan(day + start_h, day + end_h, color=IVY_COLOR, alpha=.10,
                        label='Noon–5 pm activity' if day == 0 else None)
            if day == 0:
                axes[1].axvspan(start_h, end_h, color=IVY_COLOR, alpha=.10)
                if thermal.PREGNANT_ACTIVITY_MULTIPLIER > 0:
                    axes[2].axvspan(start_h, end_h, color=IVY_COLOR, alpha=.10)
    top.plot(hours, nonpregnant, color=IVY_COLOR, label='Nonpregnant')
    top.plot(hours, pregnant, color=MODEL_COLOR, label='Late pregnancy')
    top.set(xlabel='Hours since 8 am on day 4', xlim=(0, WINDOW_HOURS),
            xticks=np.arange(0, WINDOW_HOURS + 1, 12))

    for ax, column, mouse_label, title, model, color in [
        (axes[1], 'CTL_CIR3', 'CIR3, same-day control for P16.5',
         'Nonpregnant', nonpregnant, IVY_COLOR),
        (axes[2], 'PRE_CIR6', 'CIR6, pregnancy day 16.5 (P16.5)',
         'Late pregnancy', pregnant, MODEL_COLOR),
    ]:
        ax.set_title(title, **title_style)
        ax.plot(zt, model[selected], color=color, lw=2, label=f'Model day {COMPARISON_DAY}')
        ax.plot(zt, traces[column], color='#c15824', lw=1.45, label=f'Ivy’s mouse {mouse_label}')
        ax.set(xlabel='Zeitgeber time (h)', xlim=(0, 24), xticks=np.arange(0, 25, 4))

    for ax in axes:
        ax.set_ylabel('Core temperature (°C)')
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='#dbe4e9')
        ax.spines[['top', 'right']].set_visible(False)
        ax.legend(loc='lower right', bbox_to_anchor=(1, 1.035), borderaxespad=0,
                  frameon=False, ncol=2, fontsize=11)
    fig.text(.078, .04, 'Mouse traces digitized from Cortes, Xiong et al., Fig. S11 '
             '(P16.5 and same-day controls).', fontsize=10)
    fig.savefig(FOLDER / 'temperature_trace.png', dpi=180)
    plt.close(fig)


def main():
    ivy_control, ivy_pregnant = ivy_powers()
    hours, nonpregnant, pregnant = model_temperatures()
    model_control = rhythm_power(nonpregnant)
    model_pregnant = rhythm_power(pregnant)

    # Panel A divides the nonpregnant powers by the 24 h power.
    ivy_strength = 100 * ivy_control / ivy_control[0]
    model_strength = 100 * model_control / model_control[0]
    # Panel B divides pregnant by nonpregnant power at each period.
    ivy_retained = 100 * ivy_pregnant / ivy_control
    model_retained = 100 * model_pregnant / model_control

    plot_comparison(ivy_strength, model_strength, ivy_retained, model_retained)
    plot_temperature_trace(hours, nonpregnant, pregnant)
    columns = np.column_stack([PERIODS, ivy_strength, model_strength, ivy_retained, model_retained])
    header = ('period_h,ivy_nonpregnant_pct_of_24h,model_nonpregnant_pct_of_24h,'
              'ivy_retained_pct,model_retained_pct')
    np.savetxt(FOLDER / 'fit_c_baseline_retention.csv', columns, delimiter=',',
               fmt='%.15g', comments='', header=header)


if __name__ == '__main__':
    main()
