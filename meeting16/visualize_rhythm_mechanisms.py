"""Explore the 2 h and 12 h E2 rhythms.

The default PDF shows four views of the baseline. Use --interactive to compare
sleep, SCN drive and pulse settings with or without fixed ovarian sensitivity.
"""

import argparse
import itertools
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.widgets import CheckButtons, RadioButtons
from scipy.ndimage import gaussian_filter1d
from scipy.signal import lfilter

import MODEL as model
from rhythm_fft import SAMPLE_MINUTES, band_power, fft_power

# Each case changes one baseline setting.
SCN_MIN = model.REFERENCE["scn_min"]
AMPLITUDE_EXPONENT = model.REFERENCE["n_amplitude_exponent"]
CASES = {
    "Baseline": {},
    "SCN minimum 0.5×": {"scn_min": SCN_MIN / 2},
    "SCN minimum 2×": {"scn_min": SCN_MIN * 2},
    "Constant SCN drive": {"constant_scn": True},
    "High GnRH steepness": {"n_amplitude_exponent": AMPLITUDE_EXPONENT * 2},
    "Low GnRH steepness": {"n_amplitude_exponent": AMPLITUDE_EXPONENT / 2},
    # Double the interval during sleep relative to the waking interval.
    "Sleep 2.0×": {"sleep_multiplier": 2.0},
}
FIXED_R = 0.229  # Experimental clamp only. Baseline R evolves in MODEL.py.
DAYS = 8
PROFILE_STEP_MIN = 5
POINTS_PER_DAY = 24 * 60 // PROFILE_STEP_MIN

# Show 11:00–19:00 on the second retained day, then sleep through one hour after waking.
START_CLOCK = int(model.START_CLOCK_H + model.WARMUP_H) % 24
DAY_START_H = model.WARMUP_H + 24 + (11 - START_CLOCK) % 24
DAY_END_H = DAY_START_H + 8
SLEEP_DURATION = (model.SLEEP_END_CLOCK_H - model.SLEEP_START_CLOCK_H) % 24
NIGHT_START_H = DAY_END_H + (model.SLEEP_START_CLOCK_H - 19) % 24
NIGHT_END_H = NIGHT_START_H + SLEEP_DURATION + 1
BLUE, GREEN, RED = "#1c5885", "#087d71", "#a34e74"


def replay_ovary(trace, params, window, step, fixed_r):
    """Replay the same LH with R held constant. The replay does not feed back into N."""
    lh = trace["LH"]
    exponent = params["activation_exponent"]
    activation = lh**exponent / (params["activation_midpoint"] ** exponent + lh**exponent)

    # Weight R by LH activation to preserve average secretion in the replay.
    if fixed_r is None:
        fixed_r = np.average(trace["R"][window], weights=activation[window])
    production = params["production_scale"] * activation * fixed_r

    # lfilter implements the Euler recurrence E[i+1] = decay * E[i] + step * production[i].
    decay = 1 - params["e2_decay"] * step
    replay, _ = lfilter([0, step], [1, -decay], production, zi=[trace["E2"][0]])
    return replay


def pulse_events(trace, params):
    """Return time, N and jump size immediately before each GnRH pulse."""
    # A pulse occurs when the phase crosses an integer.
    indices = np.flatnonzero(np.diff(np.floor(trace["phi"])))
    times = trace["time_h"][indices]
    n = trace["N"][indices]
    drive = n ** params["n_amplitude_exponent"]
    jumps = trace["SCN"][indices] * (drive / (1 + drive))
    keep = (times >= DAY_START_H) & (times <= NIGHT_END_H)
    return np.column_stack((times, n, jumps))[keep]


def find_triplet(events, e2, step):
    """Find the clearest strong–weak–strong sequence in the daytime example."""
    # Each pair of consecutive pulses bounds one E2 peak.
    daytime = events[events[:, 0] <= DAY_END_H]
    triplets = []
    for i in range(len(daytime) - 3):
        pulses = daytime[i : i + 4]
        bounds = np.rint(pulses[:, 0] / step).astype(int)
        peaks = np.array(
            [left + np.argmax(e2[left:right]) for left, right in itertools.pairwise(bounds)]
        )
        height = e2[peaks]
        strengths = pulses[:3, 2]
        outer_strength = min(strengths[0], strengths[2])
        dip = outer_strength - strengths[1]
        # Require a 15% pulse dip, a 1 pg/mL E2 dip and outer peaks 1.8–2.3 h apart.
        if (
            dip >= 0.15 * outer_strength
            and min(height[0], height[2]) - height[1] >= 1
            and 1.8 <= (peaks[-1] - peaks[0]) * step <= 2.3
        ):
            triplets.append((dip, pulses[:3, 0], peaks * step, height))
    return max(triplets, key=lambda triplet: triplet[0], default=None)


def run_case(settings):
    """Run one condition and reduce it to the data needed by the four views."""
    params = model.REFERENCE | settings
    trace = model.simulate_endocrine(output_h=24 * DAYS, **settings)
    hour, lh, e2 = trace["time_h"], trace["LH"], trace["E2"]
    step = model.STEP_H
    start = round(model.WARMUP_H / step)
    window = slice(start, -1)  # Drop warmup and the duplicated closing clock time.

    # A closed-loop clamp changes the simulation itself. The replay holds LH unchanged.
    fixed_r = settings.get("fixed_r")
    r = trace["R"] if fixed_r is None else np.full_like(lh, fixed_r)
    replay = replay_ovary(trace, params, window, step, fixed_r)
    scn = trace["SCN"] / params["scn_max"]
    events = pulse_events(trace, params)

    # Use one-minute samples for pulse plots and five-minute samples for daily profiles.
    minute = round(1 / 60 / step)
    day = slice(round(DAY_START_H / step), round(DAY_END_H / step) + 1, minute)
    night = slice(round(NIGHT_START_H / step), round(NIGHT_END_H / step) + 1, minute)
    profile_window = slice(start, -1, round(PROFILE_STEP_MIN / 60 / step))

    def daily_mean(values):
        return values[profile_window].reshape(DAYS, POINTS_PER_DAY).mean(axis=0)

    # The power footer uses the same seven-minute samples and period bands as Figure 1.
    samples = e2[start : -1 : round(SAMPLE_MINUTES / 60 / step)]
    periods, power = fft_power(samples)
    p2, p12 = band_power(periods, power, target_periods=(2, 12))
    return {
        "start_clock_h": model.START_CLOCK_H,
        "triplet": find_triplet(events, e2, step),
        "events": events,
        "time": hour[day],
        "e2": e2[day],
        "lh": lh[day],
        "r": r[day],
        "pulse_panel_scn": scn[day],
        "overnight_time": hour[night],
        "overnight_e2": e2[night],
        "overnight_lh": lh[night],
        "profile": daily_mean(e2),
        "lh_profile": daily_mean(lh),
        "r_profile": daily_mean(r),
        "scn": scn[profile_window][:POINTS_PER_DAY],
        "fft_time": hour[profile_window] - hour[start],
        "fft_trace": e2[profile_window],
        "fft_lh": lh[profile_window][:POINTS_PER_DAY],
        "fft_replay": replay[profile_window],
        "p2": p2,
        "p12": p12,
        "mean_e2": e2[window].mean(),
    }


def harmonic(profile):
    """Extract the twice-per-day component of the clock-averaged profile."""
    frequency = np.fft.rfft(profile)
    amplitude = 2 * abs(frequency[2]) / len(profile)
    phase = np.angle(frequency[2])
    time = np.arange(len(profile)) * 24 / len(profile)
    return amplitude * np.cos(2 * np.pi * time / 12 + phase), amplitude


def fft_waves(time, values, strongest=False):
    """Find one FFT component near each target and express its phase as a delay."""
    if len(time) < 3 or not (np.isfinite(time).all() and np.isfinite(values).all()):
        raise ValueError("The trace needs at least three finite time and value samples.")
    intervals = np.diff(time)
    step = intervals.mean()
    if step <= 0 or not np.allclose(intervals, step, rtol=1e-4, atol=1e-8):
        raise ValueError("Time in hours must be increasing and evenly spaced.")
    if len(time) * step < 12 or step >= 1:
        raise ValueError("Use at least 12 hours of samples spaced less than one hour apart.")

    centered = values - values.mean()
    coefficients = np.fft.rfft(centered)
    frequencies = np.fft.rfftfreq(len(time), step)
    # Exclude DC and, for even-length traces, the Nyquist bin.
    positive = np.arange(1, len(frequencies) - (len(time) % 2 == 0))
    waves = []
    for target in (2, 12):
        nearby = positive[
            (frequencies[positive] >= 1 / (target * 1.1))
            & (frequencies[positive] <= 1 / (target * 0.9))
        ]
        if strongest and nearby.size:
            index = nearby[np.argmax(abs(coefficients[nearby]))]
        else:
            index = positive[np.argmin(abs(frequencies[positive] - 1 / target))]
        period = 1 / frequencies[index]
        amplitude = 2 * abs(coefficients[index]) / len(time)
        negligible = amplitude <= 32 * np.finfo(float).eps * np.max(abs(centered))
        delay = None if negligible else -np.angle(coefficients[index]) * period / (2 * np.pi)
        waves.append((period, amplitude, delay))
    return waves


def draw_fft(axes, time, values, name, units, strongest):
    """Draw two individual frequency components and their sum plus the original mean."""
    waves = fft_waves(time, values, strongest)
    elapsed = time - time[0]
    reconstructed = np.full(elapsed.shape, values.mean())
    for ax, (period, amplitude, delay), target, color in zip(
        axes[:2], waves, (2, 12), (RED, GREEN)
    ):
        phase_text = "phase undefined" if delay is None else f"shift {delay * 60:+.1f} min"
        wave = (
            np.zeros_like(elapsed)
            if delay is None
            else amplitude * np.cos(2 * np.pi * (elapsed - delay) / period)
        )
        reconstructed += wave
        ax.plot(elapsed, wave, color=color, lw=1.8)
        ax.axhline(0, color="#aab8c3", lw=0.7)
        ax.set_title(
            f"{target} h target   •   FFT period {period:.3g} h   •   "
            f"amplitude {amplitude:.3g} {units}   •   {phase_text}",
            loc="left",
            fontsize=10,
        )
        ax.set_ylabel(units)
        ax.tick_params(labelbottom=False)
    overlay = axes[2]
    overlay.plot(elapsed, values, color="#879aa8", label=name, lw=1.15)
    overlay.plot(elapsed, reconstructed, color=BLUE, label="Two waves + trace mean", lw=1.8)
    overlay.set_xlabel("Hours since first sample")
    overlay.set_ylabel(units)
    overlay.legend(loc="upper right", frameon=False, fontsize=9)
    for ax in axes:
        ax.set_xlim(0, min(24, elapsed[-1]))
        ax.grid(axis="y", alpha=0.22)


def daytime_note(name):
    """Explain what to look for in the selected daytime experiment."""
    if name == "Constant SCN drive":
        return (
            "SCN drive is fixed at its\ndaily mean. Sleep timing\n"
            "and E2 feedback are active.\nCompare with baseline pulses."
        )
    if "SCN" in name:
        return (
            "Changing SCN minimum shifts\nwaking drive. Compare the\n"
            "pulse sizes and the E2 trace\nwith the baseline in gray."
        )
    if "steepness" in name:
        return (
            "Compare pulse sizes at\nnearby N values. Higher\n"
            "steepness makes GnRH gain\nmore sensitive to N near 1."
        )
    return (
        "A weak pulse between two\nstrong pulses can produce\n"
        "a ~2 h E2 cycle.\n\nFlat R changes the ovarian\n"
        "response. E2 still feeds\nback to GnRH."
    )


def show(results):
    """Build the controls once. Changing a selection only redraws existing results."""
    dynamic_baseline = results["Baseline", False]
    fig = plt.figure(figsize=(14, 9.6), facecolor="#f7f9fb")
    manager = fig.canvas.manager
    if manager is not None:
        manager.set_window_title("Meeting 16 | E2 rhythm mechanisms")
    grid = fig.add_gridspec(4, 1, left=0.32, right=0.95, bottom=0.14, top=0.86, hspace=0.42)
    axes = [fig.add_subplot(grid[i]) for i in range(4)]
    fig.text(0.045, 0.944, "E2 rhythm mechanisms", fontsize=24, weight="bold", color="#203747")
    fig.text(
        0.048,
        0.898,
        "Meeting 16  /  GnRH, LH and ovarian responsiveness",
        fontsize=12,
        color="#526575",
    )
    panels = fig.add_axes([0.047, 0.64, 0.22, 0.19], facecolor="#eef4f7")
    panels.set_title("Experiment", loc="left", weight="bold", pad=8)
    labels = (
        "2 h | Daytime pulses",
        "2 h | Overnight spacing",
        "12 h | Daily waveform",
        "FFT | 2 h and 12 h waves",
    )
    view = RadioButtons(panels, labels, activecolor=BLUE)
    params = fig.add_axes([0.047, 0.328, 0.22, 0.247], facecolor="#eef4f7")
    params.set_title("Model run", loc="left", weight="bold", pad=8)
    condition = RadioButtons(params, tuple(CASES), activecolor=GREEN)
    toggle_axes = fig.add_axes([0.047, 0.250, 0.22, 0.048], facecolor="#eef4f7")
    hold_r = CheckButtons(toggle_axes, [f"Hold R constant ({FIXED_R})"], [False])
    fft_controls_ax = fig.add_axes([0.047, 0.141, 0.22, 0.086], facecolor="#eef4f7")
    fft_controls = CheckButtons(
        fft_controls_ax, ["Strongest nearby bins", "Use same-LH R replay"], [False, False]
    )
    notes = fig.text(0.046, 0.116, "", fontsize=10.5, color="#354d5f", va="top", linespacing=1.5)
    footer = fig.text(0.32, 0.057, "", fontsize=10, color="#526575", va="top")

    def clean():
        for ax in axes:
            ax.clear()
            ax.spines[["top", "right"]].set_visible(False)
            ax.grid(axis="y", alpha=0.22)

    def powers(data, name):
        """Use the dynamic baseline for every power ratio, even when R is fixed."""
        p2 = data["p2"] / dynamic_baseline["p2"]
        p12 = data["p12"] / dynamic_baseline["p12"]
        return f"{name}   •   2 h power {p2:.2f}×   •   12 h power {p12:.2f}×"

    def plot_lh(ax, x, selected, reference, name, fixed):
        if name != "Baseline" or fixed:
            ax.plot(x, reference, color="#879aa8", lw=1.4, label="Baseline")
        label = f"{name} (Hold R)" if fixed else name
        ax.plot(x, selected, color=RED, lw=1.7, label=label)
        ax.set_ylabel("LH")
        ax.legend(loc="upper right", frameon=False, fontsize=9)

    def pulse_panel(data, name, overnight, fixed):
        """Compare daytime pulse sizes or overnight pulse intervals on the model clock."""
        baseline = results["Baseline", fixed]
        start, end = (NIGHT_START_H, NIGHT_END_H) if overnight else (DAY_START_H, DAY_END_H)
        duration = end - start
        prefix = "overnight_" if overnight else ""
        hours = data[prefix + "time"] - start
        events = data["events"]
        events = events[(events[:, 0] >= start) & (events[:, 0] <= end)]
        e2, lh_ax, pulse, control = axes
        plot_lh(
            lh_ax,
            hours,
            data[prefix + "lh"],
            dynamic_baseline[prefix + "lh"],
            name,
            fixed,
        )
        if name != "Baseline":
            e2.plot(
                baseline[prefix + "time"] - start,
                baseline[prefix + "e2"],
                color="#879aa8",
                lw=1.2,
                alpha=0.75,
                label="Baseline",
            )
        if fixed:
            dynamic = results[name, False]
            e2.plot(
                dynamic[prefix + "time"] - start,
                dynamic[prefix + "e2"],
                color=GREEN,
                lw=1.35,
                ls="--",
                label="Same setting, dynamic R",
            )
        e2.plot(hours, data[prefix + "e2"], color=BLUE, lw=2, label="Fixed R" if fixed else name)
        e2.set_ylabel("Ovarian E2 (pg/mL)")
        e2.legend(loc="upper right", frameon=False)
        if name != "Baseline":
            other = baseline["events"]
            other = other[(other[:, 0] >= start) & (other[:, 0] <= end)]
            pulse.vlines(
                other[:, 0] - start,
                0,
                other[:, 2],
                color="#aab8c3",
                lw=1.5,
                label="Baseline pulses",
            )
            pulse.legend(loc="upper left", frameon=False, fontsize=9)
        pulse.vlines(events[:, 0] - start, 0, events[:, 2], color=RED, lw=2)
        pulse.scatter(events[:, 0] - start, events[:, 2], color=RED, s=15)
        pulse.set_ylabel("GnRH pulse size")
        if overnight:
            intervals = np.diff(events[:, 0]) * 60
            centers = (events[:-1, 0] + events[1:, 0]) / 2 - start
            control.plot(centers, intervals, "o-", color=GREEN)
            control.axhline(120, color="#526575", ls="--", label="120 min")
            control.set_ylabel("GnRH interval (min)")
            control.legend(frameon=False)
            message = "Sleep acts directly on the\nGnRH pulse interval. Use\nSleep 2.0× to see actual\n~2 h pulse spacing."
        else:
            control.plot(hours, data["r"], color=GREEN, lw=2, label="Ovarian R")
            control.scatter(events[:, 0] - start, events[:, 1], color=RED, s=16, label="N at pulse")
            control.plot(hours, data["pulse_panel_scn"], color=BLUE, ls="--", label="SCN / peak")
            if "SCN" in name:
                control.plot(
                    hours,
                    baseline["pulse_panel_scn"],
                    color="#879aa8",
                    ls=":",
                    label="Baseline SCN",
                )
            control.set_ylabel("R, N and relative SCN")
            control.legend(frameon=False, loc="upper left", ncol=2)
            if data["triplet"] is not None:
                _, pulse_times, peak_times, heights = data["triplet"]
                e2.scatter(peak_times - start, heights, facecolor="white", edgecolor=BLUE, zorder=4)
                for pulse_time, word in zip(pulse_times, ("Strong", "Weak", "Strong")):
                    strength = events[np.argmin(abs(events[:, 0] - pulse_time)), 2]
                    pulse.annotate(
                        word,
                        (pulse_time - start, strength),
                        xytext=(0, 5),
                        textcoords="offset points",
                        ha="center",
                        fontsize=8,
                    )
                pulse.set_ylim(top=max(pulse.get_ylim()[1], events[:, 2].max() * 1.16))
                minutes = (peak_times[-1] - peak_times[0]) * 60
                e2.set_title(f"Marked E2 peak to peak: {minutes:.0f} min", loc="left", fontsize=10)
            message = daytime_note(name)
        ticks = np.arange(duration + 1)
        start_clock = data["start_clock_h"] + start
        clock_labels = [f"{round(start_clock + t) % 24:02d}:00" for t in ticks]
        for ax in axes:
            ax.set_xlim(0, duration)
            ax.set_xticks(ticks, clock_labels)
        for ax in axes[:-1]:
            ax.tick_params(labelbottom=False)
        axes[-1].set_xlabel("Model clock time")
        notes.set_text(message)
        footer.set_text(
            powers(data, name)
            + "\nPower relative to dynamic-R baseline."
            + f" Eight days, sampled every {SAMPLE_MINUTES} min."
        )

    def daily_panel(data, name, fixed):
        """Compare clock-time averages with the unsmoothed 12 h component."""
        baseline = results["Baseline", fixed]
        x = np.arange(POINTS_PER_DAY) * PROFILE_STEP_MIN / 60
        e2, lh_ax, responsiveness, shape = axes
        plot_lh(lh_ax, x, data["lh_profile"], dynamic_baseline["lh_profile"], name, fixed)
        profile = data["profile"]
        dynamic = results[name, False]
        # Apply the same circular smoothing to the selected and baseline displays.
        displayed_e2 = gaussian_filter1d(profile, 8, mode="wrap")
        e2.plot(
            x,
            displayed_e2,
            color=BLUE,
            lw=2,
            label="Fixed R, closed loop" if fixed else "Closed-loop E2",
        )
        if name != "Baseline":
            e2.plot(
                x,
                gaussian_filter1d(baseline["profile"], 8, mode="wrap"),
                color="#879aa8",
                lw=1,
                label="Baseline closed-loop E2",
            )
        e2.legend(loc="upper right", frameon=False, fontsize=9)
        e2.set_ylabel("Ovarian E2 (pg/mL)")
        responsiveness.plot(x, data["r_profile"], color=GREEN, lw=2, label="Ovarian R")
        if name != "Baseline" or fixed:
            baseline_r = dynamic_baseline["r_profile"]
            responsiveness.plot(
                x, baseline_r, color=GREEN, lw=1.5, ls="-.", alpha=0.78, label="Baseline ovarian R"
            )
        responsiveness.plot(x, data["scn"], color=RED, lw=1.6, label="SCN / peak SCN")
        if "SCN" in name:
            responsiveness.plot(x, baseline["scn"], color="#879aa8", ls=":", label="Baseline SCN")
        responsiveness.set_ylabel("Responsiveness /\nrelative SCN")
        responsiveness.legend(frameon=False, fontsize=9, loc="upper left")
        full12, amp = harmonic(profile)
        shape.plot(x, full12, color=BLUE, lw=2, label=f"Closed loop | {amp:.2f} pg/mL")
        if name != "Baseline":
            base12, base_amp = harmonic(baseline["profile"])
            shape.plot(x, base12, color="#879aa8", lw=1, label=f"Baseline | {base_amp:.2f} pg/mL")
        # Locate the four six-hour clock marks relative to the first retained sample.
        comparison_hours = np.sort((np.arange(0, 24, 6) - START_CLOCK) % 24)
        indices = comparison_hours * 60 // PROFILE_STEP_MIN
        for ax, values in ((e2, displayed_e2), (shape, full12)):
            ax.scatter(
                comparison_hours,
                values[indices],
                s=58,
                facecolors="none",
                edgecolors=BLUE,
                linewidths=1.7,
                zorder=5,
            )
        shape.axhline(0, color="#b2bdc4", lw=0.8)
        shape.set_ylabel("12 h E2 component\n(pg/mL)")
        shape.legend(frameon=False, fontsize=9, loc="upper left")
        ticks = np.unique([0, *comparison_hours, 24])
        clock_labels = [f"{(START_CLOCK + t) % 24:02d}:00" for t in ticks]
        sleep_start = (model.SLEEP_START_CLOCK_H - START_CLOCK) % 24
        for ax in axes:
            ax.set_xlim(0, 24)
            ax.set_xticks(ticks, clock_labels)
            # If the plotted day starts during sleep, shade both ends of the axis.
            ax.axvspan(sleep_start, sleep_start + SLEEP_DURATION, color="#eaf0f5", zorder=0)
            if sleep_start + SLEEP_DURATION > 24:
                ax.axvspan(0, sleep_start + SLEEP_DURATION - 24, color="#eaf0f5", zorder=0)
            for hour in comparison_hours:
                ax.axvline(
                    hour, color="#657988", linestyle="--", linewidth=1, alpha=0.65, zorder=1.5
                )
        for ax in axes[:-1]:
            ax.tick_params(labelbottom=False)
        shape.set_xlabel("Model clock time")
        if fixed:
            notes.set_text(
                "Fixed R is used for the whole\nclosed-loop simulation.\n"
                "Compare SCN settings with\nR fixed, then uncheck Hold R."
            )
            footer.set_text(
                powers(data, name)
                + "\nPower relative to dynamic-R baseline."
                + f" Mean E2 {data['mean_e2']:.1f} vs {dynamic['mean_e2']:.1f} pg/mL "
                "with dynamic R at this setting."
            )
        else:
            notes.set_text(
                "The R panel compares\novarian responsiveness with\n"
                "the dynamic-R baseline.\nShading indicates sleep."
            )
            footer.set_text(
                powers(data, name) + "\nPower relative to dynamic-R baseline. "
                "The top panel alone is smoothed for display."
            )

    def fft_panel(data, name, fixed):
        """Draw the two waves and the LH trace for the same condition."""
        strongest, replay = fft_controls.get_status()
        values = data["fft_replay"] if replay else data["fft_trace"]
        source = "Same-LH R replay" if replay else "Ovarian E2"
        draw_fft(axes[:3], data["fft_time"], values, source, "pg/mL", strongest)
        axes[2].set_xlabel("")
        axes[2].tick_params(labelbottom=False)
        lh_ax = axes[3]
        plot_lh(
            lh_ax,
            data["fft_time"][: len(data["fft_lh"])],
            data["fft_lh"],
            dynamic_baseline["fft_lh"],
            name,
            fixed,
        )
        lh_ax.set_xlim(axes[2].get_xlim())
        lh_ax.set_xlabel("Hours since first sample")
        notes.set_text("FFT uses all eight days.\nThe plot opens on day one.")
        footer.set_text(
            f"{name}   •   {'Fixed R' if fixed else 'Dynamic R'} model run. "
            f"Positive shift = peak delayed from the first sample ({START_CLOCK:02d}:00).\n"
            "Strongest nearby bins uses the ±10% period bands when available. "
            "These waves represent individual bins."
        )

    def redraw(_=None):
        """Read the controls and redraw the selected view using saved runs."""
        clean()
        name = condition.value_selected
        (fixed,) = hold_r.get_status()
        data = results[name, fixed]
        selection = view.value_selected
        fft_selected = selection == labels[3]
        fft_controls_ax.set_visible(fft_selected)
        fft_controls.active = fft_selected
        notes.set_y(0.116 if fft_selected else 0.219)
        if fft_selected:
            fft_panel(data, name, fixed)
        elif selection == labels[2]:
            daily_panel(data, name, fixed)
        else:
            pulse_panel(data, name, selection == labels[1], fixed)
        fig.canvas.draw_idle()

    view.on_clicked(redraw)
    condition.on_clicked(redraw)
    hold_r.on_clicked(redraw)
    fft_controls.on_clicked(redraw)
    redraw()
    return fig, view, condition, hold_r, fft_controls


def simulate_cases():
    """Simulate each condition once with dynamic R and once with fixed R."""
    cases = {}
    for name, settings in CASES.items():
        cases[name, False] = settings
        cases[name, True] = settings | {"fixed_r": FIXED_R}
    print(f"Simulating {len(cases)} Meeting 16 runs…", flush=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        return dict(zip(cases, pool.map(run_case, cases.values())))


def save_figure():
    """The PDF shows only baseline, so skip the other interactive cases."""
    baseline = run_case({})
    fig, view, *_ = show({("Baseline", False): baseline})
    with PdfPages(Path(__file__).with_suffix(".pdf")) as pdf:
        for index in range(len(view.labels)):
            view.set_active(index)
            pdf.savefig(fig)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--interactive", action="store_true", help="Open the model controls.")
    mode.add_argument(
        "--pdf", action="store_true", help="Export the four baseline pages (default)."
    )
    args = parser.parse_args()
    if args.interactive:
        controls = show(simulate_cases())
        plt.show()
        return controls
    save_figure()


if __name__ == "__main__":
    main()
