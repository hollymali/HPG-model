"""Explore the Meeting 16 model. Place this script alongside MODEL.py.

Run with python visualize_rhythm_mechanisms.py. Requires NumPy, SciPy,
and Matplotlib. Pass --model if MODEL.py lives elsewhere, or use
--trace trace.csv for a Fourier view of a CSV with time_h and value columns.
Pass --pdf to export the views without opening the interactive window.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import inspect
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.widgets import CheckButtons, RadioButtons
import numpy as np
from scipy.signal import lfilter
from scipy.ndimage import gaussian_filter1d


ROUNDED = {
    "sleep_multiplier": 1.60,
    "scn_min": 21,
    "inhibition_exponent": 4,
    "n_amplitude_exponent": 4.5,
}
CASES = {
    "Baseline": {},
    "SCN minimum 0.5×": {"scn_min": 10.5},
    "SCN minimum 2×": {"scn_min": 42},
    "Constant SCN drive": {"constant_scn": True},
    "High GnRH steepness": {"n_amplitude_exponent": 9},
    "Low GnRH steepness": {"n_amplitude_exponent": 2.25},
    "Sleep 2.0×": {"sleep_multiplier": 2.0},
}
FIXED_R = .229
DAYS = 8
DAY_START_H, DAY_END_H = 123, 131
NIGHT_START_H, NIGHT_END_H = 135, 144
BLUE, GREEN, RED = "#1c5885", "#087d71", "#a34e74"


def run_case(job):
    path, overrides = job
    source = path.read_text(encoding="utf-8")
    edits = {
        "    added_e2=0.0,": "    added_e2=0.0,\n    fixed_r=None,\n    constant_scn=False,",
        "        # Use the sleep multiplier": (
            "        if constant_scn:\n"
            "            scn = (scn_max + scn_min) / 2\n"
            "        # Use the sleep multiplier"
        ),
        "        e2_rate =": (
            "        active_r = responsiveness if fixed_r is None else fixed_r\n"
            "        e2_rate ="
        ),
        "production_scale * responsiveness * (": (
            "production_scale * active_r * ("
        ),
    }
    for old, new in edits.items():
        if source.count(old) != 1:
            raise ValueError("This viewer expects the Meeting 16 scalar MODEL.py.")
        source = source.replace(old, new)
    namespace = {}
    exec(compile(source, str(path), "exec"), namespace)
    simulate = namespace["simulate_endocrine"]
    settings = ROUNDED | overrides
    params = {key: value.default for key, value in inspect.signature(simulate).parameters.items()}
    params.update(settings)
    scn_max = namespace["REFERENCE"]["scn_max"]
    step = params["step_h"]
    warmup_h = params["warmup_h"]
    trace = simulate(output_h=24 * DAYS, **settings)

    # Replay the recorded LH through the ovarian equations with either
    # dynamic or mean-secretion-matched constant responsiveness.
    lh = trace["LH"]
    inhibition_half_saturation = params["inhibition_midpoint"]**params["inhibition_exponent"]
    target_r = inhibition_half_saturation / (
        inhibition_half_saturation + lh**params["inhibition_exponent"]
    )
    dynamic_r, _ = lfilter([0, step], [1, -(1 - step)], target_r, zi=[trace["R"][0]])
    activation_half_saturation = params["activation_midpoint"]**params["activation_exponent"]
    activation = lh**params["activation_exponent"] / (
        activation_half_saturation + lh**params["activation_exponent"]
    )
    start = round(warmup_h / step)
    end = start + round(24 * DAYS / step)
    window = slice(start, end)
    fixed_r = settings.get("fixed_r")
    if fixed_r is None:
        fixed_r = np.average(dynamic_r[window], weights=activation[window])
    decay = params["e2_decay"]

    def replay(r):
        production = params["production_scale"] * activation * r
        return lfilter([0, step], [1, -(1 - decay * step)], production, zi=[trace["E2"][0]])[0]

    actual_r = settings.get("fixed_r", dynamic_r)
    np.testing.assert_allclose(replay(actual_r), trace["E2"], rtol=1e-10, atol=1e-10)
    replay_flat = replay(fixed_r)
    five_min = round(5 / 60 / step)
    typical = lambda values: values[start:end:five_min].reshape(DAYS, 288).mean(axis=0)
    flat_profile = typical(replay_flat)
    seven_min = round(7 / 60 / step)

    def power(values, period):
        sample = values[start:end:seven_min]
        freq = np.fft.rfftfreq(len(sample), d=7/60)
        in_band = (freq >= 1/(period*1.1)) & (freq <= 1/(period*.9))
        return np.sum(abs(np.fft.rfft(sample)[in_band])**2)

    hour = trace["time_h"]
    example = (hour >= DAY_START_H) & (hour <= DAY_END_H)
    sample = np.flatnonzero(example)[::round(1 / 60 / step)]
    night = (hour >= NIGHT_START_H) & (hour <= NIGHT_END_H)
    overnight = np.flatnonzero(night)[::round(1 / 60 / step)]
    pulse_steps = np.flatnonzero(np.diff(np.floor(trace["phi"])))
    pulse_n = trace["N"][pulse_steps]
    pulse_drive = pulse_n ** params["n_amplitude_exponent"]
    pulse_scn = trace["SCN"][pulse_steps]
    if settings.get("constant_scn"):
        pulse_scn = (params["scn_min"] + scn_max) / 2
    pulse_jump = pulse_scn * (pulse_drive / (1 + pulse_drive))
    rows = np.column_stack((hour[pulse_steps], pulse_n, pulse_jump))
    events = rows[(rows[:, 0] >= DAY_START_H) & (rows[:, 0] <= NIGHT_END_H)]
    def relative_scn(time):
        minimum, maximum = params["scn_min"], scn_max
        if params["constant_scn"]:
            return np.full_like(time, (minimum + maximum) / (2 * maximum), dtype=float)
        phase = 2 * np.pi * (time % 24 - params["scn_phase"]) / 24
        return ((maximum + minimum) + (maximum - minimum) * np.cos(phase)) / (2 * maximum)

    daytime = events[(events[:, 0] >= DAY_START_H) & (events[:, 0] <= DAY_END_H)]
    triplets = []
    for i in range(len(daytime) - 3):
        pulses = daytime[i:i+4]
        bounds = np.rint(pulses[:, 0] / step).astype(int)
        peaks = np.array([
            left + np.argmax(trace["E2"][left:right])
            for left, right in zip(bounds[:-1], bounds[1:])
        ])
        height = trace["E2"][peaks]
        strengths = pulses[:3, 2]
        dip = min(strengths[0], strengths[2]) - strengths[1]
        if (dip >= .15 * min(strengths[0], strengths[2]) and
                min(height[0], height[2]) - height[1] >= 1 and
                1.8 <= (peaks[-1] - peaks[0]) * step <= 2.3):
            triplets.append((dip, pulses[:3, 0], peaks * step, height))
    example_triplet = max(triplets, key=lambda triplet: triplet[0], default=None)

    return {
        "start_clock_h": namespace["START_CLOCK_H"],
        "triplet": example_triplet,
        "fft_time": hour[start:end:five_min] - hour[start],
        "fft_trace": trace["E2"][start:end:five_min],
        "fft_lh": lh[start:start + 288 * five_min:five_min],
        "fft_replay": replay_flat[start:end:five_min],
        "time": hour[sample], "e2": trace["E2"][sample], "lh": lh[sample],
        "r": np.broadcast_to(actual_r, lh.shape)[sample], "events": events,
        "overnight_time": hour[overnight], "overnight_e2": trace["E2"][overnight],
        "overnight_lh": lh[overnight],
        "profile": typical(trace["E2"]), "flat_profile": flat_profile,
        "lh_profile": typical(lh),
        "r_profile": typical(np.broadcast_to(actual_r, lh.shape)),
        "scn": relative_scn(np.arange(288)*5/60),
        "pulse_panel_scn": relative_scn(hour[sample]),
        "p2": power(trace["E2"], 2), "p12": power(trace["E2"], 12),
        "p12_flat": power(replay_flat, 12), "mean_e2": trace["E2"][window].mean(),
        "mean_e2_flat": replay_flat[window].mean(), "r_clamp": fixed_r,
    }


def harmonic(profile):
    """Extract the twice-per-day component of the clock-averaged profile."""
    frequency = np.fft.rfft(profile)
    amplitude = 2 * abs(frequency[2]) / len(profile)
    phase = np.angle(frequency[2])
    time = np.arange(len(profile)) * 24 / len(profile)
    return amplitude * np.cos(2*np.pi*time/12 + phase), amplitude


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
        nearby = positive[(frequencies[positive] >= 1/(target*1.1)) &
                          (frequencies[positive] <= 1/(target*.9))]
        if strongest and nearby.size:
            index = nearby[np.argmax(abs(coefficients[nearby]))]
        else:
            index = positive[np.argmin(abs(frequencies[positive] - 1/target))]
        period = 1 / frequencies[index]
        amplitude = 2 * abs(coefficients[index]) / len(time)
        negligible = amplitude <= 32*np.finfo(float).eps * np.max(abs(centered))
        delay = None if negligible else -np.angle(coefficients[index]) * period / (2*np.pi)
        waves.append((period, amplitude, delay))
    return waves


def draw_fft(axes, time, values, name, units, strongest):
    waves = fft_waves(time, values, strongest)
    elapsed = time - time[0]
    reconstructed = np.full(elapsed.shape, values.mean())
    for ax, (period, amplitude, delay), target, color in zip(
            axes[:2], waves, (2, 12), (RED, GREEN)):
        phase_text = "phase undefined" if delay is None else f"shift {delay*60:+.1f} min"
        wave = np.zeros_like(elapsed) if delay is None else amplitude * np.cos(
            2*np.pi*(elapsed-delay)/period
        )
        reconstructed += wave
        ax.plot(elapsed, wave, color=color, lw=1.8)
        ax.axhline(0, color="#aab8c3", lw=.7)
        ax.set_title(
            f"{target} h target   •   FFT period {period:.3g} h   •   "
            f"amplitude {amplitude:.3g} {units}   •   {phase_text}",
            loc="left", fontsize=10,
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
        ax.grid(axis="y", alpha=.22)


def show_csv_fft(path, time_column, value_column, units):
    table = np.genfromtxt(path, delimiter=",", names=True, encoding="utf-8-sig")
    columns = table.dtype.names or ()
    if time_column not in columns or value_column not in columns:
        raise ValueError(f"The CSV needs columns named {time_column!r} and {value_column!r}.")
    time, values = (np.atleast_1d(table[column]) for column in (time_column, value_column))
    # Validate once before making a window.
    fft_waves(time, values)
    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(11, 8))
    fig.subplots_adjust(left=.11, right=.96, top=.87, bottom=.17, hspace=.49)
    fig.suptitle(f"FFT components | {path.stem}")
    controls = CheckButtons(fig.add_axes([.11, .033, .34, .047]),
                            ["Strongest nearby FFT bins"], [False])
    fig.text(.47, .053, "Positive shift = peak delayed from the first sample.", fontsize=9)

    def redraw(_=None):
        for ax in axes:
            ax.clear()
        draw_fft(axes, time, values, value_column, units, controls.get_status()[0])
        fig.canvas.draw_idle()

    controls.on_clicked(redraw)
    redraw()
    return fig, controls


def show(results):
    dynamic_baseline = results["Baseline", False]
    baseline = dynamic_baseline
    fig = plt.figure(figsize=(14, 9.6), facecolor="#f7f9fb")
    manager = fig.canvas.manager
    if manager is not None:
        manager.set_window_title("Meeting 16 | E2 rhythm mechanisms")
    grid = fig.add_gridspec(4, 1, left=.32, right=.95, bottom=.14, top=.86, hspace=.42)
    axes = [fig.add_subplot(grid[i]) for i in range(4)]
    fig.text(.045,.944,"E2 rhythm mechanisms", fontsize=24, weight="bold", color="#203747")
    fig.text(.048,.898,"Meeting 16  /  GnRH, LH and ovarian responsiveness",
             fontsize=12, color="#526575")
    panels = fig.add_axes([.047,.64,.22,.19], facecolor="#eef4f7")
    panels.set_title("Experiment", loc="left", weight="bold", pad=8)
    labels = ("2 h | Daytime pulses", "2 h | Overnight spacing", "12 h | Daily waveform",
              "FFT | 2 h and 12 h waves")
    view = RadioButtons(panels, labels, activecolor=BLUE)
    params = fig.add_axes([.047,.328,.22,.247], facecolor="#eef4f7")
    params.set_title("Model run", loc="left", weight="bold", pad=8)
    condition = RadioButtons(params, tuple(CASES), activecolor=GREEN)
    toggle_axes = fig.add_axes([.047,.250,.22,.048], facecolor="#eef4f7")
    hold_r = CheckButtons(toggle_axes, [f"Hold R constant ({FIXED_R})"], [False])
    fft_controls_ax = fig.add_axes([.047,.141,.22,.086], facecolor="#eef4f7")
    fft_controls = CheckButtons(fft_controls_ax, ["Strongest nearby bins", "Use same-LH R replay"],
                                [False, False])
    notes = fig.text(.046,.116,"", fontsize=10.5, color="#354d5f", va="top", linespacing=1.5)
    footer = fig.text(.32,.057,"", fontsize=10, color="#526575", va="top")

    def clean():
        for ax in axes:
            ax.clear()
            ax.spines[["top","right"]].set_visible(False)
            ax.grid(axis="y", alpha=.22)

    def time_axis(ax, start_clock, offset, bounds):
        ax.set_xlim(bounds)
        ticks = np.arange(bounds[0], bounds[1] + .01, 1)
        ax.set_xticks(ticks)
        ax.set_xticklabels([f"{int(round(t + start_clock + offset)) % 24:02d}:00" for t in ticks])
        ax.set_xlabel("Model clock time")

    def powers(data, name):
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
        start, end = (NIGHT_START_H, NIGHT_END_H) if overnight else (DAY_START_H, DAY_END_H)
        duration = end - start
        prefix = "overnight_" if overnight else ""
        hours = data[prefix+"time"] - start
        events = data["events"]
        events = events[(events[:,0] >= start) & (events[:,0] <= start+duration)]
        e2, lh_ax, pulse, control = axes
        plot_lh(lh_ax, hours, data[prefix+"lh"], results["Baseline", False][prefix+"lh"],
                name, fixed)
        if name != "Baseline":
            e2.plot(baseline[prefix+"time"]-start, baseline[prefix+"e2"], color="#879aa8",
                    lw=1.2, alpha=.75, label="Baseline")
        if fixed:
            dynamic = results[name, False]
            e2.plot(dynamic[prefix+"time"]-start, dynamic[prefix+"e2"], color=GREEN,
                    lw=1.35, ls="--", label="Same setting, dynamic R")
        e2.plot(hours,data[prefix+"e2"], color=BLUE,lw=2,label="Fixed R" if fixed else name)
        e2.set_ylabel("Ovarian E2 (pg/mL)")
        e2.legend(loc="upper right", frameon=False)
        if name != "Baseline":
            other = baseline["events"]
            other = other[(other[:,0] >= start) & (other[:,0] <= start+duration)]
            pulse.vlines(other[:,0]-start, 0, other[:,2], color="#aab8c3", lw=1.5,
                         label="Baseline pulses")
            pulse.legend(loc="upper left", frameon=False, fontsize=9)
        pulse.vlines(events[:,0]-start, 0, events[:,2], color=RED, lw=2)
        pulse.scatter(events[:,0]-start, events[:,2], color=RED,s=15)
        pulse.set_ylabel("GnRH pulse size")
        if overnight:
            intervals = np.diff(events[:,0])*60
            centers = (events[:-1,0]+events[1:,0])/2-start
            control.plot(centers,intervals,"o-", color=GREEN)
            control.axhline(120,color="#526575",ls="--",label="120 min")
            control.set_ylabel("GnRH interval (min)")
            control.legend(frameon=False)
            message = "Sleep acts directly on the\nGnRH pulse interval. Use\nSleep 2.0× to see actual\n~2 h pulse spacing."
        else:
            control.plot(hours,data["r"], color=GREEN,lw=2,label="Ovarian R")
            control.scatter(events[:,0]-start,events[:,1],color=RED,s=16,label="N at pulse")
            control.plot(hours, data["pulse_panel_scn"], color=BLUE, ls="--", label="SCN / peak")
            if "SCN" in name:
                control.plot(hours, baseline["pulse_panel_scn"], color="#879aa8", ls=":",
                             label="Baseline SCN")
            control.set_ylabel("R, N and relative SCN")
            control.legend(frameon=False,loc="upper left",ncol=2)
            if data["triplet"] is not None:
                _, pulse_times, peak_times, heights = data["triplet"]
                e2.scatter(peak_times-start, heights, facecolor="white", edgecolor=BLUE, zorder=4)
                for pulse_time, word in zip(pulse_times, ("Strong", "Weak", "Strong")):
                    strength = events[np.argmin(abs(events[:,0]-pulse_time)),2]
                    pulse.annotate(word, (pulse_time-start,strength), xytext=(0,5),
                                   textcoords="offset points", ha="center", fontsize=8)
                pulse.set_ylim(top=max(pulse.get_ylim()[1], events[:,2].max()*1.16))
                minutes = (peak_times[-1] - peak_times[0])*60
                e2.set_title(f"Marked E2 peak to peak: {minutes:.0f} min", loc="left", fontsize=10)
            if name == "Constant SCN drive":
                message = ("SCN drive is fixed at its\ndaily mean. Sleep timing\n"
                           "and E2 feedback are active.\nCompare with baseline pulses.")
            elif "SCN" in name:
                message = ("Changing SCN minimum shifts\nwaking drive. Compare the\n"
                           "pulse sizes and the E2 trace\nwith the baseline in gray.")
            elif "steepness" in name:
                message = ("Compare pulse sizes at\nnearby N values. Higher\n"
                           "steepness makes GnRH gain\nmore sensitive to N near 1.")
            else:
                message = ("A weak pulse between two\nstrong pulses can produce\n"
                           "a ~2 h E2 cycle.\n\nFlat R changes the ovarian\n"
                           "response. E2 still feeds\nback to GnRH.")
        for ax in axes:
            time_axis(ax, data["start_clock_h"], start, (0,duration))
        for ax in axes[:-1]:
            ax.set_xlabel("")
            ax.tick_params(labelbottom=False)
        notes.set_text(message)
        footer.set_text(powers(data, name) + "\nPower relative to dynamic-R baseline."
                        + " Eight days, sampled every 7 min.")

    def daily_panel(data, name, fixed):
        x = np.arange(288)/12
        e2, lh_ax, responsiveness, shape = axes
        plot_lh(lh_ax, x, data["lh_profile"], results["Baseline", False]["lh_profile"],
                name, fixed)
        profile = data["profile"]
        dynamic = results[name, False]
        # Apply the same circular smoothing to the selected and baseline displays.
        displayed_e2 = gaussian_filter1d(profile, 8, mode="wrap")
        e2.plot(x, displayed_e2, color=BLUE, lw=2,
                label="Fixed R, closed loop" if fixed else "Closed-loop E2")
        if name != "Baseline":
            e2.plot(x,gaussian_filter1d(baseline["profile"],8,mode="wrap"),color="#879aa8",
                    lw=1, label="Baseline closed-loop E2")
        e2.legend(loc="upper right",frameon=False,fontsize=9)
        e2.set_ylabel("Ovarian E2 (pg/mL)")
        responsiveness.plot(x,data["r_profile"],color=GREEN,lw=2,label="Ovarian R")
        if name != "Baseline" or fixed:
            baseline_r = results["Baseline", False]["r_profile"]
            responsiveness.plot(x, baseline_r, color=GREEN, lw=1.5, ls="-.",
                                alpha=.78, label="Baseline ovarian R")
        responsiveness.plot(x,data["scn"],color=RED,lw=1.6,label="SCN / peak SCN")
        if "SCN" in name:
            responsiveness.plot(x, baseline["scn"], color="#879aa8", ls=":", label="Baseline SCN")
        responsiveness.set_ylabel("Responsiveness /\nrelative SCN")
        responsiveness.legend(frameon=False,fontsize=9,loc="upper left")
        full12, amp = harmonic(profile)
        shape.plot(x,full12,color=BLUE,lw=2,label=f"Closed loop | {amp:.2f} pg/mL")
        if name != "Baseline":
            base12, base_amp = harmonic(baseline["profile"])
            shape.plot(x,base12,color="#879aa8",lw=1,label=f"Baseline | {base_amp:.2f} pg/mL")
        # The profile starts at 08:00 with one sample every five minutes.
        comparison_hours = np.array([4, 10, 16, 22])  # 12:00, 18:00, 00:00, 06:00
        indices = comparison_hours * 12
        for ax, values in ((e2, displayed_e2), (shape, full12)):
            ax.scatter(comparison_hours, values[indices], s=58, facecolors="none",
                       edgecolors=BLUE, linewidths=1.7, zorder=5)
        shape.axhline(0,color="#b2bdc4",lw=.8)
        shape.set_ylabel("12 h E2 component\n(pg/mL)")
        shape.legend(frameon=False,fontsize=9,loc="upper left")
        for ax in axes:
            ax.set_xlim(0,24)
            ax.set_xticks([0, *comparison_hours, 24],
                          ["08:00", "12:00", "18:00", "00:00", "06:00", "08:00"])
            ax.axvspan(15,23,color="#eaf0f5",zorder=0)
            for hour in comparison_hours:
                ax.axvline(hour, color="#657988", linestyle="--", linewidth=1,
                           alpha=.65, zorder=1.5)
        for ax in axes[:-1]:
            ax.tick_params(labelbottom=False)
        shape.set_xlabel("Model clock time")
        if fixed:
            notes.set_text("Fixed R is used for the whole\nclosed-loop simulation.\n"
                           "Compare SCN settings with\nR fixed, then uncheck Hold R.")
            footer.set_text(powers(data,name) + "\nPower relative to dynamic-R baseline."
                            + f" Mean E2 {data['mean_e2']:.1f} vs {dynamic['mean_e2']:.1f} pg/mL "
                              "with dynamic R at this setting.")
        else:
            notes.set_text("The R panel compares\novarian responsiveness with\n"
                           "the dynamic-R baseline.\nShading indicates sleep.")
            footer.set_text(powers(data, name) + "\nPower relative to dynamic-R baseline. "
                            "The top panel alone is smoothed for display.")

    def redraw(_=None):
        nonlocal baseline
        clean()
        name = condition.value_selected
        fixed, = hold_r.get_status()
        baseline = results["Baseline", fixed]
        data = results[name, fixed]
        selection = view.value_selected
        fft_selected = selection == labels[3]
        fft_controls_ax.set_visible(fft_selected)
        fft_controls.active = fft_selected
        notes.set_y(.116 if fft_selected else .219)
        if fft_selected:
            strongest, replay = fft_controls.get_status()
            values = data["fft_replay"] if replay else data["fft_trace"]
            source = "Same-LH R replay" if replay else "Ovarian E2"
            draw_fft(axes[:3], data["fft_time"], values, source, "pg/mL", strongest)
            axes[2].set_xlabel("")
            axes[2].tick_params(labelbottom=False)
            lh_ax = axes[3]
            plot_lh(lh_ax, data["fft_time"][:len(data["fft_lh"])], data["fft_lh"],
                    results["Baseline", False]["fft_lh"], name, fixed)
            lh_ax.set_xlim(axes[2].get_xlim())
            lh_ax.set_xlabel("Hours since first sample")
            notes.set_text("FFT uses all eight days.\nThe plot opens on day one.")
            footer.set_text(
                f"{name}   •   {'Fixed R' if fixed else 'Dynamic R'} model run. "
                "Positive shift = peak delayed from the first sample (08:00).\n"
                "Strongest nearby bins uses the ±10% period bands when available. "
                "These waves represent individual bins."
            )
        elif selection == labels[2]:
            daily_panel(data,name,fixed)
        else:
            pulse_panel(data,name,selection == labels[1],fixed)
        fig.canvas.draw_idle()

    view.on_clicked(redraw)
    condition.on_clicked(redraw)
    hold_r.on_clicked(redraw)
    fft_controls.on_clicked(redraw)
    redraw()
    return fig, view, condition, hold_r, fft_controls


def simulate_cases(model):
    cases = {
        (name, fixed): (settings | {"fixed_r": FIXED_R} if fixed else settings)
        for name, settings in CASES.items()
        for fixed in (False, True)
    }
    print(f"Simulating {len(cases)} Meeting 16 runs…", flush=True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        jobs = [(model, parameters) for parameters in cases.values()]
        return dict(zip(cases, pool.map(run_case, jobs)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, default=Path(__file__).with_name("MODEL.py"))
    parser.add_argument("--trace", type=Path, help="Analyze a CSV instead of running the model.")
    parser.add_argument("--time-column", default="time_h", help="CSV time column in hours.")
    parser.add_argument("--value-column", default="value", help="CSV signal column.")
    parser.add_argument("--units", default="value", help="Vertical-axis units for a CSV trace.")
    parser.add_argument("--pdf", action="store_true", help="Export a PDF beside the script and exit.")
    args = parser.parse_args()
    if args.trace is not None:
        try:
            interactive = show_csv_fft(args.trace, args.time_column, args.value_column, args.units)
        except (OSError, ValueError) as exc:
            parser.error(str(exc))
        if args.pdf:
            fig, _ = interactive
            fig.savefig(Path(__file__).with_name(f"{args.trace.stem}_fft.pdf"))
            plt.close(fig)
            return
        plt.show()
        return interactive
    if not args.model.is_file():
        parser.error("Put this script next to Meeting 16 MODEL.py, or pass --model PATH.")
    args.model = args.model.resolve()
    if args.pdf:
        baseline = run_case((args.model, {}))
        fig, view, *_ = show({("Baseline", False): baseline})
        with PdfPages(Path(__file__).with_suffix(".pdf")) as pdf:
            for index in range(len(view.labels)):
                view.set_active(index)
                pdf.savefig(fig)
        plt.close(fig)
        return
    results = simulate_cases(args.model)
    interactive = show(results)
    plt.show()
    return interactive


if __name__ == "__main__":
    main()
