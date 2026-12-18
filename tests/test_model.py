"""Checks for the equations, numerical conventions and saved baseline."""

import inspect
from pathlib import Path
import unittest

import numpy as np

import MODEL as model
import TEMPERATURE_MODEL as thermal
from rhythm_fft import band_power, fft_power


class ModelTests(unittest.TestCase):
    def test_reference_parameters_match_solver(self):
        parameters = inspect.signature(model.simulate_endocrine).parameters
        for key, value in model.REFERENCE.items():
            if key != "scn_max":  # Fixed peak read directly from REFERENCE.
                self.assertEqual(parameters[key].default, value, key)

    def test_baseline_matches_saved_trace(self):
        path = Path(__file__).resolve().parents[1] / "results/numerical/figure1_model_e2.csv"
        expected = np.loadtxt(path, delimiter=",", skiprows=1, usecols=2, max_rows=2400)
        trace = model.simulate_endocrine(output_h=1)
        first = round(model.WARMUP_H / model.STEP_H)
        np.testing.assert_allclose(trace["E2"][first:-1], expected, rtol=1e-8)

    def test_clock(self):
        trace = model.simulate_endocrine(warmup_h=0, output_h=24)
        # The simulation starts at 08:00. Sleep includes 23:00 and excludes 07:00.
        start, end = (round(h / model.STEP_H) for h in (15, 23))
        sleep = trace["sleep_indicator"]
        np.testing.assert_array_equal(sleep[[start-1, start, end-1, end]], [0, 1, 1, 0])
        peak = np.argmax(trace["SCN"])
        self.assertEqual(trace["time_h"][peak], 16)
        self.assertAlmostEqual(trace["SCN"][peak], 267.4)

    def test_batched_fft_samples_match_single_runs(self):
        settings = dict(output_h=2, warmup_h=0)
        samples = model.simulate_endocrine(**settings, for_fft=True, added_e2=np.array([0, 30]))
        for row, dose in enumerate([0, 30]):
            trace = model.simulate_endocrine(**settings, added_e2=dose)
            stride = round(7 / 60 / model.STEP_H)
            np.testing.assert_allclose(samples[row], trace["E2"][:-1:stride], rtol=1e-10)

    def test_power_bands(self):
        hours = np.arange(72 * 12) / 12
        signal = np.cos(2 * np.pi * hours / 24)
        periods, power = fft_power(signal, sample_minutes=5)
        self.assertAlmostEqual(periods[power.argmax()], 24)
        bounds = np.array([8.99, 9, 10, 11, 11.01])
        self.assertEqual(band_power(bounds, np.ones(5), [10])[0], 3)

    def test_temperature_inputs(self):
        np.testing.assert_array_equal(thermal.activity_drive(np.array([3, 4, 8, 9])), [0, 1, 1, 0])
        self.assertAlmostEqual(thermal.e2_heat_hill(14), 0.5)


if __name__ == "__main__":
    unittest.main()
