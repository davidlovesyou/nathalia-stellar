"""Regression tests for the two distinct input types in Paper I."""
from pathlib import Path
import runpy
import unittest

import numpy as np
from nathalia_stellar import CartagenaVerticalForceModel, fit_gap, fit_teacher, tracer_grid
from nathalia_stellar.neural import _initial, _jets

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


class TestTeacher(unittest.TestCase):
    def test_reverse_derivatives(self):
        sample = runpy.run_path(str(EXAMPLES / "discovery.py"))["sample"]
        z, f, g = sample(0)
        p = _initial(72)
        p[-16:] = np.random.default_rng(72).normal(0., .01, 16)
        for y in [(f, g), (f, None)]:
            _, analytic = _jets(p, z, y)
            eps = 1.e-6
            numerical = [(_jets(p + v, z, y)[0] - _jets(p - v, z, y)[0])/(2*eps)
                         for v in np.eye(len(p))*eps]
            np.testing.assert_allclose(analytic, numerical, rtol=1e-5, atol=1e-8)

    def test_extract_on_observed_heights(self):
        sample = runpy.run_path(str(EXAMPLES / "discovery.py"))["sample"]
        train, selection = sample(0), sample(1)
        model = fit_teacher(*train, selection=selection, seed=72)
        self.assertEqual(len(model.weights), 321)
        self.assertEqual(model.evaluate(0)[0], 0.)
        self.assertTrue(0 < model.selected_step <= 2100)
        fit = model.distill(seed=72)
        self.assertIsInstance(fit, CartagenaVerticalForceModel)
        self.assertTrue(np.isfinite(fit.predict(1.)))
        # The same labels cannot serve as a disjoint validation sample.
        with self.assertRaises(ValueError):
            fit_teacher(*train, selection=train)

    def test_invalid_label_channels(self):
        z = np.arange(10)*.01
        for check in [(z+.001, z, z), (z+.001, z*np.nan)]:
            with self.assertRaises(ValueError):
                fit_teacher(z, z, selection=check)


class TestGap(unittest.TestCase):
    def test_field80(self):
        demo = runpy.run_path(str(EXAMPLES / "gap.py"))
        data, _ = demo["catalogues"]()
        self.assertEqual(data[:, 0].sum(), 262144)
        z = np.arange(500, 900)/2000
        truth = demo["truth"](z)
        for pressure, reference in ((False, 2.06216357), (True, 2.96993151)):
            fit = fit_gap(*data[0], selection=data[1], pressure=pressure)
            err = 100*np.linalg.norm(fit.predict(z) - truth)/np.linalg.norm(truth)
            self.assertAlmostEqual(err, reference, places=6)

    def test_no_hidden_measurements(self):
        z = tracer_grid()
        n = ((z < .25) | (z >= .45)).astype(float)
        for bad in ((np.ones_like(z), n), (n, np.ones_like(z)), (n, n*np.nan),
                    (n[1:], n), (n*(z < .25), n*(z < .25))):
            with self.assertRaises(ValueError):
                fit_gap(*bad, selection=(n, n))
            with self.assertRaises(ValueError):
                fit_gap(n, n, selection=bad)
        with self.assertRaisesRegex(ValueError, "pressure window"):
            fit_gap(n, -n, selection=(n, n), pressure=True)


if __name__ == "__main__":
    unittest.main()
