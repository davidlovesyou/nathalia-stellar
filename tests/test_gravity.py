"""Paper I numerical anchors, derivatives and single-field search."""

import json
import unittest

import numpy as np

from nathalia_stellar.gravity import CartagenaVerticalForceModel as CVFM


class TestGravity(unittest.TestCase):
    def test_field72_direct_and_extracted(self):
        # Full precision from field/runs/noise_2_equations.json, checked
        # against independent scalar evaluations in examples/values.csv.
        direct = CVFM.from_record({
            "coeff": [1.3139054153369455e-16, 2588.7511876380913, 312.43162578240714,
                      8.226462372369946],
            "heights": [0.6486736630950908, 0.18302168553324186, 0.02071481442716736],
            "ops": [["atan"], ["soft", "atan"], ["erf"]],
        })
        extracted = CVFM.from_record({
            "coeff": [96.39164947719222, 321.8151354812288, 2894.3161783451787,
                      11.144651096990607],
            "ops": [["atan"], ["atan", "tanh"], ["erf"]],
            "heights": [0.16412972338293474, 0.8108038844839567, 0.025053737247052663],
        })
        for model, f1, slope0 in [
            (direct, 2149.739467854102, 6095.04129330724),
            (extracted, 2151.0845036815645, 6071.645126215425),
        ]:
            self.assertAlmostEqual(model.gradient(0), slope0, places=9)
            self.assertAlmostEqual(model.predict(1), f1, places=9)
            self.assertEqual(model.predict(0), 0)
            self.assertEqual(CVFM.from_record(json.loads(json.dumps(model.export_equation()))), model)

    def test_field252_displaced(self):
        # field/runs/noise_7_shift.json
        model = CVFM.from_record({
            "coeff": [939.4962672834623, 1.373920739805141e-16, 1290.7648755504003],
            "heights": [0.2957933411104829, 0.32081586243369875],
            "offset": [216.17020157469085, 0.1435747389111098, 0.04089961233278641],
            "ops": [["erf"], ["erf"]],
        })
        f, g = model.evaluate([0, 1])
        np.testing.assert_allclose(f, [0, 2662.09497917297], rtol=1e-12)
        np.testing.assert_allclose(g, [4981.72598193289, 941.4484246814233], rtol=1e-12)
        z = np.array([0.02, 0.145, 0.5, 1.99])
        diff = (model.predict(z + 1e-6) - model.predict(z - 1e-6)) / 2e-6
        np.testing.assert_allclose(model.gradient(z), diff, rtol=1e-7)

    def test_joint_and_force_only(self):
        train = (np.arange(160) + 0.5) * 0.005
        check = (np.arange(160) + 0.25) * 0.005

        def sample(z):
            t = np.tanh(z / 0.18)
            return z, 450 * z + 1200 * t, 450 + 1200 / 0.18 * (1 - t**2)

        for n in (2, 3):
            model = CVFM.fit(*sample(train)[:n], selection=sample(check)[:n])
            np.testing.assert_allclose(model.predict(check), sample(check)[1], atol=1)
            self.assertLess(abs(model.predict(1) - sample(1)[1]), 5)

    def test_displacement_selection(self):
        z = (np.arange(160) + 0.5) * 0.005
        u = (np.arange(160) + 0.25) * 0.005
        truth = CVFM((500, 1200), (("tanh",),), (0.25,), (160, 0.44, 0.02))
        model = CVFM.fit(z, *truth.evaluate(z), selection=(u, *truth.evaluate(u)), displaced=True)
        self.assertGreater(model.offset[0], 0)
        self.assertAlmostEqual(model.offset[1], 0.44, delta=0.01)
        zero = CVFM.fit(z, z * 0, selection=(u, u * 0), displaced=True)
        self.assertEqual(zero.offset[0], 0)

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            CVFM((100, 1), (("tanh", "tanh"),), (0.1,))
        with self.assertRaises(ValueError):
            CVFM((100, -1), (("tanh",),), (0.1,))
        linear = CVFM((500,), (), ())
        for value in (-0.1, np.nan, np.inf, 2.401):
            with self.assertRaises(ValueError):
                linear.evaluate(value)
        z = np.arange(6) * 0.005
        for check in ((z, z), (z + 0.001, z, z), (z + 0.001, [1]), ([0.1], [np.nan])):
            with self.assertRaises(ValueError):
                CVFM.fit(z, z, selection=check)


if __name__ == "__main__":
    unittest.main()
