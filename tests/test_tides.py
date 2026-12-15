"""Numerical controls and one complete Table 1 regression from simulation seeds."""

import unittest

import numpy as np

from nathalia_stellar.tides import (
    RATE, TidalModel, calibrate_tide, recover_tide, simulate_system, snapshot_system,
)


class TideTests(unittest.TestCase):
    def test_noisy_recovery_and_fixed_control(self):
        train = [simulate_system("train", i, noisy=True) for i in range(9)]
        select = [simulate_system("choose", i, noisy=True) for i in range(6)]
        self.assertEqual(train[0].design.shape, (96, 13))
        fitted = recover_tide(train, select)
        self.assertEqual(set(fitted.active_terms), {"w", "q", "m*x"})
        self.assertAlmostEqual(fitted.coupling, -0.1847297441256619, places=9)
        self.assertAlmostEqual(calibrate_tide(train).coupling, -0.1860252952701522, places=9)
        np.testing.assert_allclose(fitted.acceleration([2, -2], [-1, 1], 0.5),
                                   [-1.192546223156571, 1.192546223156571], atol=1e-9)

    def test_unlinked_snapshots(self):
        rng = np.random.default_rng(104)
        x = [rng.normal(size=n) for n in (37, 42, 20, 51, 26)]
        w = [rng.normal(size=len(z)) for z in x]
        q = [-np.tanh(z) for z in x]
        m = [0, .2, -.1, -.5, 1]
        direct = snapshot_system(x, w, q, m, step_myr=.5)
        order = [rng.permutation(len(z)) for z in x]
        shuffled = [[row[p] for row, p in zip(values, order)] for values in (x, w, q)]
        other = snapshot_system(*shuffled, m, step_myr=.5)
        self.assertEqual(other.design.shape, (48, 13))
        np.testing.assert_allclose(direct.target, other.target, atol=1e-14)
        np.testing.assert_allclose(direct.design, other.design, atol=1e-14)

    def test_no_clock_information_or_bad_cadence(self):
        data = np.arange(12).reshape(3, 4) / 10
        frame = snapshot_system(data, data, -data, np.zeros(3), step_myr=.5)
        with self.assertRaisesRegex(ValueError, "forcing"):
            calibrate_tide([frame])
        for n, step in ((1, .5), (2, .5), (3, 0), (3, np.nan)):
            with self.subTest(n=n, step=step), self.assertRaises(ValueError):
                snapshot_system(data[:n], data[:n], data[:n], np.ones(n), step_myr=step)
        with self.assertRaises(ValueError):
            snapshot_system(data, data, data, [1, np.nan, 2], step_myr=.5)

    def test_harmonic_step_and_sign(self):
        beta = np.zeros(13)
        beta[[0, 3, 7]] = [1, 1, -.25]
        model = TidalModel(tuple(beta))
        self.assertAlmostEqual(float(model.acceleration(2, 0, -1)), .5)
        # q = -x, m = 0, x(0) = 1 and w(0) = 0 have an exact oscillator solution.
        for method in ("KDK", "DKD"):
            x, w = model.evolve([1], [0], lambda z, t: -z, lambda t: 0,
                                start_myr=0, step_myr=.01, steps=100, method=method)
            np.testing.assert_allclose([x[0], w[0]], [np.cos(RATE), -np.sin(RATE)],
                                       atol=1e-8, rtol=0)


if __name__ == "__main__":
    unittest.main()
