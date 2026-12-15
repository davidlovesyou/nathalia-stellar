"""Offline cross-checks of both S119 preprints independent of their fitting programs."""
import csv
from decimal import Decimal
from fractions import Fraction
import itertools
import json
from pathlib import Path
import unittest

import numpy as np

EVIDENCE = Path(__file__).resolve().parents[1] / "evidence" / "S119"


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


class TestVerticalForce(unittest.TestCase):
    def test_three_grids_and_two_bounds(self):
        shape = EVIDENCE / "shape"
        fields = read_csv(shape / "fields.csv")
        ids = set(range(144, 180)) | set(range(252, 288))
        self.assertEqual(len(fields), len(ids))
        self.assertEqual({int(r["field"]) for r in fields}, ids)
        old = {r["field"] for r in fields if Decimal(r["shifted"]) < Decimal(r["dyadic"])}
        new = {r["field"] for r in fields if Decimal(r["shifted"]) < Decimal(r["lower"])}
        self.assertEqual((len(old), len(new)), (19, 22))
        self.assertEqual(new - old, {"150", "178", "258"})
        for method, wins in (("direct", 72), ("network", 0), ("interpolation", 27)):
            self.assertEqual(sum(Decimal(r["shifted"]) < Decimal(r[method]) for r in fields), wins)
        rows = read_csv(shape / "grids.csv")
        self.assertEqual(len(rows), 216)
        for n in (801, 1601, 3201):
            grid = [r for r in rows if int(r["points"]) == n]
            self.assertEqual({int(r["field"]) for r in grid}, ids)
            hits = set()
            for r in grid:
                lo, hi, e = map(Decimal, (r["lower"], r["upper"], r["shifted"]))
                self.assertTrue(0 <= hi-lo < Decimal("2e-12"))
                self.assertTrue(e < lo or e > hi)
                if e < lo:
                    hits.add(r["field"])
            self.assertEqual(hits, new)

    def test_indistinguishable_pair(self):
        length, base, amp = Fraction(1, 5), 6000, 8
        for u, target, expected, common, loss in (
                (Fraction(1, 4), "force", [1665, 1935], Fraction(14319, 8), Fraction(3, 40)),
                (Fraction(1, 2), "gradient", [1200, 10800], 2160, Fraction(4, 5))):
            q = u*(1-u)
            z = Fraction(1, 4) + u*length
            d1, d2 = 192*q*q*(1-2*u), 384*q*(1-5*q)
            force = [base*z + s*amp*d1/length for s in (-1, 1)]
            grad = [base + s*amp*d2/length**2 for s in (-1, 1)]
            x, y = sorted(force if target == "force" else grad)
            self.assertEqual([x, y], expected)
            self.assertEqual(2*x*y/(x+y), common)
            self.assertEqual((y-x)/(x+y), loss)
            if u == Fraction(1, 2):
                self.assertEqual(force, [2100, 2100])


class TestTidalFits(unittest.TestCase):
    def test_table_eight_and_projection_identity(self):
        folder = EVIDENCE / "transport"
        rows = read_csv(folder / "centroid_windows.csv")
        def key(r):
            return r["split"], float(r["step_Myr"])
        keys = {(key(r), int(r["seed_index"]), int(r["window_start_Myr"])) for r in rows}
        self.assertEqual((len(rows), len(keys)), (1080, 1080))
        fits = json.loads((folder / "centroid_fits.json").read_text())
        lookup = {(key(r), r["scope"], r["rule"]): r for r in fits}
        self.assertEqual((len(lookup), len(fits)), (24, 24))
        truth = np.array([1., 1., -.18])
        table = {"train": [2.280, .581, .156], "choose": [2.455, .620, .161]}
        for split, (index, step), scope in itertools.product(
                table, enumerate([.125, .0625, .03125]), ("all", "unforced")):
            group = [r for r in rows if key(r) == (split, step)
                     and (scope == "all" or r["clock"] == "none")]
            size = (9 if split == "train" else 6) * (24 if scope == "all" else 8)
            self.assertEqual(len(group), size)
            def col(k):
                return np.array([float(r[k]) for r in group])
            y = np.r_[col("dx"), col("dw")]
            designs = {}
            for rule, suffix in (("Simpson", "_s"), ("KDK", "_k")):
                design = np.zeros((2*size, 3))
                design[:size, 0] = col("U"+suffix)
                design[size:, 1:] = np.column_stack([col("G"+suffix), col("T"+suffix)])
                designs[rule] = design
                fit = lookup[(split, step), scope, rule]
                beta, _, rank, _ = np.linalg.lstsq(design, y, rcond=None)
                self.assertEqual(rank, 3 if scope == "all" else 2)
                self.assertEqual(fit["rank"], rank)
                np.testing.assert_allclose(beta[:rank], [fit[k] for k in "abc"[:rank]],
                                           rtol=0, atol=1e-13)
                if scope == "unforced":
                    self.assertIsNone(fit["c"])
                    self.assertFalse(design[:, 2].any())
                else:
                    force = design[size:, 1:]
                    kappa = np.linalg.cond(force / np.linalg.norm(force, axis=0))
                    self.assertAlmostEqual(kappa, fit["kappa"], places=11)
                    if rule == "Simpson":
                        self.assertAlmostEqual((beta[2]+.18)*1e6, table[split][index], delta=.0005)
                        shift = beta-truth
                    else:
                        np.testing.assert_allclose(beta, truth, atol=1e-14, rtol=0)
            if scope == "all":
                ds, dk = designs["Simpson"], designs["KDK"]
                np.testing.assert_allclose(np.linalg.pinv(ds) @ (dk-ds) @ truth, shift,
                                           atol=1e-14, rtol=0)


if __name__ == "__main__":
    unittest.main()
