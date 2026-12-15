"""Offline numerical and data checks. Run python -I -B test_audit.py."""

from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit


class Arithmetic(unittest.TestCase):
    def test_outward_decimal_rounding(self):
        for q in [Fraction(0), Fraction(17,29), Fraction(1,10**40),
                  Fraction(1,10**28), Fraction(5,8)**2, Fraction(1170000,3)]:
            interval = audit.Bracket(q,q)
            a,b = [Fraction(audit.decimal(k)) for k in (interval.lo, interval.hi)]
            self.assertLessEqual(a*a,q)
            self.assertGreaterEqual(b*b,q)
            self.assertLessEqual(interval.hi-interval.lo,1)
            self.assertLessEqual(a,Fraction(audit.nearest(q)))
            self.assertGreaterEqual(b,Fraction(audit.nearest(q)))
        self.assertEqual(audit.decimal(-1),"-0.00000000000001")

    def test_known_free_and_anchored_projections(self):
        # For (0,0,1), the best line is (-1,2,5)/6. Fixing its first
        # value to zero changes it to (0,2,4)/5.
        ref = audit.Reference([0.,0.,1.])
        for anchored,expected in ((False,Fraction(10000,6)), (True,Fraction(10000,5))):
            b = ref.certify(anchored)
            self.assertLessEqual(b.lower2,expected)
            self.assertGreaterEqual(b.upper2,expected)
            self.assertLessEqual(b.hi-b.lo,2)
        self.assertEqual(audit.dyadic(ref.a,ref.norm2), Fraction(10000,6))

    def test_prescribed_optimum_with_knots(self):
        # Construct a non-affine concave projection and perpendicular
        # residual in the polar cone, so the exact optimum is known.
        h = np.array([0,4,8,12,14,16,18,20,21,22])
        lam = np.array([2,1,0,1,4,1,0,2])
        v = np.convolve(lam,[1,-2,1])
        self.assertEqual(int(h @ v),0)
        for anchored in (False,True):
            if anchored:
                v[0] = 0
            y = 8*h+v
            expected = Fraction(10000*int(v@v), int(y@y))
            b = audit.Reference(y/8).certify(anchored)
            self.assertLessEqual(b.lower2,expected)
            self.assertGreaterEqual(b.upper2,expected)
            self.assertLess(b.hi-b.lo,100)

    def test_concave_input_and_scaling(self):
        for factor in (1., 0.125, 128.):
            ref = audit.Reference(np.array([0.,3.,5.,6.,6.5])*factor)
            self.assertEqual(ref.certify().upper2, 0)
            self.assertEqual(ref.certify(True).upper2, 0)
            self.assertEqual(audit.dyadic(ref.a, ref.norm2), 0)
            self.assertEqual(ref.error2(ref.y),0)
            self.assertEqual(ref.error2(ref.y*1.25),625)

    def test_corruption_and_near_ties(self):
        for y in ([1,2], [0,0,0], [1,np.nan,3]):
            with self.assertRaises(ValueError):
                audit.Reference(y)
        with self.assertRaises(ValueError):
            audit.Bracket(Fraction(1),Fraction(1)).classify(Fraction(1))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"test.zip"
            path.write_bytes(b"not the published archive")
            with self.assertRaisesRegex(ValueError,"Unrecognized"):
                audit.extract(path,Path(tmp))


class ReleasedTables(unittest.TestCase):
    def test_primary_counts_and_margins(self):
        fields = audit.rows(HERE/"fields.csv")
        self.assertEqual(tuple(int(r['field']) for r in fields),audit.IDS)
        self.assertEqual([int(r['field']) for r in fields if r['extra']=='1'],[150,178,258])
        for m,counts in (('shifted',[19,22,22]),('network',[50,52,52]),('interpolation',[31,33,34])):
            self.assertEqual([sum(int(r[m+'_'+s]) for r in fields)
                              for s in ('old','free','origin')],counts)
        for r in fields:
            for kind,suffix in (('free',''), ('origin','_origin')):
                low,high=[Fraction(r[k+suffix]) for k in ('lower','upper')]
                self.assertTrue(0 <= high-low < Fraction(1,10**12))
                for m in audit.METHODS:
                    error=Fraction(r[m])
                    self.assertTrue(error < low or error > high)
                    self.assertEqual(int(error < low),int(r[m+'_'+kind]))

    def test_identity_across_grids(self):
        tables = audit.rows(HERE/"grids.csv")
        self.assertEqual(len(tables),216)
        expected = json.loads((HERE/"summary.json").read_text())['nominal_ids']
        for step in (1.,.5,.25):
            records = [r for r in tables if float(r['spacing_pc'])==step]
            self.assertEqual(tuple(int(r['field']) for r in records),audit.IDS)
            self.assertEqual([int(r['field']) for r in records if int(r['hit'])],expected)
            for r in records:
                self.assertEqual(int(r['points']),1+800/step)
                low,high=Fraction(r['lower']),Fraction(r['upper'])
                self.assertTrue(0<=high-low<Fraction(2,10**12))
                self.assertEqual(int(Fraction(r['shifted'])<low), int(r['hit']))

    def test_conditions_and_fallbacks(self):
        table = audit.rows(HERE/"conditions.csv")
        lookup = {(r['condition'],int(r['field'])): r for r in table}
        self.assertEqual(len(table),720)
        self.assertEqual(len(lookup),720)
        for r in table:
            if not int(r['accepted']):
                self.assertEqual(r['shifted'],r['direct'])
                self.assertEqual(int(r['hit']),0)
        def ids(c):
            return {i for i in audit.IDS if int(lookup[c,i]['hit'])}
        summary = audit.rows(HERE/"sensitivity.csv")
        self.assertEqual([int(r['hits']) for r in summary],[22,21,23,28,26,22,22,12,20,19])
        for r in summary:
            group = ids(r['condition'])
            self.assertEqual(len(group),int(r['hits']))
            self.assertEqual(len(group & ids('noise')),int(r['overlap_nominal']))
        self.assertEqual(ids('noise')-ids('repeat'),{162,278})
        self.assertEqual(ids('repeat')-ids('noise'),{171})
        for col,n in [('shifted',43),('e_out',16)]:
            self.assertEqual(sum(Fraction(lookup['force',i][col]) < Fraction(lookup['exact',i][col])
                                 for i in audit.IDS),n)

    def test_refit_record(self):
        pairs = audit.rows(HERE/"refit.csv")
        self.assertEqual(len({(r["condition"],r["field"]) for r in pairs}),720)
        self.assertEqual(sum(int(r["accepted_matches"]) for r in pairs),720)
        for r in pairs:
            for k in ("direct_delta_pp","shifted_delta_pp"):
                self.assertLess(float(r[k]),audit.SCORE_TOL)


if __name__ == "__main__":
    unittest.main()
