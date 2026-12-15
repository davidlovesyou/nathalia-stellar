"""Reproduce the S119 concavity audit from the unmodified Paper I S117 ZIP.

Run python -I -B audit.py /path/to/archives --out results [--refit].
The sealed ZIP supplies the simulation and prediction code and original fits.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import sys
from statistics import median
from tempfile import TemporaryDirectory
from zipfile import ZipFile

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.linalg import solve_banded
from threadpoolctl import threadpool_limits

ARCHIVE = "Nathalia_Stellar_I_S117_Supplement_David_Cartagena.zip"
DIGEST = "183b53d061ec388b98f205c36e40bfb97681898b046c1b72bd8519d77a946997"
DOI = "10.5281/zenodo.25235667"
BATCHES = (4, 7)
IDS = tuple(i for j in BATCHES for i in range(j*36, (j+1)*36))
METHODS = ("shifted", "network", "interpolation")
BASE = ("direct", "distilled", "random", "matched")
PLACES = 14
UNIT = 10**PLACES
GUARD = UNIT // 10**8  # 10^-8 percentage points, expressed in integer output ticks
SCORE_TOL = 1e-8  # percentage points when cross-checking the prior CSV


def require(test, message):
    if not test:
        raise ValueError(message)


def extract(path, tmp):
    """Only load the exact, published archive. Leave its files untouched."""
    with path.open("rb") as stream:
        require(hashlib.file_digest(stream, "sha256").hexdigest() == DIGEST,
                "Unrecognized S117 Paper I archive. Check name, version and SHA-256.")
        stream.seek(0)
        with ZipFile(stream) as z:
            root = Path(ARCHIVE).stem
            for name in z.namelist():
                if name.startswith(root + "/field/") or name == root + "/structure/bounds.csv":
                    z.extract(name, tmp)
    return tmp / root


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def records(path):
    return json.loads(path.read_bytes())["rows"]


def write_csv(path, data):
    with path.open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def decimal(ticks):
    """Print a signed integer multiple of 10^-PLACES, without binary rounding."""
    whole, remainder = divmod(abs(ticks), UNIT)
    return f"{'-' if ticks < 0 else ''}{whole}.{remainder:0{PLACES}d}"


def floor_tick(q):
    """Floor of UNIT * sqrt(q), given a nonnegative rational q."""
    return math.isqrt(q.numerator * UNIT**2 // q.denominator)


def ceil_tick(q):
    lo = floor_tick(q)
    return lo + int(lo**2 * q.denominator < q.numerator * UNIT**2)


def nearest(q):
    """Round a percentage score for presentation, never for classification."""
    lo = floor_tick(q)
    return decimal(lo + int((2*lo + 1)**2*q.denominator <= 4*q.numerator*UNIT**2))


@dataclass(frozen=True)
class Bracket:
    # All numerical scores below are SQUARED relative L2 errors in percent.
    lower2: Fraction
    upper2: Fraction

    def __post_init__(self):
        require(0 <= self.lower2 <= self.upper2, "Reversed or negative bounds")

    @property
    def lo(self):
        return floor_tick(self.lower2)

    @property
    def hi(self):
        return ceil_tick(self.upper2)

    def classify(self, error2):
        """Return a strict hit or a definite miss. Fail on a near tie."""
        margin = self.margin(error2)
        if abs(margin) <= GUARD:
            raise ValueError("Cannot separate the model error from the certified interval")
        return int(margin > 0)

    def margin(self, error2):
        """Signed lower bound on distance, positive for a strict improvement."""
        return max(0, self.lo - ceil_tick(error2)) - max(0, floor_tick(error2) - self.hi)


def integers(values):
    """Write a binary64 vector exactly as an integer vector over a power of two."""
    parts = [float(z).as_integer_ratio() for z in values]
    scale = max(d for _, d in parts)
    return [n * (scale // d) for n, d in parts], scale


def polar_score(a, v, norm2):
    """Squared bound from any polar vector v, with integer reference a."""
    dot = max(0, sum(p*q for p, q in zip(a, v, strict=True)))
    return Fraction(10000 * dot**2, norm2 * sum(t*t for t in v)) if dot else Fraction(0)


def dyadic(a, norm2):
    """Recompute the S118 certificate using integer chord differences."""
    best = Fraction(0)
    lag = 1
    while 2 * lag < len(a):
        v = [0] * len(a)
        for i in range(lag, len(a)-lag):
            r = max(0, a[i-lag] - 2*a[i] + a[i+lag])
            v[i-lag] += r
            v[i] -= 2*r
            v[i+lag] += r
        best = max(best, polar_score(a, v, norm2))
        lag *= 2
    return best


def propose(y, anchored):
    """Find candidate linear pieces and multipliers by an active-set search.

    Solve for heights at free knots using the tridiagonal Gram matrix of the
    piecewise-linear hat functions. Remove knots violating concavity and put
    back the most negative multiplier if needed. Tolerances here only affect
    the proposal. Independent integer feasibility checks determine validity.
    """
    x = np.arange(len(y))
    knots = x.copy()
    for _ in range(4000):
        j = (np.searchsorted(knots, x, side="right") - 1).clip(0, len(knots)-2)
        r = (x-knots[j]) / (knots[j+1]-knots[j])
        l = 1-r

        def moments(left, right):
            return np.bincount(j, left, minlength=len(knots)) + np.bincount(j+1, right)

        k = int(anchored)
        diag = moments(l*l, r*r)[k:]
        off = np.bincount(j, l*r)[k:]
        rhs = moments(l*y, r*y)[k:]
        bands = np.array([np.r_[0., off], diag, np.r_[off, 0.]])
        values = solve_banded((1, 1), bands, rhs)
        if anchored:
            values = np.r_[0., values]
        wrong = np.flatnonzero(np.diff(np.diff(values)/np.diff(knots)) > 1e-11) + 1
        if wrong.size:
            knots = np.delete(knots, wrong)
            continue
        h = l*values[j] + r*values[j+1]
        # Recover candidate multipliers from the right boundary. This
        # also works if the first sample is fixed and its residual is free.
        first = np.cumsum((y-h)[::-1], dtype=np.longdouble)
        u = np.cumsum(first, dtype=np.longdouble)[:-2][::-1]
        u[knots[1:-1]-1] = 0.
        if u.min() < -1e-5:
            knots = np.sort(np.r_[knots, u.argmin()+1])
            continue
        return h, np.maximum(u, 0)
    raise ArithmeticError("Active-set search did not converge")


class Reference:
    """A particular finite positive-height reference grid, treated exactly."""

    def __init__(self, y):
        self.y = np.asarray(y, dtype=np.float64)
        require(self.y.ndim == 1 and len(self.y) >= 3 and np.isfinite(self.y).all(),
                "Invalid reference")
        self.a, self.scale = integers(self.y)
        self.norm2 = sum(t*t for t in self.a)
        require(self.norm2 > 0, "Zero reference norm")

    def error2(self, prediction):
        """Squared percentage error of the actual sampled binary64 predictions."""
        require(np.shape(prediction) == self.y.shape, "Grid mismatch")
        b, denominator = integers(prediction)
        # Common denominator is self.scale * denominator. Cancel self.scale^2.
        total = sum((u*denominator - v*self.scale)**2 for u, v in zip(self.a, b, strict=True))
        return Fraction(10000*total, self.norm2 * denominator**2)

    def certify(self, anchored=False):
        h, u = propose(self.y, anchored)
        # A feasible rational approximation to h gives an upper bound.
        b, multiplier = integers(h)
        primal = b[:1]
        slope = b[1] - b[0]
        for left, right in zip(b, b[1:]):
            slope = min(slope, right-left)
            primal.append(primal[-1]+slope)
        require(all(i-2*j+k <= 0 for i, j, k in zip(primal, primal[1:], primal[2:])),
                "Positive second difference in primal witness")
        if anchored:
            # This checks that the projection also fits the nondecreasing cone.
            require(primal[0] == 0 and slope >= 0, "Anchored fit is not nondecreasing")
        residual2 = sum((i*multiplier - j*self.scale)**2
                        for i, j in zip(self.a, primal, strict=True))
        high = Fraction(10000*residual2, self.norm2 * multiplier**2)
        # D^T lambda for D=(1,-2,1), scaled by any positive constant.
        weights = [0, 0] + [int(round(t*2**24)) for t in u] + [0, 0]
        require(min(weights) >= 0, "Negative dual multiplier")
        v = [i-2*j+k for i, j, k in zip(weights, weights[1:], weights[2:])]
        if anchored:
            v[0] = 0  # The normal to H[0]=0 is free.
        low = polar_score(self.a, v, self.norm2)
        interval = Bracket(low, high)
        require(interval.hi-interval.lo <= GUARD//10, "Bracket wider than 1e-9 pp")
        return interval


def read_scores(field):
    """Index the historical evidence by experimental unit, condition and method."""
    table = {}
    for r in rows(field/"scores.csv"):
        if r["family"] not in ("shelf", "upper"):
            continue
        key = (int(r["field"]), r["condition"], r["method"])
        require(key not in table, f"Duplicate score {key}")
        table[key] = r
    return table


def check_choice(layer, base, score):
    chosen = layer["accepted"]
    require(chosen is (layer["trial"] < 0.9 * layer["baseline"]), "Selection mismatch")
    require(int(chosen) == int(score["accepted"]), "Acceptance differs from score file")
    require(layer["ops"] == base["ops"] and layer["heights"] == base["heights"],
            "Base shape changed during extension")
    if not chosen:
        require(layer["coeff"] == base["coeff"] and layer["offset"][0] == 0,
                "Invalid fallback")


def check_archive(root):
    """Re-evaluate archived estimates with their original implementations."""
    folder = root/"field"
    sys.path.insert(0, str(folder))
    import ann, fields, find, score, shift

    table = read_scores(folder)
    old = {int(r["field"]): float(r["force_l2_pct"])
           for r in rows(root/"structure"/"bounds.csv") if r["domain"] == "in"}
    conditions = tuple(json.loads((folder/"plan.json").read_bytes())["conditions"])
    require(conditions == fields.CONDITIONS and len(conditions) == 10, "Changed conditions")
    z = score.Z[:1601]
    require(np.array_equal(z, np.arange(1601)/2000.), "Wrong primary grid")
    base = {i: Reference(fields.truth(i,z)[0]) for i in IDS}
    intervals = {i: ref.certify() for i,ref in base.items()}
    anchored = {i: ref.certify(True) for i,ref in base.items()}
    prior = {i: dyadic(ref.a, ref.norm2) for i,ref in base.items()}
    for i in IDS:
        require(abs(math.sqrt(prior[i]) - old[i]) <= SCORE_TOL, "Original bound changed")
        require(prior[i] <= intervals[i].upper2 and intervals[i].lower2 <= anchored[i].upper2,
                "Contradictory witnesses")

    fields_out, grid_out, condition_out, errors = [], [], [], []
    for cond in conditions:
        for j in BATCHES:
            def batch(name):
                return records(folder/"runs"/f"{cond}_{j}_{name}.json")

            direct = [r for r in batch("equations") if r["method"] == "direct"]
            layers = batch("shift")
            nets = batch("ann") if cond == "noise" else [None]*36
            for i, layer, original, net in zip(range(j*36,(j+1)*36), layers, direct, nets, strict=True):
                require(i == layer["field"] == original["field"], "Shift or base ID mismatch")
                check_choice(layer, original, table[i,cond,"shifted"])
                predicted = {"shifted": shift.evaluate(layer,z)[0],
                             "direct": find.estimate(original,z)[0]}
                if net is not None:
                    require(net["field"] == i and len(net["weights"]) == 321, "Wrong network")
                    (tx,ty,_), _ = fields.observations(i,cond)
                    predicted["network"] = ann.jets(np.asarray(net["weights"]),z)[0]
                    predicted["interpolation"] = score.conventional(z,tx,ty)
                ref = base[i]
                bounds = intervals[i]
                e2 = {k:ref.error2(y) for k,y in predicted.items()}
                for method,y in predicted.items():
                    stored = float(table[i,cond,method]["e800"])
                    errors.append(abs(score.rel(y,ref.y) - stored))
                    require(abs(math.sqrt(e2[method])-stored)<SCORE_TOL, "Saved score changed")
                for method in BASE:
                    if method!="matched" or cond=="noise":
                        require(float(table[i,cond,method]["e800"]) >= bounds.lo/UNIT-SCORE_TOL,
                                "Base family below certified limit")
                hit = bounds.classify(e2["shifted"])
                require(not hit or layer["accepted"], "Fallback below shape floor")
                # This comparison uses the same field and its fixed observed-data fit.
                exterior = {}
                near = score.Z[1601:2401]
                truth = fields.truth(i, near)[0]
                for method, pred in (("shifted", shift.evaluate(layer,near)[0]),
                                     ("direct", find.estimate(original,near)[0])):
                    stored = table[i,cond,method]["e_out"]
                    require(abs(score.rel(pred,truth)-float(stored)) < SCORE_TOL, "Exterior error mismatch")
                    exterior[method] = stored
                condition_out.append(dict(condition=cond, field=i, family=fields.family(i),
                                          accepted=int(layer["accepted"]), shifted=nearest(e2["shifted"]),
                                          direct=nearest(e2["direct"]), hit=hit,
                                          e_out=exterior["shifted"], direct_e_out=exterior["direct"]))
                if cond != "noise":
                    continue
                require(layer["accepted"], "Expected a retained nominal layer")
                fixed = anchored[i]
                row = dict(field=i, family=fields.family(i), accepted=1,
                           **{m:nearest(r) for m,r in e2.items()},
                           dyadic=decimal(floor_tick(prior[i])),
                           lower=decimal(bounds.lo), upper=decimal(bounds.hi),
                           lower_origin=decimal(fixed.lo), upper_origin=decimal(fixed.hi),
                           margin_pp=decimal(bounds.margin(e2["shifted"])))
                for m in METHODS:
                    row[m+"_old"] = Bracket(prior[i],prior[i]).classify(e2[m])
                    row[m+"_free"] = bounds.classify(e2[m])
                    row[m+"_origin"] = fixed.classify(e2[m])
                row["extra"] = row["shifted_free"] - row["shifted_old"]
                require(row["extra"] in (0,1), "Original hit missing")
                fields_out.append(row)
                for n in (800,1600,3200):
                    if n == 1600:
                        other, error2 = bounds, e2["shifted"]
                    else:
                        grid = np.arange(n+1)/(n/.8)
                        truth = Reference(fields.truth(i,grid)[0])
                        other = truth.certify()
                        error2 = truth.error2(shift.evaluate(layer,grid)[0])
                    grid_out.append(dict(field=i, family=fields.family(i), spacing_pc=800/n,
                                         points=n+1, shifted=nearest(error2), lower=decimal(other.lo),
                                         upper=decimal(other.hi), hit=other.classify(error2)))
    require(tuple(r['field'] for r in fields_out) == IDS, "Wrong nominal cohort")
    require(max(errors)<SCORE_TOL, "Scoring mismatch")
    repeat = {r["field"]:r for r in condition_out if r["condition"]=="repeat"}
    for row in fields_out:
        r = repeat[row["field"]]
        row.update(repeat_error=r["shifted"], repeat_hit=r["hit"])
    return conditions, fields_out, grid_out, condition_out, max(errors)


def summarize(conditions, fields, grids, detail, discrepancy):
    nominal = {r["field"] for r in fields if r["shifted_free"]}
    extra = {r["field"] for r in fields if r["extra"]}
    sensitivity = []
    for name in conditions:
        rows_here = [r for r in detail if r["condition"] == name]
        require(tuple(r["field"] for r in rows_here)==IDS, "Bad condition denominator")
        hits = {r["field"] for r in rows_here if r["hit"]}
        sensitivity.append(dict(condition=name, fields=len(rows_here),
                                accepted=sum(r["accepted"] for r in rows_here), hits=len(hits),
                                overlap_nominal=len(nominal & hits),
                                extra_ids_retained=" ".join(map(str,sorted(extra & hits))),
                                median_e800=median(float(r["shifted"]) for r in rows_here),
                                median_e_out=median(float(r["e_out"]) for r in rows_here)))
    pairs = {(r["condition"],r["field"]):r for r in detail}
    paired = {}
    for metric, col in (("e800","shifted"),("e_out","e_out")):
        a,b = [[float(pairs[c,i][col]) for i in IDS] for c in ("force","exact")]
        require(all(abs(x-y) > SCORE_TOL for x,y in zip(a,b)), "Inconclusive paired ranking")
        paired[metric] = dict(force_median=median(a), exact_median=median(b),
                              force_wins=sum(x<y for x,y in zip(a,b)), pairs=len(a))
    mesh = []
    for n in (801,1601,3201):
        subset = [r for r in grids if r["points"]==n]
        require(tuple(r["field"] for r in subset)==IDS, "Bad grid denominator")
        hits = {r["field"] for r in subset if r["hit"]}
        mesh.append(dict(points=n, spacing_pc=800/(n-1), hits=len(hits),
                         lost=sorted(nominal-hits), added=sorted(hits-nominal)))
    def counters(items):
        return {m:{k:sum(r[m+"_"+k] for r in items) for k in ("old","free","origin")}
                for m in METHODS}
    def width(items,suffix=""):
        return decimal(max(int(r["upper"+suffix].replace(".","")) -
                           int(r["lower"+suffix].replace(".","")) for r in items))
    # Do not rank two errors if rounding could affect the outcome.
    comparisons = {}
    for m in ("network","interpolation","direct"):
        require(all(abs(float(r[m])-float(r["shifted"]))>SCORE_TOL for r in fields),
                "Inconclusive estimator comparison")
        comparisons[m]=sum(float(r[m])<float(r["shifted"]) for r in fields)
    summary = dict(archive=ARCHIVE, doi=DOI, sha256=DIGEST, analysis="retrospective",
                   unit="percentage points", nominal_fields=len(fields), nominal=counters(fields),
                   by_family={f:counters([r for r in fields if r["family"]==f]) for f in ("shelf","upper")},
                   accepted_nominal=sum(r["accepted"] for r in fields),
                   additional_ids=sorted(extra), nominal_ids=sorted(nominal),
                   min_abs_margin_pp=min(abs(float(r["margin_pp"])) for r in fields),
                   max_interval_pp=width(fields),max_interval_origin_pp=width(fields,"_origin"),
                   max_interval_all_grids_pp=width(grids),
                   wins_against_extended=comparisons, max_archived_score_delta_pp=discrepancy,
                   meshes=mesh,force_vs_exact=paired)
    return summary, sensitivity


def refit(root,checks):
    """Optional: run the original single-restart fit in its 36-field batches."""
    import fields, find, score, shift
    z = score.Z[:1601]
    by_id = {(r["condition"],r["field"]):r for r in checks}
    table = read_scores(root/"field")
    report = []
    for cond in fields.CONDITIONS:
        for b in BATCHES:
            ids = range(36*b,36*(b+1))
            obs = [fields.observations(i,cond) for i in ids]
            models = find.solve(find.inputs(obs),b)
            for i,labels,m in zip(ids,obs,models,strict=True):
                r = by_id[cond,i]
                layer = shift.fit(labels,m)
                truth = fields.truth(i,z)[0]
                err = score.rel(shift.evaluate(layer,z)[0],truth)
                direct = score.rel(find.estimate(m,z)[0],truth)
                report.append(dict(condition=cond, field=i, accepted=int(layer["accepted"]),
                                   accepted_matches=int(layer["accepted"]==r["accepted"]),
                                   direct_delta_pp=abs(direct-float(table[i,cond,"direct"]["e800"])),
                                   shifted_delta_pp=abs(err-float(table[i,cond,"shifted"]["e800"]))))
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", type=Path, help="Folder containing the Paper I ZIP")
    parser.add_argument("--out", required=True, type=Path, help="Output directory")
    parser.add_argument("--refit", action="store_true", help="Also rerun all 720 paired fits")
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory() as tmp, threadpool_limits(1):
        root=extract(args.archives/ARCHIVE, Path(tmp))
        conditions, fields, grids, detail, discrepancy = check_archive(root)
        summary,sensitivity = summarize(conditions,fields,grids,detail,discrepancy)
        write_csv(args.out/"fields.csv",fields)
        write_csv(args.out/"grids.csv",grids)
        write_csv(args.out/"conditions.csv",detail)
        write_csv(args.out/"sensitivity.csv",sensitivity)
        (args.out/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
        print(json.dumps(summary["nominal"]),flush=True)
        if args.refit:
            report=refit(root,detail)
            write_csv(args.out/"refit.csv", report)
            maximum = max(max(r["direct_delta_pp"],r["shifted_delta_pp"]) for r in report)
            matches = sum(r["accepted_matches"] for r in report)
            comparison=dict(field_condition_pairs=len(report), decision_matches=matches,
                            max_delta_pp=maximum,
                            max_direct_delta_pp=max(r["direct_delta_pp"] for r in report),
                            max_shifted_delta_pp=max(r["shifted_delta_pp"] for r in report),
                            within_tolerance=bool(maximum<SCORE_TOL and matches==720))
            (args.out/"refit.json").write_text(json.dumps(comparison,indent=2)+"\n")
            print(json.dumps(comparison),flush=True)
            require(comparison["within_tolerance"], "Refit changed under this numerical environment")


if __name__ == "__main__":
    main()
