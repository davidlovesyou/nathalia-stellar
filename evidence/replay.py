"""Optional integration test using the two byte-exact, unmodified supplements.

No network requests. Checks both complete ZIP digests before extracting or
running any reference code. Only temporary copies of the archives are used.
"""
import argparse
import csv
from hashlib import file_digest
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np

from nathalia_stellar import CartagenaVerticalForceModel, fit_gap
from nathalia_stellar.neural import _jets
from prepare import prepare

HERE = Path(__file__).resolve().parent
ARCHIVES = {
    "I": "183b53d061ec388b98f205c36e40bfb97681898b046c1b72bd8519d77a946997",
    "II": "8b52169c2e7800197b7c2a205e9626e07a0e792a89df4dcd36179b487a8995d2",
}


def compare_scores(folder):
    # S117 stores reference fields separately from the estimates used to score them.
    sys.path.insert(0, str(folder / "field"))
    sys.path.insert(0, str(folder / "examples"))
    import fields
    import evaluate as reference

    heights = np.array([0., .019, .18, .6, 1., 1.002, 1.8, 2.4])
    checked = 0
    for condition in reference.conditions:
        for i in range(288):
            for record in reference.models(i, condition):
                model = CartagenaVerticalForceModel.from_record(record)
                expected = [reference.evaluate(record, z) for z in heights]
                actual = model.evaluate(heights)
                for values, name in zip(actual, ("F", "gradient"), strict=True):
                    np.testing.assert_allclose(values, [row[name] for row in expected],
                                               rtol=1e-10, atol=1e-9)
                checked += 1
    if checked != 8640:
        raise ValueError("Incomplete model inventory")
    print(f"Verified force and derivative at eight heights for {checked} records.", flush=True)

    with (HERE / "fields.csv").open() as f:
        scores = {(int(r["field"]), r["method"]): r for r in csv.DictReader(f)}
    grid = np.arange(4801) / 2000
    bands = (slice(0, 101), slice(0, 1601), slice(1601, 2401),
             slice(2401, 3201), slice(3201, 4801))
    for family in range(2, 8):
        filename = folder / "field" / "runs" / f"noise_{family}_ann.json"
        for item in json.loads(filename.read_bytes())["rows"]:
            i = item["field"]
            truth, slope = fields.truth(i, grid)
            predictions = [_jets(np.asarray(item["weights"]), grid)]
            for record in reference.models(i, "noise"):
                predictions.append(CartagenaVerticalForceModel.from_record(record).evaluate(grid))
            for method, (f, g) in zip(("network", "direct", "distilled", "shifted"),
                                      predictions, strict=True):
                row = scores[i, method]
                actual = [100*abs(g[0]/slope[0] - 1)] + [
                    100*np.linalg.norm(f[b]-truth[b])/np.linalg.norm(truth[b]) for b in bands
                ]
                expected = [float(row[k]) for k in ("central", "e50", "e800", "e_out", "far", "last")]
                np.testing.assert_allclose(actual, expected, rtol=1e-9, atol=1e-9)
    print("Re-scored 216 fields on the 4,801-point grid from stored weights and formulas.", flush=True)


def refit_tracers(folder):
    # The archived tracer module switches to independent draws. Run it last.
    sys.path.insert(0, str(folder / "tracers"))
    import bridge_scores

    bridge = bridge_scores.bridge
    run = bridge.r
    # The force-label study uses 36 fields per family, the tracer study 40.
    # Drop integrated numerical profiles keyed only by the reused field index.
    run.fields.integrated.cache_clear()
    run.density.cache_clear()
    with (HERE / "tracers.csv").open() as f:
        primary = {int(r["field"]): float(r["missing"]) for r in csv.DictReader(f)
                   if r["method"] == "cvfm"}
    with (HERE / "pressure.csv").open() as f:
        followup = {(int(r["field"]), r["selection"]): r for r in csv.DictReader(f)}
    z = np.arange(500, 900) / 2000

    def check(i, data, pressure, expected):
        model = fit_gap(*data[0], selection=data[1], pressure=pressure)
        truth = run.fields.truth(i, z)[0]
        error = 100*np.linalg.norm(model.predict(z) - truth)/np.linalg.norm(truth)
        np.testing.assert_allclose(error, float(expected), atol=1e-7, rtol=1e-7,
                                   err_msg=f"Field {i}, pressure={pressure}")

    for i in range(80, 320):
        data = next(d for n, _, d in run.sample(i, "hole") if n == 262144)
        check(i, data, False, primary[i])
    bridge.reset()
    for i in range(80, 320):
        for biased in (False, True):
            for n, selection, data in bridge.observed(i, biased):
                if n == 262144:
                    for use, key in ((False, "weak"), (True, "bridge")):
                        check(i, data, use, followup[i, selection][key])
                    if not biased:
                        break
    print("Re-fitted 240 gap profiles and 240 × 3 × 2 pressure comparisons.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", type=Path, help="Directory holding both S117 Supplement ZIPs")
    parser.add_argument("--refit-gaps", action="store_true", help="Also regenerate tracer catalogues")
    parser.add_argument("--replay-pulses", action="store_true",
                        help="Replay pulse forecasts with the original fitted coefficients")
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        base = Path(temp)
        for paper, expected in ARCHIVES.items():
            name = f"Nathalia_Stellar_{paper}_S117_Supplement_David_Cartagena"
            path = args.archives / (name + ".zip")
            with path.open("rb") as f:
                if file_digest(f, "sha256").hexdigest() != expected:
                    raise ValueError(f"Unexpected archive digest for Paper {paper}")
                with ZipFile(f) as archive:
                    archive.extractall(base)
            (base / name).rename(base / paper)
        for paper in ARCHIVES:
            subprocess.run([sys.executable, "-I", "-S", "-B", "verify.py"],
                           cwd=base / paper, check=True)
        dest = base / "tables"
        prepare(base, dest)
        for path in dest.iterdir():
            if path.read_bytes() != (HERE / path.name).read_bytes():
                raise ValueError(f"Table changed: {path.name}")
        print("Regenerated the compact numerical evidence byte for byte.", flush=True)
        if args.replay_pulses:
            from replay_tides import compare_pulses
            compare_pulses(base / "II")
        compare_scores(base / "I")
        if args.refit_gaps:
            refit_tracers(base / "I")


if __name__ == "__main__":
    main()
