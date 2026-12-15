"""Check the preprint comparisons from archived scores using Python 3.11+ only."""
import csv
from hashlib import sha256
import io
import json
import math
from pathlib import Path
from statistics import mean, median

ROOT = Path(__file__).resolve().parent
RECORD_SHA256 = "998d17a808b17fa63032d75f94d91d9093a7ac227b819dd62cc35282227e93c9"


def require(ok, label):
    if not ok:
        raise ValueError(f"Evidence mismatch in {label}")


def checked_bytes(path, digest):
    data = path.read_bytes()
    require(sha256(data).hexdigest() == digest, path.name)
    return data


def index(rows, *columns):
    table = {tuple(r[c] for c in columns): r for r in rows}
    require(len(rows) == len(table), f"duplicate key {columns}")
    return table


def wins(a, b):
    return sum(x < y for x, y in zip(a, b, strict=True))


def ratio(a, b, floor=1e-15):
    return math.exp(mean(math.log(max(x, floor) / max(y, floor))
                         for x, y in zip(a, b, strict=True)))


def paper_one(data, record):
    rows = index(data["fields.csv"], "field", "method")
    ids = [str(i) for i in range(72, 288)]
    bands = ("e_out", "far", "last")

    def force(method, key="e_out"):
        return [float(rows[i, method][key]) for i in ids]

    for method, counts in (("distilled", [197, 203, 207, 188]), ("direct", [197, 204, 208, 190])):
        better = [{i for i, (a, b) in enumerate(zip(force(method, band), force("network", band)))
                   if a < b} for band in bands]
        actual = [len(g) for g in better] + [len(set.intersection(*better))]
        require(actual == counts, method)
        yield f"  {method} vs network, wins per band {actual[:3]}, all three {actual[3]}/216 (post hoc)"

    medians = [median(force(m)) for m in ("network", "distilled", "direct", "matched")]
    require([round(v, 3) for v in medians] == [5.757, 0.662, 0.732, 0.587], "outer medians")
    yield "  Median error (%) in (800,1200] pc, network / extracted / direct / CPU-matched direct"
    yield "    " + " / ".join(f"{m:.3f}" for m in medians)
    a, b = force("distilled"), force("direct")
    p = record["field_primary"]
    estimates = [ratio(a, b, floor=1e-10)]
    for col in ("e800", "e50", "central"):
        estimates.append(mean(x - y for x, y in zip(force("distilled", col), force("direct", col))))
    for value, expected in zip(estimates, p["estimate"], strict=True):
        require(math.isclose(value, expected, abs_tol=1e-14), "paired force estimate")
    passed = [x < y for x, y in zip(p["hi"], (.90, .10, .25, 1), strict=True)]
    require(wins(a, b) == p["wins"] == 118 and passed == p["meets"] == [False, True, True, True]
            and not p["supported"], "planned criteria")
    yield (f"  Planned extraction/direct error ratio {estimates[0]:.3f}, "
           f"95% interval [{p['lo'][0]:.3f}, {p['hi'][0]:.3f}], 118/216 wins. Criteria unmet.")

    fields = [i for i in ids if rows[i, "direct"]["family"] in {"shelf", "upper"}]
    gains = [[float(rows[i, "shifted"][k]) < float(rows[i, "direct"][k])
              for k in ("e800", "central", "e_out")] for i in fields]
    require(len(fields) == 72 and [sum(c) for c in zip(*gains)] == [72, 21, 31]
            and sum(map(all, gains)) == 11, "displaced layer")
    yield "  E-CVFM vs direct in displaced fields, 72/72 interior wins, 11/72 on all three metrics"

    tracer_ids = [str(i) for i in range(80, 320)]
    tracers = index(data["tracers.csv"], "field", "method")
    a, b, c = [[float(tracers[i, m]["missing"]) for i in tracer_ids] for m in ("cvfm", "mesh", "sheet")]
    require(wins(a, b) == 176 and wins(a, c) == 79 and round(ratio(a, b), 6) == .376433, "tracers")
    yield "  Hidden band, CVFM wins 176/240 vs mesh and 79/240 vs sheet"
    pressure = index(data["pressure.csv"], "field", "selection")
    for group, n in (("uniform", 196), ("unadjusted", 0), ("adjusted", 197)):
        a, b = [[float(pressure[i, group][m]) for i in tracer_ids] for m in ("weak", "bridge")]
        require(wins(b, a) == n, group)
        if group == "uniform":
            counts = [sum(v <= 5 for v in col) for col in (a, b)]
            require(counts == [98, 207], "pressure threshold")
            yield (f"  Uniform pressure follow-up, {median(a):.4f}% to {median(b):.4f}% median error, "
                   f"{counts[0]} to {counts[1]} of 240 within 5%")
    yield "  Pressure wins in 240 fields, uniform 196, unequal detection unadjusted 0, adjusted 197"
    sky = record["gaia_brier"]
    gap = record["gaia_gap"]
    require(all(r["n"] == 183115 and r["cut"] == 30 for r in sky)
            and min(sky, key=lambda r: r["brier"])["method"] == "network", "Gaia Brier")
    require(all(r["n"] == 645125 for r in gap)
            and min(gap, key=lambda r: r["nll"])["method"] == "interpolate", "Gaia gap")
    yield "  Gaia DR4 development data, lowest losses for network (Brier) and interpolation (gap)"


def paper_two(data, record):
    tide = record["tide"]
    require(tide["indices"] == [0, 3, 7] and round(tide["coefficient"], 7) == -.1799972,
            "clean coupling")
    yield f"  Archived clean coupling {tide['coefficient']:.7f}, injected -0.18"
    grid = index(data["pulses.csv"], "stream", "method", "dt", "model")
    ids = sorted({i for i, *_ in grid})
    require(len(ids) == 48, "pulse count")

    def pulse(model, method="DKD", dt="0.0625"):
        return [float(grid[i, method, dt, model]["rms"]) for i in ids]

    for panel in record["pulse_primary"]:
        method, step = panel["method"], str(panel["dt"])
        a, b = (pulse(panel[k], method, step) for k in ("model", "baseline"))
        require(math.isclose(ratio(a, b), panel["ratio"])
                and wins(a, b) == panel["wins"] and (panel["hi"] < 1) == (panel["baseline"] == "omit"),
                "planned pulse controls")
    counts = [wins(pulse("full", m, h), pulse("cbe", m, h))
              for h in ("0.25", "0.0625") for m in ("DKD", "KDK")]
    require(counts == [48, 0, 0, 0], "full force")
    yield f"  Full force vs canonical CBE, DKD/KDK at 0.25 and 0.0625 Myr, wins out of 48 {counts}"
    for suffix in ("", "_noise"):
        a = pulse("partial" + suffix)
        require(wins(a, pulse("omit")) == 48 and wins(a, pulse("fixed" + suffix)) == 0,
                "tide controls")
    yield "  Tide recovery at fine DKD, 48/48 vs omission, 0/48 vs fixed form (clean and noisy fits)"

    extra = data["correction.csv"]
    require(len(index(extra, "stream")) == 48 and set(ids).isdisjoint(r["stream"] for r in extra),
            "separate correction cohort")
    old, fine, new, known = [[float(r[k]) for r in extra]
                             for k in ("partial_original", "partial_fine", "partial_extrap", "canonical")]
    gain = median(old) / median(new)
    require(round(gain, 1) == 148.8 and round(median(fine) / median(new), 2) == 9.18
            and wins(new, known) == 0, "calibration")
    yield f"  Variable frequency, original/extrapolated median errors {gain:.1f}, 0/48 vs known field"

    gaps = index(data["epochs.csv"], "fit", "launch", "sign", "window")
    per_fit = []
    for i in range(16):
        pairs = [(str(i), str(j), sign) for j in range(4) for sign in ("-1", "1")]
        per_fit.append(median(float(gaps[key + ("skip",)]["sparse"]) /
                              float(gaps[key + ("bridge",)]["sparse"]) for key in pairs))
    require(round(median(per_fit), 4) == .1731 and sum(x < .95 for x in per_fit) == 15, "epochs")
    yield f"  Missing epochs, median paired ratio {median(per_fit):.4f}, 15/16 fits below 0.95"


def check(root=ROOT):
    record = json.loads(checked_bytes(root / "record.json", RECORD_SHA256))
    data = {}
    for name, digest in record["csv_sha256"].items():
        raw = checked_bytes(root / name, digest)
        data[name] = list(csv.DictReader(io.StringIO(raw.decode(), newline="")))
    return ["Paper I", *paper_one(data, record), "Paper II", *paper_two(data, record)]


if __name__ == "__main__":
    print(*check(), sep="\n")
    print("PASS - S117 score comparisons and archived controls")
