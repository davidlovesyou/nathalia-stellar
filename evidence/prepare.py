"""Regenerate the small evidence tables from the two unmodified S117 supplements."""
import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path

MANIFESTS = {
    "I": "80ae5d8094ffa4d12c2521c2ab211dcd840c2faba47f4ccb8f5343396212ca6e",
    "II": "166995eaae3b94d43a7d3514c7c4b3673f64d858dd5f5b3f63b7f315f70732bb",
}


def prepare(source, destination):
    """Validate every input used against the archived release before writing."""
    sources, generated = {}, {}
    for paper, expected in MANIFESTS.items():
        root = source / paper
        if not root.is_dir():
            root = source / f"Nathalia_Stellar_{paper}_S117_Supplement_David_Cartagena"
        manifest = (root / "SHA256SUMS").read_bytes()
        if sha256(manifest).hexdigest() != expected:
            raise ValueError(f"Unrecognized S117 manifest for Paper {paper}")
        for line in manifest.decode().splitlines():
            digest, path = line.split("  ", 1)
            sources[f"{paper}/{path}"] = root / path, digest

    used = {}

    def load(key):
        path, digest = sources[key]
        data = path.read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"Changed source file {key}")
        used[key] = digest
        if key.endswith(".json"):
            return json.loads(data)
        return csv.DictReader(io.StringIO(data.decode(), newline=""))

    def select(name, source_key, columns, keep):
        table = io.StringIO(newline="")
        writer = csv.DictWriter(table, columns.split(), extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(r for r in load(source_key) if keep(r))
        generated[name] = table.getvalue().encode()

    select("fields.csv", "I/field/scores.csv", "field family method central e50 e800 e_out far last",
           lambda r: r["condition"] == "noise" and int(r["field"]) >= 72)
    select("tracers.csv", "I/tracers/scores.csv", "field method missing",
           lambda r: r["condition"] == "hole" and r["n"] == "262144" and int(r["field"]) >= 80)
    select("pressure.csv", "I/tracers/bridge_scores.csv", "field selection weak bridge",
           lambda r: r["model"] == "cvfm" and r["n"] == "262144" and int(r["field"]) >= 80)
    select("pulses.csv", "II/resolution/scores.csv", "stream sign method dt model rms",
           lambda r: r["case"] == "pulse")
    select("correction.csv", "II/resolution/correction_scores.csv",
           "stream canonical partial_original partial_fine partial_extrap", lambda r: True)
    select("epochs.csv", "II/time/scores.csv", "fit launch sign window sparse",
           lambda r: r["law"] == "localized" and r["observation"] == "both")

    tide = next(r for r in load("II/recovery/exhaustive_fit.json")["models"]
                if r["sample"] == "clean" and r["branch"] == "partial")
    record = {
        "field_primary": load("I/field/summary.json")["primary"],
        "gaia_brier": [{k: r[k] for k in ("method", "n", "cut", "events", "brier")}
                       for r in load("I/gaia/summary.json")["primary"]],
        "gaia_gap": [{"method": r["method"], "n": int(r["n"]), "nll": float(r["nll"])}
                     for r in load("I/observed/scores.csv")
                     if r["group"] == "all" and r["band"] == "gap" and r["denominator"] == "1"],
        "tide": {"indices": tide["indices"], "coefficient": tide["coefficients"][7]},
        "pulse_primary": load("II/resolution/summary.json")["paired"],
        "s117_manifests": MANIFESTS,
        "source_sha256": used,
        "csv_sha256": {k: sha256(v).hexdigest() for k, v in generated.items()},
    }
    generated["record.json"] = (json.dumps(record, sort_keys=True, indent=2) + "\n").encode()
    destination.mkdir(parents=True, exist_ok=True)
    for name, data in generated.items():
        (destination / name).write_bytes(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Directory containing both extracted supplements")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    options = parser.parse_args()
    prepare(options.source, options.output)
    print(f"Regenerated six CSV tables and record.json in {options.output}")
