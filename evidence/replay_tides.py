"""Paper II pulse forecasts. Called from replay.py after both ZIP digests pass."""

import csv
from concurrent.futures import ThreadPoolExecutor
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path

import numpy as np

from nathalia_stellar import TidalModel


def _models(recovery):
    archive = json.loads((recovery / "exhaustive_fit.json").read_bytes())
    fixed = json.loads((recovery / "calibrated.json").read_bytes())
    models = {}
    for row in archive["models"]:
        name = row["branch"] + ("_noise" if row["sample"] == "observed" else "")
        models[name] = TidalModel(row["coefficients"])
    # CBE receives the total input. Omission receives only the background.
    for name, coupling in (("cbe", 0), ("omit", 0), ("fixed", fixed["clean"]),
                           ("fixed_noise", fixed["noisy"])):
        beta = np.zeros(13)
        beta[[0, 3, 7]] = [1, 1, coupling]
        models[name] = TidalModel(tuple(beta))
    return models


def compare_pulses(folder):
    """Regenerate the pulse states and compare every moment and reported RMS."""
    recovery = folder / "recovery"
    spec = spec_from_file_location("_s117_pulse_source", recovery / "simulation.py")
    sim = module_from_spec(spec)
    spec.loader.exec_module(sim)
    models = _models(recovery)
    frequencies = np.asarray(sim.K_TEST)
    with Path(__file__).with_name("pulses.csv").open() as f:
        rms = {(int(r["stream"]), r["method"], float(r["dt"]), r["model"]): float(r["rms"])
               for r in csv.DictReader(f)}

    def launch(i):
        record = json.loads((folder / "resolution" / "runs" / f"pulse_{i}.json").read_bytes())
        config, x0, w0 = sim.world("driven", i)
        state = sim.reference(config, x0, w0, 0, 24)
        scores = {}
        for row in record["predictions"]:
            name, method, dt = row["model"], row["method"], row["dt"]
            key = i, method, dt, name
            complete = name in {"full", "full_noise", "cbe"}

            def force(z, t):
                return sim.total(config, z, t) if complete else sim.field(config, z)

            x, w = state
            features = []
            t = 24
            for stop in (36, 48, 72):
                x, w = models[name].evolve(
                    x, w, force, lambda time: sim.modulation(config, time),
                    start_myr=t, step_myr=dt, steps=round((stop - t) / dt), method=method,
                )
                phase = frequencies[:, 0, None] * x + frequencies[:, 1, None] * w
                features.append(np.r_[np.cos(phase).mean(axis=1), np.sin(phase).mean(axis=1)])
                t = stop
            np.testing.assert_allclose(features, row["features"], atol=1e-11, rtol=0, err_msg=str(key))
            error = np.sqrt(np.mean((np.array(features) - record["reference"]) ** 2))
            np.testing.assert_allclose(error, rms[key], atol=1e-11, rtol=0, err_msg=str(key))
            scores[key] = error
        if len(scores) != 18:
            raise ValueError(f"Incomplete pulse launch {i}")
        return scores

    with ThreadPoolExecutor(max_workers=3) as pool:
        scores = {k: v for row in pool.map(launch, range(20016, 20064)) for k, v in row.items()}
    if scores.keys() != rms.keys():
        raise ValueError("Different pulse conditions in the scores and supplement")
    print("Replayed 48 pulse launches, 864 forecasts and 72,576 phase moments.", flush=True)
