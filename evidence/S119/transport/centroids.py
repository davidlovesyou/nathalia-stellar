"""S119 Paper II, retrospective centroid checks on the published S117 simulations.

Run python -I -B centroids.py PATH_TO_THE_ORIGINAL_PAPER_II_ZIP --out new-results
Requires Python 3.11+ and NumPy. Does not download any files.
"""
import argparse
import csv
from hashlib import file_digest, sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np

ARCHIVE = '8b52169c2e7800197b7c2a205e9626e07a0e792a89df4dcd36179b487a8995d2'
SIMULATOR = '7ea39b89bad303bd6868258823902eb135caae201c336598970a2fc782b769bc'
RECORD = 'Nathalia_Stellar_II_S117_Supplement_David_Cartagena'
SPACING = 0.5  # Myr
STEPS = (0.125, 0.0625, 0.03125)  # Myr


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load_simulator(zip_path, tmp):
    # Only the hash-pinned source module is extracted. No fitted weights are read.
    with zip_path.open('rb') as stream:
        require(file_digest(stream, 'sha256').hexdigest() == ARCHIVE, 'Unexpected archive')
        stream.seek(0)
        with ZipFile(stream) as z:
            source = z.read(RECORD + '/recovery/simulation.py')
    require(sha256(source).hexdigest() == SIMULATOR, 'Unexpected simulation module')
    path = tmp / 'simulation.py'
    path.write_bytes(source)
    spec = spec_from_file_location('simulation', path)
    sim = module_from_spec(spec)
    spec.loader.exec_module(sim)
    return sim


def trajectory(sim, split, run, step):
    """Two quadratures over the same 24 one-Myr windows from one KDK run."""
    config, x, w = sim.world(split, run)
    count = int(SPACING / step)
    h = step * sim.RATE
    require(step*count == SPACING and len(x) == 73728, 'Unexpected grid or population')

    def columns(t):
        centre = x.mean()
        return np.array((centre, w.mean(), sim.field(config, x).mean(),
                         sim.modulation(config, t)*centre))

    snapshots = [columns(0.)]
    dense = []
    for epoch in range(48):
        t = epoch*SPACING
        # Use the reference solver's exact operation order. At an interior
        # kick the two half-updates are combined. Record the velocity of
        # each drift and the two endpoint forces separately for diagnostics.
        sums = np.array([0., *(0.5*snapshots[-1][2:])])
        w = w + (0.5*h)*sim.total(config, x, t)
        for j in range(1, count+1):
            sums[0] += w.mean()
            x = x + h*w
            t1 = t+j*step
            scale = .5 if j == count else 1.
            w = w + (scale*h)*sim.total(config, x, t1)
            sums[1] += scale * sim.field(config, x).mean()
            sums[2] += scale * sim.modulation(config, t1)*x.mean()
        dense.append(sums*h)
        snapshots.append(columns(t+SPACING))
    y = np.array(snapshots)
    change = y[2::2, :2] - y[:-1:2, :2]
    simpson = (y[:-1:2, 1:] + 4*y[1::2, 1:] + y[2::2, 1:])*(SPACING*sim.RATE/3.)
    native = np.asarray(dense).reshape(24, 2, 3).sum(axis=1)
    return config['clock'], change, simpson, native


def solve(change, design):
    """One independent drift column, plus two potentially collinear force columns."""
    u, g, t = design.T
    u_norm = np.linalg.norm(u)
    require(u_norm > 0, 'No drift information')
    a = (u @ change[:, 0])/(u @ u)
    matrix = design[:, 1:]
    norms = np.linalg.norm(matrix, axis=0)
    answer = dict(rows=len(design), drift_norm=float(u_norm), background_norm=float(norms[0]),
                  tide_norm=float(norms[1]), a=float(a))
    # Nullity of the tide column means any c gives the same predictions.
    if norms[1] == 0:
        require(norms[0] > 0, 'No background information')
        return dict(**answer, rank=2, kappa=None, b=float(g @ change[:, 1]/(g @ g)), c=None)
    singular = np.linalg.svd(matrix/norms, compute_uv=False)
    b_c, _, rank, _ = np.linalg.lstsq(matrix, change[:, 1], rcond=1e-12)
    require(rank == 2, 'Degenerate force columns')
    return dict(**answer, rank=3, kappa=float(singular[0]/singular[1]),
                b=float(b_c[0]), c=float(b_c[1]))


def block_design(rows):
    """Stack all changes in mean height, followed by all changes in mean velocity."""
    design = np.zeros((2*len(rows), 3))
    design[:len(rows), 0] = rows[:, 0]
    design[len(rows):, 1:] = rows[:, 1:]
    return design


def attribution(change, sparse, native, fit, injected):
    """Post-fit check of the contribution from replacing the native update sums."""
    s, k = block_design(sparse), block_design(native)
    y = change.T.ravel()
    inverse = np.linalg.pinv(s, rcond=1e-12)
    expected_shift = inverse @ ((k-s) @ injected)
    actual_shift = np.array([fit[key] for key in 'abc']) - injected
    residual = np.max(np.abs(y-k @ injected))
    difference = np.max(np.abs(actual_shift-expected_shift))
    require(residual < 1e-12 and difference < 1e-11, 'Discrete identity check failed')
    return dict(native_residual_max=float(residual),
                predicted_shift_abc=expected_shift.tolist(),
                shift_discrepancy_max=float(difference))


def check(sim, out):
    results = []
    rows = []
    for step in STEPS:
        for split, size in [('train', sim.TRAIN), ('choose', sim.CHOOSE)]:
            all_runs = []
            for run in range(sim.OFFSET, sim.OFFSET+size):
                clock, change, sparse, native = trajectory(sim, split, run, step)
                all_runs.append((clock, change, sparse, native))
                for j, (dy, s, k) in enumerate(zip(change, sparse, native, strict=True)):
                    rows.append(dict(split=split, seed_index=run, clock=clock, step_Myr=step,
                                     window_start_Myr=j, dx=dy[0], dw=dy[1],
                                     U_s=s[0], G_s=s[1], T_s=s[2],
                                     U_k=k[0], G_k=k[1], T_k=k[2]))
            for scope in ('all', 'unforced'):
                group = [r for r in all_runs if r[0] == 'none' or scope == 'all']
                require(len(group) == (size if scope == 'all' else size//3), 'Cohort size changed')
                change, sparse, native = (np.vstack(q) for q in zip(*(r[1:] for r in group)))
                for rule, design in [('Simpson', sparse), ('KDK', native)]:
                    fit = solve(change, design)
                    require(fit['rank'] == (3 if scope == 'all' else 2), 'Unexpected rank')
                    if scope == 'all' and rule == 'Simpson':
                        fit.update(attribution(change, sparse, native, fit,
                                               np.array([1., 1., sim.TIDE])))
                    results.append(dict(split=split, scope=scope, step_Myr=step, rule=rule,
                                        populations=len(group), **fit))
                    if scope == 'all':
                        print(split, step, rule, fit['a'], fit['b'], fit['c'], fit['kappa'], flush=True)
                        if rule == 'KDK':
                            # The injected parameters enter this check only after fitting.
                            np.testing.assert_allclose([fit[k] for k in 'abc'], [1.,1.,sim.TIDE],
                                                       rtol=0, atol=1e-11)
    require(len(rows) == 1080 and len(results) == 24, 'Unexpected output size')
    out.mkdir(exist_ok=True, parents=True)
    with (out/'centroid_windows.csv').open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    (out/'centroid_fits.json').write_text(json.dumps(results, allow_nan=False, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory() as td:
        check(load_simulator(args.archive, Path(td)), args.out)
