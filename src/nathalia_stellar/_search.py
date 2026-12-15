"""Single-field NSED from Paper I (field/search, find and shift)."""

from functools import lru_cache
from itertools import combinations, permutations

import numpy as np
from scipy.optimize import least_squares, nnls

from .gravity import _height, _layer, _shape

_PRIMITIVES = ("soft", "erf", "tanh", "atan")
_CHAINS = [(p,) for p in _PRIMITIVES] + list(permutations(_PRIMITIVES, 2))
_ATOMS = [(chain, h) for chain in _CHAINS for h in np.geomspace(0.006, 1.0, 64)]


def _vector(force, gradient):
    if gradient is None:
        return force / 1600 / np.sqrt(len(force))
    return np.concatenate((force / 1600, gradient / 5500)) / np.sqrt(len(force))


def _sample(height, force, gradient=None, *, minimum):
    z = _height(height, limit=0.8)
    if z.ndim != 1 or z.size < minimum or np.any(np.diff(z) <= 0):
        raise ValueError(f"Supply at least {minimum} strictly increasing heights")

    def channel(values):
        data = np.asarray(values, dtype=float)
        if data.shape != z.shape or not np.isfinite(data).all():
            raise ValueError("Each label vector must be finite and match the height vector")
        return data

    return z, _vector(channel(force), None if gradient is None else channel(gradient))


def _basis(z, joint, atoms):
    rows = [_vector(z, np.ones_like(z) if joint else None)]
    for chain, h in atoms:
        f, g, _ = _shape(z, chain, h)
        rows.append(_vector(f, g if joint else None))
    return np.asarray(rows)


def _propose(pairs, parents, peak, rng):
    """Keep four fresh pairs, mutate four, target four residuals, cross four."""
    shift = rng.choice([-4, -2, -1, 1, 2, 4], 4)
    columns = (np.arange(4), rng.integers(0, 2, size=4))

    def move(ids):
        block, index = divmod(ids - 1, 64)
        return 1 + 64 * block + np.clip(index + shift, 0, 63)

    pairs[4:8] = parents
    pairs[4:8][columns] = move(parents[columns])
    targets = peak * rng.choice([0.45, 0.75, 1.0, 1.5, 2.0, 3.0], 4)
    scale = np.rint(63 * np.log(targets / 0.006) / np.log(1 / 0.006)).astype(int)
    pairs[8:12] = parents
    pairs[8:12][columns] = 1 + np.clip(scale, 0, 63) + 64 * rng.integers(0, 16, 4)
    pairs[12:, 0] = parents[:, 0]
    pairs[12:, 1] = move(np.roll(parents[:, 1], 1))


def _pair_weights(x, y):
    """Nonnegative ridge on all faces of the three-coefficient orthant."""
    gram = x @ x.transpose(0, 2, 1) + 1e-9 * np.eye(3)
    rhs = x @ y
    beta = np.zeros_like(rhs)
    gains = np.zeros(len(x))
    for count in (3, 2, 1):
        for face in combinations(range(3), count):
            ids = list(face)
            matrix = gram[:, ids][:, :, ids]
            b = rhs[:, ids]
            w = np.linalg.solve(matrix, b[..., None])[..., 0]
            gain = np.sum(w * b, axis=1)
            use = (gain > gains) & (w >= 0).all(axis=1)
            gains[use] = gain[use]
            beta[use] = 0
            beta[np.ix_(use, ids)] = w[use]
    return beta, gains


def _search(z, x, y, check, target, seed):
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")
    draws = np.random.default_rng([11317, int(seed), 0]).integers(1, 1025, (1024, 2))
    rng = np.random.default_rng([11319, int(seed), 0])
    scale = np.linalg.norm(x, axis=1, keepdims=True)
    x, check = x / scale, check / scale
    seen = set()
    lowest = np.inf
    for pairs in np.split(draws, 64):
        if seen:
            residuals = elite_w[0] @ x[elite[0]] - y
            error = (residuals**2).reshape(-1, len(z)).sum(axis=0)
            sums = np.r_[0, np.cumsum(error)]
            peak = z[2 + np.argmax(sums[5:] - sums[:-5])]
            _propose(pairs, elite[:, 1:], peak, rng)
        for row in pairs:
            a, b = sorted(row)
            while a == b or (a, b) in seen:
                a, b = sorted(rng.integers(1, 1025, size=2))
            seen.add((a, b))
            row[:] = (a, b)
        ids = np.column_stack((np.zeros(16, dtype=int), pairs))
        weights, gains = _pair_weights(x[ids], y)
        losses = np.sum((np.einsum("bi,bij->bj", weights, check[ids]) - target)**2, axis=1)
        pick = losses.argmin()
        if losses[pick] < lowest:
            best, lowest = ids[pick].copy(), losses[pick]
        if len(seen) > 16:
            ids = np.vstack((elite, ids))
            weights = np.vstack((elite_w, weights))
            gains = np.r_[elite_gains, gains]
        keep = np.argsort(-gains, kind="stable")[:4]
        elite, elite_w, elite_gains = ids[keep], weights[keep], gains[keep]
    if not np.isfinite(lowest):
        raise ValueError("Search loss is not finite. Check input units and magnitudes.")
    return best


def _refine(z, y, chains, scales, beta, joint):
    """Refine amplitudes and log scale heights with analytic derivatives."""
    n = len(beta)

    @lru_cache(maxsize=1)
    def evaluate(point):
        p = np.asarray(point)
        parts = [_shape(z, op, h) for op, h in zip(chains, np.exp(p[n:]), strict=True)]
        f, g, curvature = np.array(parts).transpose(1, 0, 2)
        # Keep the scaling order of the archival Jacobian. Small roundoff
        # differences here can change a later trust-region update.
        a = 1 / np.sqrt(len(z))
        w = 1000 * p[1:n, None]
        jac = np.empty((len(p), len(y)))
        jac[:n, :len(z)] = np.vstack((z, f)) * (1000 / 1600 * a)
        jac[n:, :len(z)] = -(z * g) * (w * (a / 1600))
        if joint:
            jac[:n, len(z):] = np.vstack((np.ones_like(z), g)) * (1000 / 5500 * a)
            jac[n:, len(z):] = -(g + z * curvature) * (w * (a / 5500))
        return p[:n] @ jac[:n] - y, jac.T

    sol = least_squares(
        lambda p: evaluate(tuple(p))[0], np.r_[beta / 1000, np.log(scales)],
        jac=lambda p: evaluate(tuple(p))[1],
        bounds=(np.r_[np.zeros(n), np.full(n - 1, np.log(0.006))],
                np.r_[np.full(n, np.inf), np.zeros(n - 1)]),
        max_nfev=80, gtol=1e-10, ftol=1e-11, xtol=1e-11,
    )
    return 1000 * sol.x[:n], np.exp(sol.x[n:])


def _extend(z, y, u, target, joint, model):
    """Try the study's optional displaced layer at fixed base scales."""
    atoms = list(zip(model["ops"], model["heights"], strict=True))
    x = _basis(z, joint, atoms).T
    check = _basis(u, joint, atoms).T
    residual = y - x @ model["coeff"]
    centres, widths = np.meshgrid(np.arange(1, 32) * 0.025, [0.012, 0.025, 0.05, 0.1, 0.2])

    def layer(t, centre, width):
        f, g = _layer(t, centre, width)
        return _vector(f, g if joint else None)

    layers = layer(z[:, None], centres.ravel(), widths.ravel())
    projected = layers - x @ np.linalg.lstsq(x, layers, rcond=1e-10)[0]
    gain = np.maximum(projected.T @ residual, 0)**2 / ((projected**2).sum(0) + 1e-22)
    candidates = []
    for j in np.argsort(-gain, kind="stable")[:12]:
        beta, loss = nnls(np.column_stack((x, layers[:, j])), y)
        candidates.append((loss, beta, centres.flat[j], widths.flat[j]))
    _, beta, centre, width = min(candidates, key=lambda row: row[0])

    def pred(p, design, t):
        return 1000 * (design @ p[:-3] + p[-3] * layer(t, p[-2], p[-1]))

    solution = least_squares(
        lambda p: pred(p, x, z) - y, np.r_[beta / 1000, centre, width],
        bounds=(np.r_[np.zeros(len(beta)), 0.005, 0.006],
                np.r_[np.full(len(beta), np.inf), 0.8, 0.4]),
        max_nfev=80,
    )
    p = solution.x
    loss = np.sum((pred(p, check, u) - target)**2)
    baseline = np.sum((check @ model["coeff"] - target)**2)
    if loss < 0.9 * baseline:
        return dict(model, coeff=1000 * p[:-3], offset=(1000 * p[-3], p[-2], p[-1]))
    return model


def fit_record(training, selection, seed, displaced):
    joint = training[2] is not None
    if len(selection) not in (2, 3) or joint != (len(selection) == 3 and selection[2] is not None):
        raise ValueError("Selection must supply the same force and gradient channels as training")
    z, y = _sample(*training, minimum=5)
    u, target = _sample(*selection, minimum=1)
    if np.intersect1d(z, u).size:
        raise ValueError("Use separate training and selection heights")
    x = _basis(z, joint, _ATOMS)
    check = _basis(u, joint, _ATOMS)
    pair = _search(z, x, y, check, target, seed)
    beta, _ = nnls(x[pair].T, y)
    residual = y - beta @ x[pair]
    gain = np.maximum(0, x @ residual)**2 / np.einsum("ij,ij->i", x, x)
    gain[pair] = -1
    triples = []
    for k in np.argsort(-gain, kind="stable")[:16]:
        cols = np.append(pair, k)
        w, loss = nnls(x[cols].T, y)
        triples.append((loss, cols, w))
    _, triple, beta3 = min(triples, key=lambda row: row[0])

    # Prefer two atoms over three, then fixed over refined scales within 1%.
    candidates = []
    for ids, weights in ((pair, beta), (triple, beta3)):
        ops, heights = zip(*(_ATOMS[i - 1] for i in ids[1:]))
        refined = _refine(z, y, ops, heights, weights, joint)
        for coeff, h in ((weights, heights), refined):
            predicted = coeff @ _basis(u, joint, zip(ops, h, strict=True))
            candidates.append((np.sum((predicted - target)**2), dict(coeff=coeff, ops=ops, heights=h)))
    threshold = 1.01 * min(loss for loss, _ in candidates) + 1e-18
    best = next(row for loss, row in candidates if loss <= threshold)
    return _extend(z, y, u, target, joint, best) if displaced else best
