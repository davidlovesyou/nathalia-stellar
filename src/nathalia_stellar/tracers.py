"""Weak vertical Jeans reconstruction across the Paper I gap (250–450 pc)."""

from itertools import combinations

import numpy as np
from scipy.special import erf

from .gravity import CartagenaVerticalForceModel

_DZ = .0005
_Z = (np.arange(1600) + .5) * _DZ
_VISIBLE = (_Z < .25) | (_Z >= .45)
_SCALES = np.geomspace(.006, 1., 16)
_ATOMS = [(op, h) for op in ("soft", "erf", "tanh", "atan") for h in _SCALES]
_PAIRS = np.array([(0, i, j) for i, j in combinations(range(1, 65), 2)])


def tracer_grid():
    """Midpoint grid (kpc) for counts and corrected kinetic sums."""
    return _Z.copy()


def _moments(sample, pressure):
    count, kinetic = (np.asarray(v, dtype=float) for v in sample)
    if any(v.shape != _Z.shape or not np.isfinite(v).all() for v in (count, kinetic)):
        raise ValueError("Expected finite count and kinetic arrays on the 1,600-bin grid")
    if np.any(count < 0) or np.any((count == 0) & (kinetic != 0)):
        raise ValueError("Counts must be nonnegative with zero kinetic sums in empty bins")
    if np.any(count[~_VISIBLE]):
        raise ValueError("Remove all observations in [0.25, 0.45) kpc before fitting")
    n = count.sum()
    basis, derivative = [], []
    for left, right in ((0., .25), (.45, .8)):
        keep = (_Z >= left) & (_Z < right)
        if count[keep].sum() <= 0:
            raise ValueError("Both observed intervals need tracers")
        for k in range(1, 13):
            omega = np.pi*k/(right - left)
            phase = omega*(_Z - left)
            basis.append(np.where(keep, np.sin(phase)/omega, 0.))
            derivative.append(np.where(keep, np.cos(phase), 0.))
    design = np.asarray(basis) * (count/n)
    target = np.asarray(derivative) @ (kinetic/n)

    if pressure:
        # The auxiliary equation reuses measured moments from the two sides.
        def totals(low, high):
            cells = (_Z >= low) & (_Z < high)
            return count[cells].sum(), kinetic[cells].sum()

        a, b = totals(.15, .25)
        c, d = totals(.45, .55)
        if min(a, b, c, d) <= 0:
            raise ValueError("Each pressure window needs positive counts and kinetic sums")
        jump = .5 * (b/a + d/c) * np.log(b/d)
        design = np.vstack((design, .1*_DZ*((_Z >= .2) & (_Z < .5))))
        target = np.append(target, .1*jump)
    return design, target


def _best(x, y, check, target, columns):
    """Compare candidates on selection data after a nonnegative ridge fit."""
    size = columns.shape[1]
    scale = np.linalg.norm(x, axis=0)
    if not np.all(np.isfinite(scale) & (scale > 0)):
        raise ValueError("Unusable tracer design")
    normal = x / scale
    gram = normal.T @ normal
    matrix = gram[columns[:, :, None], columns[:, None, :]] + 1e-9*np.eye(size)
    rhs = (y @ normal)[columns]
    best = np.zeros(len(columns))
    weights = np.zeros_like(rhs)
    # The optimum is on a nonnegative face, including the all-zero solution.
    for m in range(size, 0, -1):
        for active in combinations(range(size), m):
            ids = np.asarray(active)
            g = matrix[:, ids[:, None], ids[None, :]]
            v = rhs[:, ids]
            beta = (v / g[:, 0, :] if m == 1
                    else np.linalg.solve(g, v[:, :, None])[:, :, 0])
            gain = np.sum(v * beta, axis=1)
            use = np.flatnonzero((beta >= 0).all(axis=1) & (gain > best))
            best[use] = gain[use]
            weights[use] = 0.
            weights[use[:, None], ids] = beta[use]
    weights /= scale[columns]
    predictions = np.einsum("ij,kij->ik", weights, check[:, columns])
    scores = np.sum((predictions - target)**2, axis=1)
    i = scores.argmin()
    return scores[i], columns[i], weights[i]


def fit_gap(counts, kinetic, *, selection, pressure=False):
    """Infer a CVFM from disjoint training and selection catalogues.

    Each input pair (counts, kinetic) uses 1,600 bins returned by tracer_grid().
    Kinetic is the sum of corrected vertical velocities squared in (km/s)^2,
    after subtracting the measurement variance per velocity. Apply any inverse
    detection weights to both statistics first. The optional pressure constraint
    assumes comparable effective selection on the two sides of the gap.
    """
    train, y = _moments((counts, kinetic), pressure)
    valid, target = _moments(selection, pressure)
    u = _Z[:, None] / _SCALES
    basis = np.column_stack((_Z, u/np.hypot(1, u), erf(np.sqrt(np.pi)*u/2),
                             np.tanh(u), np.arctan(np.pi*u/2)*2/np.pi))
    matrices = (train @ basis, y, valid @ basis, target)
    pair = _best(*matrices, _PAIRS)
    extra = np.delete(np.arange(65), pair[1])
    triples = np.column_stack((np.tile(pair[1], (len(extra), 1)), extra))
    triple = _best(*matrices, triples)
    _, ids, coeff = pair if pair[0] <= 1.01*triple[0] else triple
    atoms = [_ATOMS[j-1] for j in ids[1:]]
    return CartagenaVerticalForceModel(coeff, [(op,) for op, _ in atoms], [s for _, s in atoms])
