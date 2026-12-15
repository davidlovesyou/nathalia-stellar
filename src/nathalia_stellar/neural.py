"""Neural teacher for the extracted CVFM route of Paper I (field/ann.py)."""

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import minimize

from .gravity import CartagenaVerticalForceModel, _height

_WIDTH = 16
_CHECKPOINTS = (100, 350, 700, 1050, 2100)


def _initial(seed):
    rng = np.random.default_rng([113, 911, seed])
    return np.r_[0., rng.uniform(-1, 1, 2 * _WIDTH),
                 rng.uniform(-0.25, 0.25, _WIDTH * (_WIDTH + 1)), np.zeros(_WIDTH)]


def _jets(p, height, targets=None):
    """Propagate two spatial derivatives of Φ, then backpropagate the loss."""
    d = _WIDTH
    b = p[0]
    w1, b1 = p[1:1+d], p[1+d:1+2*d]
    w2 = p[1+2*d:-2*d].reshape(d, d)
    b2, w3 = p[-2*d:-d], p[-d:]
    z = np.asarray(height).reshape(-1, 1)
    x = (z / .2)**2
    dx = 50 * z

    h = np.tanh(x * w1 + b1)
    m = 1 - h*h
    t = dx * w1
    dh = m * t
    d2h = m * (50*w1 - 2*h*t*t)
    f = np.tanh(h @ w2 + b2)
    n = 1 - f*f
    u = dh @ w2
    v = d2h @ w2
    df = n * u
    d2f = n * (v - 2*f*u*u)
    force = 1000 * (dx[:, 0]*b + df @ w3)
    slope = 1000 * (50*b + d2f @ w3)
    if targets is None:
        return force, slope

    y, a = targets
    size = len(force)
    ry = (force - y) / 1600
    ra = (slope - a) / 5500 if a is not None else np.zeros_like(force)
    loss = (ry @ ry + ra @ ra) / size
    sy = ry * (2000 / (size * 1600))
    sa = ra * (2000 / (size * 5500))
    grad = np.empty_like(p)
    grad[0] = sy @ dx[:, 0] + 50 * sa.sum()
    grad[-d:] = sy @ df + sa @ d2f
    gu, gv = sy[:, None] * w3, sa[:, None] * w3
    # Reverse the second tanh on its value and its two derivative channels.
    q = (gu*u + gv*(v - 2*f*u*u)) * (-2*f) - 2*gv*n*u*u
    g0, g1, g2 = n*q, n*(gu - 4*gv*f*u), n*gv
    grad[-2*d:-d] = g0.sum(axis=0)
    grad[1+2*d:-2*d] = (h.T @ g0 + dh.T @ g1 + d2h.T @ g2).ravel()
    gh, gd, gr = g0 @ w2.T, g1 @ w2.T, g2 @ w2.T
    g = m * (gh - 2*h*(gd*t + gr*(50*w1 - 2*h*t*t)) - 2*gr*m*t*t)
    grad[1+d:1+2*d] = g.sum(axis=0)
    grad[1:1+d] = x[:, 0] @ g + dx[:, 0] @ (m*(gd - 4*h*t*gr)) + 50*(m*gr).sum(axis=0)
    return loss, grad


def _observations(height, force, gradient=None):
    z = _height(height, limit=.8)
    if z.ndim != 1 or z.size < 5 or np.any(np.diff(z) <= 0):
        raise ValueError("Supply at least five increasing heights in each sample")
    y = np.asarray(force, dtype=float)
    a = None if gradient is None else np.asarray(gradient, dtype=float)
    for values in (y,) if a is None else (y, a):
        if values.shape != z.shape or not np.all(np.isfinite(values)):
            raise ValueError("Expected one finite label of each type per height")
    return z, y, a


@dataclass(frozen=True)
class NeuralPotential:
    """Selected network and the two grids used for extraction, lengths in kpc."""

    weights: tuple[float, ...] = field(repr=False)
    training_grid: tuple[float, ...] = field(repr=False)
    selection_grid: tuple[float, ...] = field(repr=False)
    selected_step: int
    solver_message: str

    def evaluate(self, height):
        """Evaluate (F, dF/dz). There is no sign constraint on this network."""
        z = _height(height)
        f, g = _jets(np.asarray(self.weights), z)
        if z.ndim == 0:
            return float(f[0]), float(g[0])
        return f.reshape(z.shape), g.reshape(z.shape)

    def distill(self, *, seed=0):
        """Fit an equation to both neural outputs at the original retained heights."""
        z, s = self.training_grid, self.selection_grid
        return CartagenaVerticalForceModel.fit(
            z, *self.evaluate(z), selection=(s, *self.evaluate(s)), seed=seed
        )


def fit_teacher(height, force, gradient=None, *, selection, seed=0):
    """Train the Paper I two-layer potential on force and optional gradient labels.

    Keep training and selection separate. Both inputs have the same units and
    channel conventions as CartagenaVerticalForceModel.fit. The seed corresponds
    to the field index used for the archived initialization.
    """
    z, y, a = _observations(height, force, gradient)
    s, sy, sa = _observations(*selection)
    if (a is None) != (sa is None) or np.intersect1d(z, s).size:
        raise ValueError("Use disjoint grids with the same label channels")
    if not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError("Use a nonnegative integer seed")
    checkpoints = {}
    iteration = 0

    def retain(p, step):
        f, g = _jets(p, s)
        loss = np.mean(((f - sy) / 1600)**2)
        if sa is not None:
            loss += np.mean(((g - sa) / 5500)**2)
        if not np.isfinite(loss):
            raise ArithmeticError("Nonfinite selection loss")
        checkpoints[step] = (loss, tuple(p.tolist()))

    def callback(p):
        nonlocal iteration
        iteration += 1
        if iteration in _CHECKPOINTS:
            retain(p, iteration)

    opt = minimize(_jets, _initial(seed), args=(z, (y, a)), jac=True,
                   method="L-BFGS-B", callback=callback,
                   options=dict(maxcor=50, ftol=1e-14, gtol=1e-10,
                                maxiter=_CHECKPOINTS[-1], maxls=40))
    if opt.nit not in checkpoints:
        retain(opt.x, opt.nit)
    best = min(checkpoints, key=lambda i: checkpoints[i][0])
    return NeuralPotential(checkpoints[best][1], tuple(z), tuple(s), int(best), str(opt.message))
