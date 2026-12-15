"""Weak identification of a driven, one-dimensional stellar population (Paper II).

The fitting API receives no particle IDs, acceleration derivatives, or true coupling.
Positions, velocities and accelerations are dimensionless. Time arguments use Myr.
"""

from collections.abc import Callable, Iterable
from dataclasses import dataclass
from itertools import combinations
from operator import index

import numpy as np
from numpy.typing import ArrayLike, NDArray

# Scales Z0 = 0.35 kpc and V0 = 25 km/s. The last factor converts Myr to seconds
# and kpc to kilometres. Match the order of operations in the archived simulation.
RATE = (31_557_600e6 / 3.085677581491367e16) * 25.0 / 0.35
TERMS = (
    "w", "tanh(w)", "w/(1+w²)",
    "q", "x", "tanh(x)", "x/(1+x²)", "m*x", "m*q", "m*tanh(x)", "m²*x", "m", "1",
)
_FREQUENCIES = np.array([
    (.25, 0), (0, .25), (.5, 0), (0, .5), (.4, .4), (.4, -.4),
    (.8, .2), (.2, -.8), (.75, .75), (.75, -.75), (1.25, .5), (.5, -1.25),
])


def _array(values):
    a = np.asarray(values, dtype=float)
    if not np.isfinite(a).all():
        raise ValueError("All observations and coefficients must be finite")
    return a


def _step(step_myr):
    dt = float(step_myr)
    if not np.isfinite(dt) or dt <= 0:
        raise ValueError("step_myr must be finite and positive")
    return dt


def _drift(w):
    return np.stack((w, np.tanh(w), w / (1 + w * w)))


def _force(x, q, m):
    x, q, m = np.broadcast_arrays(x, q, m)
    h = np.tanh(x)
    return np.stack((q, x, h, x / (1 + x * x), m * x, m * q, m * h, m * m * x, m,
                     np.ones_like(x)))


@dataclass(frozen=True)
class TidalModel:
    """Dimensionless operator. The first three terms govern drift, the rest acceleration."""

    coefficients: tuple[float, ...]

    def __post_init__(self):
        beta = _array(self.coefficients)
        if beta.shape != (len(TERMS),):
            raise ValueError("Expected one coefficient for each of the 13 candidate terms")
        object.__setattr__(self, "coefficients", tuple(beta.tolist()))

    @property
    def coupling(self) -> float:
        """Coefficient of m*x, zero if it was not selected."""
        return self.coefficients[7]

    @property
    def active_terms(self) -> dict[str, float]:
        return {name: a for name, a in zip(TERMS, self.coefficients, strict=True) if a}

    def drift(self, w: ArrayLike):
        """Evaluate dx/dτ at dimensionless velocities w."""
        w = _array(w)
        if not any(self.coefficients[1:3]):
            return self.coefficients[0] * w
        return np.tensordot(self.coefficients[:3], _drift(w), axes=1)

    def acceleration(self, x: ArrayLike, background: ArrayLike, modulation: ArrayLike):
        """Evaluate dw/dτ. Supply the same type of force q used during fitting."""
        x, q, m = map(_array, (x, background, modulation))
        beta = self.coefficients
        # Avoid allocating all ten columns at every kick for the selected
        # Paper II supports. New fits may require the full library below.
        if not any(beta[4:7] + beta[8:]):
            return beta[3] * q + beta[7] * m * x
        return np.tensordot(beta[3:], _force(x, q, m), axes=1)

    def evolve(self, x: ArrayLike, w: ArrayLike, background: Callable,
               modulation: Callable, *, start_myr: float, step_myr: float,
               steps: int, method: str = "DKD"):
        """Advance a population with q(x,t) and m(t) supplied through the last step.

        Use drift–kick–drift (DKD) or kick–drift–kick (KDK). Returns the final
        scaled position and velocity arrays. Both callbacks receive times in Myr.
        """
        x, w = _array(x), _array(w)
        dt = _step(step_myr)
        if x.shape != w.shape or x.size == 0:
            raise ValueError("Positions and velocities must have the same nonempty shape")
        if method not in {"DKD", "KDK"} or index(steps) < 1 or not np.isfinite(start_myr):
            raise ValueError("Expected a finite start, positive step count and DKD or KDK")
        h = dt * RATE

        def force(t):
            value = self.acceleration(x, background(x, t), modulation(t))
            if value.shape != x.shape:
                raise ValueError("Force must match the population shape")
            return value

        if method == "KDK":
            w = w + 0.5 * h * force(start_myr)
        for j in range(steps):
            if method == "DKD":
                x = x + 0.5 * h * self.drift(w)
                w = w + h * force(start_myr + (j + 0.5) * dt)
                x = x + 0.5 * h * self.drift(w)
            else:
                x = x + h * self.drift(w)
                w = w + (0.5 if j + 1 == steps else 1) * h * force(start_myr + (j + 1) * dt)
        return x, w


@dataclass(frozen=True)
class WeakSystem:
    """Rows from one population. Each pair of intervals contributes 24 equations."""

    design: NDArray[np.float64]
    target: NDArray[np.float64]

    def __post_init__(self):
        x, y = _array(self.design), _array(self.target)
        if y.ndim != 1 or not y.size or x.shape != (len(y), len(TERMS)):
            raise ValueError("Expected a nonempty 13-column design and matching 1D target")
        object.__setattr__(self, "design", x)
        object.__setattr__(self, "target", y)


def _observables(x, w, q, m):
    x, w, q, m = map(_array, (x, w, q, m))
    if x.ndim != 1 or not x.size or x.shape != w.shape or x.shape != q.shape or m.ndim:
        raise ValueError("Each epoch needs matching vectors x, w, q and a scalar clock")
    k = _FREQUENCIES
    phase = k[:, 0, None] * x + k[:, 1, None] * w
    sine, cosine = np.sin(phase), np.cos(phase)
    averages = np.r_[cosine.mean(axis=1), sine.mean(axis=1)]
    slope = np.concatenate((-sine, cosine)) / len(x)
    kx, kw = np.tile(k, (2, 1)).T
    drift = (slope @ _drift(w).T) * kx[:, None]
    force = (slope @ _force(x, q, m).T) * kw[:, None]
    return averages, np.column_stack((drift, force))


def _system(epochs, step_myr):
    dt = _step(step_myr)
    moments = [_observables(*epoch) for epoch in epochs]
    if len(moments) < 3 or len(moments) % 2 != 1:
        raise ValueError("Simpson integration needs an odd count of at least three epochs")
    y, a = map(np.asarray, zip(*moments, strict=True))
    design = (a[:-1:2] + 4 * a[1::2] + a[2::2]) * (dt * RATE / 3)
    return WeakSystem(design.reshape(-1, len(TERMS)), (y[2::2] - y[:-1:2]).ravel())


def snapshot_system(positions: Iterable[ArrayLike], velocities: Iterable[ArrayLike],
                    background: Iterable[ArrayLike], modulation: Iterable[float],
                    *, step_myr: float) -> WeakSystem:
    """Build weak equations from equally spaced population snapshots.

    Each epoch takes vectors x, w and q evaluated at x plus one known clock value.
    Pair entries within each epoch. Tracer order and count may vary across epochs.
    Use q = g₀ for recovery or q = g for the supplied-total-force control.
    """
    return _system(zip(positions, velocities, background, modulation, strict=True), step_myr)


def _stack(systems):
    systems = list(systems)
    if not systems:
        raise ValueError("Provide at least one population")
    return np.vstack([s.design for s in systems]), np.concatenate([s.target for s in systems])


def calibrate_tide(training: Iterable[WeakSystem]) -> TidalModel:
    """Fit only c in dx/dτ = w, dw/dτ = q + c m x. Use background-only q."""
    x, y = _stack(training)
    u = x[:, 7]
    if u @ u == 0:
        raise ValueError("No forcing information")
    beta = np.zeros(len(TERMS))
    beta[[0, 3]] = 1
    beta[7] = (u @ (y - x[:, 0] - x[:, 3])) / (u @ u)
    return TidalModel(tuple(beta))


def recover_tide(training: Iterable[WeakSystem], validation: Iterable[WeakSystem]) -> TidalModel:
    """Fit the 13-term library with Paper II's exhaustive support selection.

    Supply separate populations for validation. Each size is optimized on training
    rows. Validation selects the smallest near-minimum model, without refitting.
    """
    x, y = _stack(training)
    u, v = _stack(validation)
    if np.linalg.norm(y) == 0 or np.linalg.norm(v) == 0:
        raise ValueError("Insufficient variation in population averages")
    if not np.any(x[:, 7]):
        raise ValueError("No forcing information")
    gram, target = x.T @ x, x.T @ y
    path = []
    for size in range(1, 8):
        ids = np.array(list(combinations(range(len(TERMS)), size)))
        matrices = gram[ids[:, :, None], ids[:, None, :]]
        ok = np.linalg.cond(matrices) <= 1e11
        if not ok.any():
            raise ValueError(f"No well-conditioned support of size {size}")
        accepted = ids[ok]
        rhs = target[accepted]
        fitted = np.linalg.solve(matrices[ok], rhs[:, :, None])[:, :, 0]
        # Maximizing the explained sum of squares minimizes training error.
        chosen = accepted[np.argmax(np.sum(fitted * rhs, axis=1))]
        values, _, rank, _ = np.linalg.lstsq(x[:, chosen], y, rcond=1e-10)
        if rank != size:
            raise ValueError("Singular weak basis")
        beta = np.zeros(len(TERMS))
        beta[chosen] = values
        relative_error = np.linalg.norm(u @ beta - v) / np.linalg.norm(v)
        path.append((relative_error, beta))
    threshold = 1.02 * min(error for error, _ in path) + 0.00025
    return next(TidalModel(tuple(beta)) for error, beta in path if error <= threshold)


def simulate_system(split: str, population: int, *, noisy: bool = False,
                    full_force: bool = False) -> WeakSystem:
    """Regenerate a Table 1 population, indexed 0–8 for 'train' or 0–5 for 'choose'."""
    from ._tidal_reference import epochs

    return _system(epochs(split, population, noisy, full_force), 3.0 if noisy else 0.5)
