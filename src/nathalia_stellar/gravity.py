"""Positive-height vertical force equations from Nathalia Stellar I."""

from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
from scipy.special import erf


def _height(values, limit=2.4):
    z = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(z) & (z >= 0) & (z <= limit)):
        raise ValueError(f"Heights must be finite and in [0, {limit}] kpc")
    return z


def _shape(z, ops, h):
    """Evaluate an atom and its first two derivatives in kpc coordinates."""
    u = z / h
    g, curve = 1 / h, 0.0
    for op in ops:
        if op == "tanh":
            v = np.tanh(u)
            d = 1 - v * v
            dd = -2 * v * d
        elif op == "soft":
            scale = 1 / np.hypot(1, u)
            v, d = u * scale, scale**3
            dd = -3 * u * d / (1 + u * u)
        elif op == "erf":
            q = np.sqrt(np.pi) / 2 * u
            v, d = erf(q), np.exp(-(q**2))
            dd = -np.pi / 2 * u * d
        elif op == "atan":
            q = np.pi / 2 * u
            v, d = np.arctan(q) / (np.pi / 2), 1 / (1 + q * q)
            dd = -(np.pi**2) / 2 * u * d * d
        else:
            raise ValueError(f"Unknown CVFM primitive {op!r}")
        u, g, curve = v, d * g, dd * g * g + d * curve
    return u, g, curve


def _layer(z, centre, width):
    u = np.tanh((z - centre) / width)
    return u + np.tanh(centre / width), (1 - u * u) / width


@dataclass(frozen=True)
class CartagenaVerticalForceModel:
    """Explicit CVFM or E-CVFM. Force is F = dΦ/dz, signed Kz = −F.

    The first coefficient is the linear slope. Each remaining coefficient
    multiplies one chain of primitives, applied in listed order at z/h.
    The optional layer is (amplitude, centre, width). All lengths are kpc.
    """

    coeff: tuple[float, ...]
    ops: tuple[tuple[str, ...], ...]
    heights: tuple[float, ...]
    offset: tuple[float, float, float] = (0.0, 0.0, 1.0)

    def __post_init__(self):
        # Freeze caller-owned arrays as well as the dataclass attributes.
        for name in ("coeff", "heights", "offset"):
            values = np.asarray(getattr(self, name), dtype=float)
            if values.ndim != 1 or not np.isfinite(values).all():
                raise ValueError(f"{name} must be a finite vector")
            object.__setattr__(self, name, tuple(values.tolist()))
        object.__setattr__(self, "ops", tuple(tuple(op) for op in self.ops))
        n = len(self.ops)
        if n > 3 or len(self.coeff) != n + 1 or len(self.heights) != n:
            raise ValueError("Expected one slope and up to three atoms with matching scales")
        if min(self.coeff) < 0 or any(not 0.006 <= h <= 1 for h in self.heights):
            raise ValueError("Expected nonnegative coefficients and scales in [0.006, 1] kpc")
        for chain in self.ops:
            if (len(chain) not in (1, 2) or len(set(chain)) != len(chain)
                    or set(chain) - {"soft", "erf", "tanh", "atan"}):
                raise ValueError(f"Invalid CVFM chain {chain!r}")
        a, m, w = self.offset
        if a < 0 or w <= 0 or (a and not (0.005 <= m <= 0.8 and 0.006 <= w <= 0.4)):
            raise ValueError("Invalid displaced layer parameters")

    @classmethod
    def from_record(cls, record: Mapping):
        """Read one equation from a Paper I row or an export_equation() result."""
        return cls(record["coeff"], record["ops"], record["heights"],
                   record.get("offset", (0.0, 0.0, 1.0)))

    @classmethod
    def fit(cls, height, force, gradient=None, *, selection, seed=0, displaced=False):
        """Run NSED on one field with a separate selection grid.

        Pass F in (km/s)^2/kpc and optionally F' in (km/s)^2/kpc^2.
        Supply selection=(z, F) or (z, F, F') using the same channels.
        Use disjoint heights in [0, 0.8] kpc. Set displaced=True to try
        the exploratory E-CVFM layer with its held-out selection rule.
        """
        from ._search import fit_record

        return cls.from_record(fit_record((height, force, gradient), selection, seed, displaced))

    def evaluate(self, height):
        """Return (F, dF/dz) at scalar or array heights in [0, 2.4] kpc."""
        z = _height(height)
        force = self.coeff[0] * z
        gradient = np.full_like(z, self.coeff[0])
        for a, chain, h in zip(self.coeff[1:], self.ops, self.heights, strict=True):
            value, slope, _ = _shape(z, chain, h)
            force = force + a * value
            gradient = gradient + a * slope
        amplitude, centre, width = self.offset
        if amplitude:
            value, slope = _layer(z, centre, width)
            force = force + amplitude * value
            gradient = gradient + amplitude * slope
        if z.ndim == 0:
            return float(force), float(gradient)
        return force, gradient

    def predict(self, height):
        """Positive restoring force F. Negate this for signed acceleration Kz."""
        return self.evaluate(height)[0]

    def gradient(self, height):
        """Vertical derivative of F in (km/s)^2/kpc^2."""
        return self.evaluate(height)[1]

    def export_equation(self):
        """Return JSON-compatible parameters, excluding experimental metadata."""
        return {
            "coeff": list(self.coeff),
            "ops": [list(chain) for chain in self.ops],
            "heights": list(self.heights),
            "offset": list(self.offset),
        }
