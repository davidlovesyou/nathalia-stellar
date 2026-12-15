"""Table 1 simulation inputs from Paper II, recovery/simulation.py, cohort two.

Only this generator has access to the injected coupling. The background-only
branch yields measured phase coordinates, background and clock to the fitter.
"""

from operator import index

import numpy as np

from .tides import RATE


def epochs(split: str, population: int, noisy: bool, full_force: bool):
    """Yield simulated observations one epoch at a time, limiting memory use."""
    if split not in ("train", "choose") or not 0 <= index(population) < (9 if split == "train" else 6):
        raise ValueError("Use 'train' with indices 0–8 or 'choose' with indices 0–5")
    rep = 1008 + population
    seed = [42010, 10905, int(split == "choose"), rep]
    rng, noise = (np.random.default_rng(seed + [role]) for role in (0, 1))
    omega = rng.uniform(.57, 1.43)
    angle = rng.uniform(-np.pi, np.pi)
    width = rng.uniform(.7, 1.3)
    scale = rng.uniform(.87, 1.14)
    n = 9 * 8192
    hot = rng.random(n) < rng.uniform(.25, .70)
    x = rng.normal(size=n) * np.where(hot, 1.25, .55) + rng.uniform(-.32, .32)
    w = rng.normal(size=n) * np.where(hot, 1.02, .51)
    w += np.where(hot, rng.uniform(-.37, .37), rng.uniform(-.37, .37))
    w += rng.uniform(-.38, .38) * x + rng.uniform(-.15, .15) * (x*x - 1) / (1 + x*x)

    def clock(t):
        phase = omega * t * RATE + angle
        match (rep + rep // 3) % 3:
            case 0:
                return 0.0
            case 1:
                return np.sin(phase)
            case _:
                return .65 * np.sin(phase) + .4 * np.cos(1.7 * phase)

    def field(z, t, complete):
        match rep % 3:
            case 0:
                b = z / np.hypot(1.0, z / width)
            case 1:
                b = width * np.tanh(z / width)
            case _:
                b = z / (1 + (z / width)**2)
        q = -scale * b - .12 * z
        if complete:
            q -= .18 * clock(t) * z
        return q

    # Use four kick–drift–kick steps per half-Myr snapshot with combined
    # interior kicks, matching the numerical order of the reference integrator.
    h = .125 * RATE
    for i in range(49):
        t = i * .5
        if i:
            w = w + .5 * h * field(x, t - .5, True)
            for j in range(1, 5):
                x = x + h * w
                w = w + (.5 if j == 4 else 1) * h * field(x, t - .5 + .125 * j, True)
        if not noisy:
            yield x, w, field(x, t, full_force), clock(t)
        elif i % 6 == 0:
            group = slice(i // 6 * 8192, (i // 6 + 1) * 8192)
            z = x[group] + noise.normal(0, .020 / .35, 8192)
            v = w[group] + noise.normal(0, 3.0 / 25, 8192)
            yield z, v, field(z, t, full_force), clock(t)
