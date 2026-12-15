"""Recreate field 80 in the exploratory pressure study without any project data."""
import numpy as np
from scipy.integrate import cumulative_trapezoid

from nathalia_stellar import fit_gap, tracer_grid


def truth(z):
    # This tracer experiment has its own parameters, independent of field 80
    # in the force-label study. They are used to simulate and score only.
    rng = np.random.default_rng([115144, 80])
    b, a, h, c, scale, d, k = (rng.uniform(lo, hi) for lo, hi in (
        (180, 740), (650, 1500), (.17, .46), (250, 780), (.38, .81), (18, 115), (.012, .069)
    ))
    return b*z + a*(-np.expm1(-z/h)) + d*(-np.expm1(-z/k)) + c*(z/scale*(1/np.hypot(1, z/scale)))


def catalogues(*, thinning=False):
    """Nested draws up to the paper's 262,144 retained positions."""
    z = tracer_grid()
    grid = np.arange(3201) * .00025
    phi = cumulative_trapezoid(truth(grid), grid, initial=0)[1::2]
    density = np.array([.75, .25])[:, None] * np.exp(-phi/np.array([225., 1024.])[:, None])
    detection = np.where(z < .25, 1., np.where(z >= .45, .7 if thinning else 1., 0.))
    prob = (density*detection).ravel()
    prob /= prob.sum()
    rng = np.random.default_rng([115145, 80, int(thinning)])
    data = np.zeros((2, 2, len(z)))
    previous = 0
    for n in ([262144] if thinning else [4096, 16384, 65536, 262144]):
        for role, (counts, kinetic) in enumerate(data):
            sample = rng.multinomial((n-previous)*(3-2*role)//4, prob).reshape(2, -1)
            sums = np.zeros_like(sample, dtype=float)
            keep = sample > 0
            sums[keep] = rng.chisquare(sample[keep])
            counts += sample.sum(0)
            kinetic += np.array([229., 1028.]) @ sums - 4*sample.sum(0)
        previous = n
    return data, detection


def main():
    uniform, _ = catalogues()
    thinned, prob = catalogues(thinning=True)
    corrected = thinned / np.where(prob > 0, prob, 1.)
    for label, (train, valid) in zip(("uniform", "unadjusted", "adjusted"),
                                     (uniform, thinned, corrected), strict=True):
        for pressure in (False, True):
            model = fit_gap(*train, selection=valid, pressure=pressure)
            z = np.arange(500, 900) * .0005
            error = 100*np.linalg.norm(model.predict(z) - truth(z))/np.linalg.norm(truth(z))
            print(f"Field 80 · {label:10} · pressure={str(pressure):5} · gap error {error:.5f}%")


if __name__ == "__main__":
    main()
