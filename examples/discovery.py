"""Train the Paper I teacher on nominal-noise field 72, then extract one formula."""

import json
import numpy as np

from nathalia_stellar import CartagenaVerticalForceModel, fit_teacher


def labels(z):
    # First challenge field, an exponential layer plus a rounded component.
    rng = np.random.default_rng([11303, 42010, 7, 72])
    b, a, h, c, scale, d, k = (rng.uniform(lo, hi) for lo, hi in (
        (180, 740), (650, 1500), (.17, .46), (250, 780), (.38, .81), (18, 115), (.012, .069)
    ))
    force = b*z + a*(-np.expm1(-z/h)) + d*(-np.expm1(-z/k))
    slope = b + a*np.exp(-z/h)/h + d*np.exp(-z/k)/k
    q = 1/np.hypot(1, z/scale)
    return force + c*(z/scale*q), slope + c*(1/scale * q**3)


def sample(role):
    z = (np.arange(160) + (.5 if role == 0 else .25)) * .005
    f, g = labels(z)
    noise = np.random.default_rng([11303, 42010, 53, 72, role, 0]).normal(size=(2, len(z)))
    return z, f + 7.5*noise[0], g + 65*noise[1]


def main():
    train, selection = sample(0), sample(1)
    teacher = fit_teacher(*train, selection=selection, seed=72)
    direct = CartagenaVerticalForceModel.fit(*train, selection=selection, seed=72)
    extracted = teacher.distill(seed=72)
    print("Teacher selected at step", teacher.selected_step, "·", teacher.solver_message)
    print("Extracted CVFM", json.dumps(extracted.export_equation(), indent=2))
    # Evaluate after selection. The individual search stream differs from a batch of 36.
    z = np.arange(1601, 2401) * .0005
    truth = labels(z)[0]
    for name, model in [("network", teacher), ("direct", direct), ("extracted", extracted)]:
        err = 100*np.linalg.norm(model.evaluate(z)[0] - truth)/np.linalg.norm(truth)
        print(f"Field 72 · {name} · exterior relative L2 error {err:.4f}%")


if __name__ == "__main__":
    main()
