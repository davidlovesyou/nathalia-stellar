"""Paper I. Evaluate the fitted example and run a separate direct search."""

import numpy as np

from nathalia_stellar.gravity import CartagenaVerticalForceModel as CVFM


# Exact teacher-derived row for field 72, nominal noise, Paper I §4 (page 5).
FIELD_72 = {
    "coeff": [96.39164947719222, 321.8151354812288, 2894.3161783451787, 11.144651096990607],
    "ops": [["atan"], ["atan", "tanh"], ["erf"]],
    "heights": [0.16412972338293474, 0.8108038844839567, 0.025053737247052663],
}


def labels(z):
    """An illustrative, exactly known force and gradient, separate from the study."""
    t = np.tanh(z / 0.18)
    return z, 450 * z + 1200 * t, 450 + (1200 / 0.18) * (1 - t**2)


def main():
    model = CVFM.from_record(FIELD_72)
    print("Paper I, field 72 from the archived coefficients")
    print(f"F(1 kpc) = {model.predict(1):.2f} (km/s)^2/kpc")
    print(f"Kz(1 kpc) = {-model.predict(1):.2f} (km/s)^2/kpc")
    print(f"F'(0) = {model.gradient(0):.2f} (km/s)^2/kpc^2")

    train = (np.arange(160) + 0.5) * 0.005
    check = (np.arange(160) + 0.25) * 0.005
    fitted = CVFM.fit(*labels(train), selection=labels(check), seed=0)
    outside = np.linspace(0.8005, 1.2, 800)
    truth = labels(outside)[1]
    error = np.linalg.norm(fitted.predict(outside) - truth) / np.linalg.norm(truth)
    print("\nNew direct fit to an illustrative profile")
    print(f"Relative force error in (0.8, 1.2] kpc = {100 * error:.4f}%")
    print(fitted.export_equation())


if __name__ == "__main__":
    main()
