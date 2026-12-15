"""Regenerate the clean recovery in Paper II or every row of Table 1 with --table."""

from argparse import ArgumentParser

import numpy as np

from nathalia_stellar.tides import calibrate_tide, recover_tide, simulate_system


def run(noisy, full_force):
    def cohort(split, count):
        return [simulate_system(split, i, noisy=noisy, full_force=full_force) for i in range(count)]

    training = cohort("train", 9)
    selection = cohort("choose", 6)
    model = recover_tide(training, selection)
    print("Noisy" if noisy else "Clean", "total" if full_force else "background",
          model.active_terms, flush=True)

    # Rounded numbers from the manuscript enter only after fitting.
    table = {
        (False, False): (1.0000106, .9999942, -.1799972),
        (False, True):  (1.0000102, .9999935, 0),
        (True, False):  (1.0017369, 1.0078165, -.1847297),
        (True, True):   (1.0025324, 1.0092702, 0),
    }
    expected = np.zeros(13)
    expected[[0, 3, 7]] = table[noisy, full_force]
    np.testing.assert_allclose(model.coefficients, expected, rtol=0, atol=5.1e-8)
    np.testing.assert_array_equal(np.flatnonzero(model.coefficients), np.flatnonzero(expected))
    if not full_force:
        fixed = calibrate_tide(training)
        print("Coupling when only amplitude is unknown", fixed.coupling, flush=True)
        np.testing.assert_allclose(fixed.coupling, -.1860253 if noisy else -.1799954,
                                   rtol=0, atol=5.1e-8)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--table", action="store_true", help="Run both fields and both noise designs")
    args = parser.parse_args()
    run(False, False)
    if args.table:
        run(False, True)
        run(True, False)
        run(True, True)
