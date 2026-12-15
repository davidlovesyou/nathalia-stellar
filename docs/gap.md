# Infer a force across a missing height interval

[Paper I](../papers/paper-I.pdf), pp. 14–16 and 19–20 · [Example](../examples/gap.py) · [Implementation](../src/nathalia_stellar/tracers.py)

The question here is how to estimate an **average field** between two observed regions. The inputs are stellar counts and velocity moments from outside the gap. Individual missing stellar positions or velocities remain unknown.

## What to measure

Use two independent catalogues for training and selection. In each, bin the positive vertical coordinate into 1,600 consecutive intervals of width 0.0005 kpc from 0 to 0.8 kpc. Use zero for both arrays in every bin with $0.25 \le z < 0.45$ kpc. The solver rejects hidden observations. The inputs in each bin are

- The count of retained tracers, corrected for detection probability when known.
- The sum of squared vertical velocities, subtracting the measurement variance once per velocity, in (km/s)². Apply the same detection weights used for the counts. If only a random fraction of velocities is available, correct their contributions for that additional sampling.

The supplied example generates these statistics directly. If you have individual observations, the following function handles complete velocity coverage in the two visible regions. Call it separately for each catalogue. Pass heights in kpc, speeds and uncertainties in km/s, and inclusion probabilities in (0,1] on the observed support.

```python
import numpy as np
from nathalia_stellar import fit_gap

def statistics(z, vz, sigma, probability):
    z, vz, sigma, probability = np.broadcast_arrays(z, vz, sigma, probability)
    keep = (z >= 0) & (z < .8) & ((z < .25) | (z >= .45))
    p = probability[keep]
    if not np.all(np.isfinite(p) & (p > 0) & (p <= 1)):
        raise ValueError("Check the observed inclusion probabilities")
    cells = np.floor(z[keep] * 2000).astype(int)
    kinetic = (vz[keep]**2 - sigma[keep]**2) / p
    return (np.bincount(cells, weights=1/p, minlength=1600),
            np.bincount(cells, weights=kinetic, minlength=1600))

def reconstruct(training, selection):
    return fit_gap(*training, selection=selection, pressure=True).predict(.35)
```

## How the inference works

Under stationary one-dimensional dynamics with negligible radial coupling and zero streaming, the vertical Jeans equation gives $dP/dz=-\nu F$. The two segments each use twelve sine functions that vanish at their endpoints. Integration by parts gives a linear constraint on the candidate force for every test function.

$$
\int \nu\psi F\,dz = \int P\psi'\,dz
$$

The algorithm fits nonnegative amplitudes for 2,016 pairs from 64 atoms plus a linear term. It tests a third atom and keeps the shorter model within 1% of the best selection error. This discrete search differs from the force-label search in [the direct method](gravity.md).

The exploratory option `pressure=True` adds a weighted estimate of the potential jump from 0.20 to 0.50 kpc. It uses corrected counts and kinetic sums from the windows 0.15–0.25 and 0.45–0.55 kpc. The pressure ratio depends on the relative sampling rate of those windows. The residual has weight 0.10 before squaring. The potential jump cannot uniquely determine an interior curve.

## Check the selection effect

`python examples/gap.py` uses field 80, the first challenge field in the follow-up. With uniform detection this individual field got worse, from 2.06% error to 2.97%. With uncorrected thinning the pressure fit reached 41.13% error. Accounting for detection on the same observations reduced it to 2.47%.

Across [all 240 follow-up fields](../evidence/pressure.csv) under uniform selection, the median fell from 6.06% to 3.03%. Under unequal detection without a correction, the added constraint made all 240 cases worse. These are controlled simulations. Interpretation of real survey gaps requires a credible selection model.

## Why a gap can admit more than one force

Paper I, Figure 11, constructs two twice continuously differentiable potentials with positive plane-parallel density and the same exterior likelihood. Both give the same force at 350 pc and their gradients differ by a factor of nine. For two possible positive targets x and y, the best common prediction under worst relative error is the harmonic mean 2xy/(x+y). The [exact arithmetic check](../tests/test_s119.py) gives a minimum worst error of 7.5% for the force at 300 pc and 80% for the gradient at 350 pc for this pair. These are bounds for the constructed pair, distinct from the median over 240 simulated fields.
