# Predict the vertical force

[Paper I](../papers/paper-I.pdf) studies how a force curve extrapolates beyond the last training height. Use [the worked example](../examples/gravity.py) for a saved equation and a new direct fit. Use [the discovery example](../examples/discovery.py) to train a potential and compare direct and extracted equations on the same synthetic field.

## Start with the measured quantity

The upper branch uses height $z$ in kpc. The restoring force per unit mass is $F=d\Phi/dz$ in $(\mathrm{km}\,\mathrm{s}^{-1})^2/\mathrm{kpc}$. The signed acceleration is $K_z=-F$. The reported gradient is $dF/dz$ in $(\mathrm{km}\,\mathrm{s}^{-1})^2/\mathrm{kpc}^2$. Fitting requires force labels. A measured stellar speed is a different quantity.

The Cartagena Vertical Force Model (CVFM) is

$$
F(z) = Bz + \sum_{j=1}^{p} A_j g_j(z/h_j), \qquad p\leq 3.
$$

Each $g_j$ is one primitive or an ordered composition of two distinct primitives. All amplitudes and the linear slope are nonnegative. Base scales run from 0.006 to 1 kpc.

| Record entry | Function of $u$ |
|---|---|
| `soft` | $u/\sqrt{1+u^2}$ |
| `tanh` | $\tanh u$ |
| `erf` | $\mathrm{erf}(\sqrt{\pi}u/2)$ |
| `atan` | $2\arctan(\pi u/2)/\pi$ |

Apply each chain from left to right. The following parameters come from the extracted row for field 72, nominal noise, in the Paper I supplement.

```python
from nathalia_stellar import CartagenaVerticalForceModel as CVFM

row = {
    "coeff": [96.39164947719222, 321.8151354812288, 2894.3161783451787, 11.144651096990607],
    "ops": [["atan"], ["atan", "tanh"], ["erf"]],
    "heights": [0.16412972338293474, 0.8108038844839567, 0.025053737247052663],
}
model = CVFM.from_record(row)
print(model.predict(1.0))   # F(1 kpc) ~ 2151.08
print(model.gradient(0))    # F'(0) ~ 6071.65
force, gradient = model.evaluate([0.0, 0.5, 1.0])
signed_acceleration = -force
```

The second chain evaluates $\tanh(2\arctan(\pi u/2)/\pi)$. The first coefficient is $B$. Each subsequent coefficient multiplies one chain. The primitive derivatives all equal one at the origin, so the midplane slope is $B+\sum A_j/h_j$ for the base model. Use `export_equation()` to obtain a JSON-compatible record. Save the training and selection provenance separately.

An optional E-CVFM row adds $a[\tanh((z-m)/w)+\tanh(m/w)]$ with `offset=[a,m,w]`. The shifted layer changes the central gradient. Both variants restrict evaluation to the tested positive side, $0\le z\le2.4$ kpc. An asymmetric component above the plane need not have a mirror image below it.

## Fit a field with unseen selection heights

```python
import numpy as np
from nathalia_stellar import CartagenaVerticalForceModel as CVFM

def data(z):
    t = np.tanh(z / 0.18)
    return z, 450*z + 1200*t, 450 + 1200/0.18 * (1 - t*t)

train = data((np.arange(160) + 0.5) * 0.005)
check = data((np.arange(160) + 0.25) * 0.005)
direct = CVFM.fit(*train, selection=check, seed=0)
force_only = CVFM.fit(*train[:2], selection=check[:2], seed=0)
```

Keep the training and selection grids disjoint and strictly increasing within 0–0.8 kpc. Both sets need the same label channels. Use at least five training points and a separate selection set. Reserve the exterior reference values for scoring **after** fitting. The example uses a known synthetic curve inside the model family. Its error describes that one curve.

### How the equation is chosen

Nathalia Stellar Equation Discovery (NSED) uses 16 operator chains on 64 logarithmic scales. For a single field it searches 1,024 distinct pairs, 16 at a time. The first batch is random. Later batches use random draws, scale changes, peaks in training residuals and recombination. Amplitude searches use nonnegative coefficients. The force and slope residuals are divided by 1,600 and 5,500, respectively.

The search retains the pair with minimum selection loss and tests 16 additions ranked by residual projection. For pairs and triples it compares fixed and continuously refined scales. Among candidates within 1% of the minimum selection loss it prefers fewer atoms, then fixed scales. `displaced=True` optionally refits amplitudes and tries one displaced layer. Its selection loss must be strictly below 90% of the base loss. Paper I applied this exploratory extension to the direct route.

### Direct fit, extraction and exact replay

- `CVFM.fit` fits the labels provided by the caller.
- `fit_teacher(*train, selection=check, seed=0).distill(seed=0)` from `nathalia_stellar` uses force and slope predicted by a trained potential at retained heights. The teacher supplies both outputs even if only forces were measured.
- `CVFM.from_record` reads any individual equation row from `field/runs/*_equations.json` or `field/runs/*_shift.json` in the Paper I supplement. This preserves the selected expression without optimizing again. Example rows and expected values are tested in [test_gravity.py](../tests/test_gravity.py).

The standalone search uses the nonnegative integer `seed` in two NumPy random streams, `[11317, seed, 0]` and `[11319, seed, 0]`. The study advanced those streams over groups of 36 fields. A new one-field search can select a different expression even with the same data. Numerical libraries can also affect optimization. Use the archived records for the exact manuscript coefficients.

In the benchmark, both equation routes commonly improved on the neural prediction beyond 0.8 kpc. The planned test did not establish a further benefit from neural extraction over direct fitting. The precision of a force prediction alone cannot establish uniqueness of the underlying expression or identify the true Galactic mass density.

## When displaced layers change the answer

A nonnegative sum of increasing concave functions can only bend downwards. The extended model allows a local rise in slope by adding a shifted term. [Figures 7 and 8](../papers/paper-I.pdf) compare the result with the lowest possible error for **any** concave sequence on each grid. The [field table](../evidence/S119/shape/fields.csv) gives both witnesses for the optimal error and the [replay](../evidence/S119/shape/) checks the same 22 cases at three spacings. Near the plane, a lower force error can coexist with a less accurate slope.
