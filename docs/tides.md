# Recover a driven acceleration from stellar populations

[Paper II](../papers/paper-II.pdf) uses one-dimensional simulations. Supply a static background field and a time signal, then ask which terms account for changes in the **population**. In a clean experiment with the perturbation hidden from the input field, the search selected

$$
\frac{dx}{d\tau}=1.0000106\,w,\qquad
\frac{dw}{d\tau}=0.9999942\,q-0.1799972\,m(\tau)x .
$$

The simulator used a coupling of −0.18. The candidate library included the correct spatial form. This recovery is conditional on that library and the known driver. It is a simulation result, and the coefficient has no direct interpretation as a measurement of the Milky Way.

## Run the paper's fit

Install the package from the repository root, then run the [example](../examples/tides.py).

```sh
python examples/tides.py
python examples/tides.py --table
```

The first command regenerates the clean, background-only branch of Table 1. The second checks all four coefficient rows and both amplitude-only fits against the rounded paper values. Each branch fits nine independent populations and uses six others for model selection. For exact numerical comparisons, limit BLAS to one thread. Different math libraries can change the last digits.

| Snapshots | Force supplied as q | Selected coefficient of mx |
|---|---|---:|
| Clean | Background | −0.1799972 |
| Clean | Total | 0 |
| Noisy | Background | −0.1847297 |
| Noisy | Total | 0 |

A zero means the model omitted the extra term because the total input field already includes the tide. The noisy design changes measurement errors, cadence and sample size together. Each simulation starts with 73,728 tracers. Clean data include 49 epochs spaced by 0.5 Myr. Noisy data include nine disjoint groups of 8,192 tracers spaced by 3 Myr, with added position and velocity errors of 20 pc and 3 km/s. In that branch q is evaluated at the noisy position.

## Fit your own simulated populations

Use scaled variables $x=z/(0.35\,\mathrm{kpc})$, $w=v_z/(25\,\mathrm{km\,s^{-1}})$ and $q=K_z Z_0/V_0^2$ with the same scales. Here $K_z$ is **signed** acceleration. A restoring force points toward the plane. For the recovery branch, evaluate only the background in q. Clock values m are dimensionless. Supply the actual spacing in Myr.

```python
from nathalia_stellar.tides import snapshot_system, recover_tide, calibrate_tide

def fit_populations(training, selection, step_myr):
    def build(populations):
        return [snapshot_system(x, w, q, m, step_myr=step_myr)
                for x, w, q, m in populations]

    train = build(training)
    learned = recover_tide(train, build(selection))
    fixed = calibrate_tide(train)
    return learned, fixed
```

Each population is a tuple of three sequences of vectors and one sequence of scalar clock values. Match x, w and q within an epoch. Tracer counts and ordering can differ across epochs. Use an odd number of at least three equally spaced epochs for Simpson integration. A missing epoch breaks the cadence. Do not simply concatenate observations on either side of a gap. Provide informative clock variation across training populations and reserve separate populations for selection.

For each sine and cosine of 12 linear phases, the algorithm measures the change in a population average over two consecutive intervals. It integrates the candidate derivatives over the same window. This gives 24 equations per window, with correlated rows. The [fitting code](../src/nathalia_stellar/tides.py) evaluates 5,811 subsets of one to seven terms, dropping Gram matrices with condition number above $10^{11}$. Among the best training fits at each size it takes the shortest with relative validation error at most $1.02r+0.00025$, where $r$ is the minimum. The fixed-form comparator supplies the correct structure and estimates only the amplitude.

## Use the fitted dynamics

```python
def forecast(model, x0, w0, q, m):
    print(model.active_terms)
    return model.evolve(x0, w0, background=q, modulation=m,
                        start_myr=24, step_myr=0.0625, steps=192, method="DKD")
```

Here q(x, t) and m(t) are functions of scaled position and physical time in Myr. This advances 12 Myr with drift–kick–drift. Choose `KDK` for kick–drift–kick. Predictions require the future signal. The instantaneous methods `model.drift(w)` and `model.acceleration(x, q, m)` instead take numerical arrays or scalars.

In the separate 48-launch pulse comparison, including the recovered term improved the fine-step forecast relative to omission in all 48 cases. The amplitude-only comparator was more accurate in all 48 when the spatial form was supplied. Using a complete field, rankings were sensitive to step size and update order. Keep the same force information, integrator and resolution when comparing models.

## Evidence boundary

For a quick check of the [48 pulse launches](../evidence/pulses.csv), run `python evidence/check.py`. The [paired checks](../evidence/README.md) use stored scores. Use `python examples/tides.py --table` to regenerate the fits directly from simulation seeds.

With both original supplement ZIPs in one folder, run `python evidence/replay.py /path/to/archives --replay-pulses`. The [forecast replay](../evidence/replay_tides.py) regenerates the initial populations, advances the archived coefficients under all 18 conditions per launch and checks 72,576 phase averages. It scores the new predictions against the archived Runge–Kutta reference.

The [seeded generator](../src/nathalia_stellar/_tidal_reference.py) implements the second cohort in the S117 Paper II supplement, `recovery/simulation.py` and `recovery/calibrate.py`. The step rules follow `resolution/integrate.py`. The example recomputes the coefficient columns of Table 1. For deletion diagnostics, pulse and frequency-sweep scores, missing epochs and estimated-field controls, see the supplement directories `recovery/`, `resolution/`, `time/` and `bridge/`. Those experiments have distinct inputs and denominators.

## When the measured means separate three coefficients

With the spatial terms and driving signal specified, the [first-moment calculation](../evidence/S119/transport/) in Paper II, Table 8, tests whether the background and tide can be separated by population averages. It needs the average of the background acceleration over observed heights. Evaluating the acceleration at the average height need not give that value. The full design has rank three. Using only unforced populations gives rank two because the tidal column vanishes. Even at full rank, the time step affects the fitted tidal coefficient. [Reproduce the table and error identity](reproduce.md).
