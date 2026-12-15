<picture>
  <source media="(max-width: 800px)" srcset="docs/results.narrow.png">
  <img width="100%" src="docs/results.png" alt="Nathalia Stellar. Stellar simulations. Median force error fell from 5.76% to 0.66% beyond the fit and from 6.06% to 3.03% across a gap with uniform detection. Including the recovered tide improved all 48 forecasts over omitting it.">
</picture>

**[David Cartagena](https://orcid.org/0009-0003-4138-0919)** · Independent Researcher · [Español](README.es.md) · [Software DOI](https://doi.org/10.5281/zenodo.25234654)

[![Scientific checks](https://github.com/davidlovesyou/nathalia-stellar/actions/workflows/check.yml/badge.svg?branch=main)](https://github.com/davidlovesyou/nathalia-stellar/actions/workflows/check.yml) · [Python 3.11+](pyproject.toml) · [MIT](LICENSE) · [CC BY 4.0](NOTICE.md)

**Nathalia Stellar** is a Python library for discovering vertical force equations, reconstructing gravity in regions without observations and recovering tidal forces from the collective motion of stars.

*The image maps height against vertical velocity for 73,728 simulated stars. The trails follow a subset over 24 million years.* [Figure source](evidence/preview.py)

## Three results from stellar simulations

**Predict gravity beyond the fitted region.** With force and gradient measurements below 800 pc, the Cartagena Vertical Force Model (CVFM) extracted from a neural network reduced the median force error from **5.76% to 0.66%** between 800 and 1,200 pc. It improved on the network in **197 of 216 fields**. You can export the equation and evaluate it without the network weights. [Try the equation](examples/gravity.py)

**Estimate gravity across a 200 pc gap.** With all observations between 250 and 450 pc withheld, a pressure constraint from stars on either side cut the median error from **6.06% to 3.03%** in an exploratory test with uniform detection. The number of fields within 5% error rose from **98 to 207 out of 240**. [Reconstruct the gap](examples/gap.py)

**Recover a tidal force without tracking individual stars.** With a known background and time signal, the model recovered a coupling of **−0.1799972** for an injected **−0.18** from clean population snapshots. Including the recovered term improved all **48 double-pulse forecasts** over omitting it at the fine time step. [Run the recovery](examples/tides.py)

<details>
<summary><strong>Explore the comparison plot, controls and limits</strong></summary>

![Median force error for the network, extracted and directly fitted equations, and forecast errors for four tidal models.](docs/comparisons.png)

Each point is one simulated field or launch. Diamonds show medians. Lower errors lie to the left. The panels use different metrics and logarithmic scales. [Data and definitions](evidence/README.md) · [Plot code](evidence/plot.py)

- **Two ways to fit CVFM.** Direct fitting also beat the network in 197 of 216 fields, with a median error of 0.732%. The “Matched CPU” row is a direct CVFM fit given about the same CPU time as training and extraction. It reached **0.587%**. The planned comparison did not establish an extra benefit from neural training.
- **Evaluation cost.** After fitting, querying force and gradient at 4,801 heights per field gave a median paired speedup of **9.79×** for the extracted CVFM over the network on one CPU thread of the test machine. See [Paper I, Table 4](papers/paper-I.pdf).
- **Selection matters.** In a separate sample with unequal detection, the uncorrected pressure constraint worsened all 240 estimates. Accounting for the known detection probabilities restored the gain in 197 cases. The Gaia DR4 checks measured velocity predictions. The network and histogram interpolation led their respective tasks.
- **What was supplied.** When given the correct spatial form of the tide, fitting only its amplitude improved all 48 forecasts again. With full force information, comparisons with canonical collisionless transport depend on step size and update order.

</details>

## Read the two preprints

**Edition S119** · [Guide for reviewers](papers/README.md) · [Citations](papers/references.bib)

**New in S119.** A [shape test](evidence/S119/shape/) shows how adding a displaced layer beat the best possible concave force in **22 of 72 simulated fields**, the same cases on all three grids. A [tidal analysis](evidence/S119/transport/) shows when population measurements separate the model’s three coefficients and how the time step affects their estimates.

The two manuscripts are preprints. The Spanish PDFs translate the same studies. The [reproduction guide](docs/reproduce.md) explains how to repeat the 216-field comparison from seeds with the original S117 archives.

| Study | Paper | Methods and evidence |
|---|---|---|
| **I** · Compact equations predict vertical gravity beyond the fitted region | [English](papers/paper-I.pdf) · [Español](papers/paper-I.es.pdf) | [Equations](docs/gravity.md) · [Discovery](examples/discovery.py) · [Missing observations](docs/gap.md) · [Field errors](evidence/fields.csv) · [Pressure](evidence/pressure.csv) |
| **II** · Recovering tidal accelerations from the collective motion of simulated stars | [English](papers/paper-II.pdf) · [Español](papers/paper-II.es.pdf) | [Dynamics](docs/tides.md) · [Forecasts](evidence/pulses.csv) · [Calibration](evidence/correction.csv) |

## Start with a numerical check

From the repository root, Python 3.11 or newer can recompute the main paired comparisons directly from six small tables. This command uses only the standard library and works offline.

```sh
python3 evidence/check.py
```

## Run a scientific example

In a virtual environment, install the local checkout. NumPy and SciPy are the two runtime dependencies. No archive login or telescope catalogue is needed.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
python examples/gravity.py
```

The first example evaluates a stored equation for field 72. At 1 kpc it gives a restoring force of 2,151.08 (km/s)²/kpc and a signed acceleration of −2,151.08 in the same units. It then fits a separate synthetic profile.

| Goal | Command |
|---|---|
| Train the neural potential, extract an equation and compare a direct fit | `python examples/discovery.py` |
| Reconstruct a gap between 250 and 450 pc with and without a pressure constraint | `python examples/gap.py` |
| Regenerate all four fits in Paper II, Table 1 | `python examples/tides.py --table` |
| Run the focused software tests | `python -m unittest discover -s tests -v` |

**Open research archives** · [Paper I · Network weights and equations](https://doi.org/10.5281/zenodo.25235667) · [Paper II · Tidal fits and simulations](https://doi.org/10.5281/zenodo.25235675)

For the original coefficients, simulation inputs, additional controls and complete numerical checks, see the [reproduction guide](docs/reproduce.md). Fresh single-field searches and archived batch fits use different random streams. The two kinds of result are explicitly separated.

## Citation and reuse

Cite the [software](CITATION.cff) and the [relevant manuscript](papers/references.bib). The [Spanish translations](README.es.md) cover the same two studies. Original software is under [MIT](LICENSE). See [attribution and scope](NOTICE.md) for the manuscripts, evidence and Gaia credits.
