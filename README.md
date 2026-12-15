# NATHALIA STELLAR

[![Scientific checks](https://github.com/davidlovesyou/nathalia-stellar/actions/workflows/check.yml/badge.svg?branch=main)](https://github.com/davidlovesyou/nathalia-stellar/actions/workflows/check.yml) · [Python 3.11+](pyproject.toml) · [MIT](LICENSE) · [CC BY 4.0](NOTICE.md)

**Vertical gravity and stellar tides** · David Cartagena, Independent Researcher · [Español](README.es.md)

Estimate a vertical force from noisy measurements, reconstruct a missing height interval from stellar motions, or recover a time-dependent acceleration from snapshots of a population. Explore the methods and check the numerical results from two **preprints**. Both studies are currently unreviewed.

| Read the study | Run the method | Inspect the evidence |
|---|---|---|
| **I** · [Compact equations predict vertical gravity beyond the fitted region](papers/paper-I.pdf) | [Force equations](docs/gravity.md) · [Missing observations](docs/gap.md) | [216 challenge fields](evidence/fields.csv) · [Pressure experiment](evidence/pressure.csv) |
| **II** · [Recovering tidal accelerations from the collective motion of simulated stars](papers/paper-II.pdf) | [Tidal recovery and forecasting](docs/tides.md) | [48 pulse launches](evidence/pulses.csv) · [Calibration](evidence/correction.csv) |

## What the experiments show

![Median force error on simulated fields fell from 5.757 percent for the network to 0.662 percent for the extracted equation. Recovering the tide improved on omission. The amplitude-only control did better still.](docs/comparisons.png)

Each dot is a simulated field or launch. Diamonds and labels give medians. Smaller errors lie to the left. Vertical jitter separates overlapping points. The panels have different metrics and logarithmic scales. [Data and definitions](evidence/README.md) · [Plot source](evidence/plot.py)

**I · Extrapolation.** With measurements below 800 pc, the extracted equation beat its parent network in 197 of 216 fields from 800 to 1,200 pc. Directly fitting the same family also won 197 times. The planned comparison between routes did not establish an extra benefit from training the network. The Gaia DR4 development checks concern stellar velocities. Their best scores came from the network and histogram interpolation, respectively.

**II · Recovery.** A search over 13 candidate terms recovered a coupling of −0.1799972 for an injected −0.18 with a known background and temporal driver. Recovery beat omission on all 48 clean double-pulse launches at the fine step. Giving the correct spatial form and fitting only its amplitude improved all 48 again. The comparison with full-force collisionless transport depends on step size and update order.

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

For the original coefficients, simulation inputs, additional controls and complete numerical checks, see the [reproduction guide](docs/reproduce.md). Fresh single-field searches and archived batch fits use different random streams. The two kinds of result are explicitly separated.

## Citation and reuse

Cite the [software](CITATION.cff) and the [relevant manuscript](papers/references.bib). The [Spanish translations](README.es.md) cover the same two studies. Original software is under [MIT](LICENSE). See [attribution and scope](NOTICE.md) for the manuscripts, evidence and Gaia credits.
