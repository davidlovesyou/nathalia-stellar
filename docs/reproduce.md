# Reproduce the two studies

The repository supports three levels of checking. The four PDFs are two English preprints and their Spanish translations. Software version 0.1.0 accompanies the S117 research record.

## 1. Check the reported numbers offline

Run `python evidence/check.py` from the checkout. It validates the SHA-256 digests and recomputes counts, median errors and paired comparisons from the [score tables](../evidence/README.md). Its output includes negative controls and comparisons that missed their thresholds. Confidence intervals, the clean coefficient and the Gaia summaries here are archived inputs. To rebuild the front-page figure, install Matplotlib separately and run `python evidence/plot.py`.

## 2. Fit an equation or regenerate a simulation

For a close match to the reference environment use Python 3.11.13. Activate a virtual environment and run the following from the checkout on macOS or Linux. Other BLAS implementations and optimizers can affect fitted parameters.

```sh
python -m pip install -c requirements-replay.txt .
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m unittest discover -s tests -v
python examples/gravity.py
python examples/discovery.py
python examples/gap.py
python examples/tides.py --table
```

| Experiment | What is recalculated |
|---|---|
| [Vertical gravity](gravity.md) | A frozen equation and derivative at known heights and a new direct fit. The discovery script trains the 321-parameter potential on synthetic field 72 with the original five checkpoints, then runs two individual searches. The paper used batches of 36. Use the archived fit to obtain its exact terms. |
| [Missing observations](gap.md) | Simulated counts and velocities for one field. Training and selection exclude the entire hidden band. The field labels refer to a different experiment from the force study. |
| [Stellar tides](tides.md) | Nine training and six selection populations for each design. Table 1 checks the four sets of fitted coefficients plus two amplitude controls. The signal and background are supplied. |

## 3. Compare with the full scientific archives

Download both ZIPs from the open Zenodo records and keep their original file names in an `archives/` directory. The archive links identify the data used by the two studies. Cite the [software version](https://doi.org/10.5281/zenodo.25234654) separately.

- [Paper I · Vertical gravity](https://doi.org/10.5281/zenodo.25235667) includes 2,880 neural parameter vectors, one selected state of 321 weights for each field and condition, in `field/runs/*_ann.json`. The fitted equations in `field/equations.jsonl` can be evaluated independently of these weights. The earlier single-field pilot in `motivation/` has scores and expressions only. The velocity fits can be rebuilt from aggregate counts.
- [Paper II · Tidal accelerations](https://doi.org/10.5281/zenodo.25235675) includes simulated population generators, the fitted operators and calibration controls. The historical static experiment starts with the 1,152 supplied force specifications in `bridge/forces.csv`. Replaying the forecasts is distinct from retraining the earlier force estimators.

| Archive | SHA-256 |
|---|---|
| `Nathalia_Stellar_I_S117_Supplement_David_Cartagena.zip` | `183b53d061ec388b98f205c36e40bfb97681898b046c1b72bd8519d77a946997` |
| `Nathalia_Stellar_II_S117_Supplement_David_Cartagena.zip` | `8b52169c2e7800197b7c2a205e9626e07a0e792a89df4dcd36179b487a8995d2` |

```sh
python evidence/replay.py archives --refit-gaps --replay-pulses
```

The [replay script](../evidence/replay.py) verifies both full archive hashes before it runs their reference programs in temporary copies. It validates the two original inventories, rebuilds the six tables and provenance record, compares 8,640 stored fits with a scalar evaluator at eight heights and re-scores 216 fields on a 4,801-point grid. The two flags add independent checks.

- `--refit-gaps` generates 240 masked catalogues and a separate 240-field follow-up with three selection treatments. It refits the weak CVFM and pressure variants and compares gap errors with the archived scores.
- `--replay-pulses` uses stored operator coefficients and the reference simulation to replay 18 configurations per double-pulse launch. It checks 864 forecasts and 72,576 phase moments, along with their RMS errors.

The original supplemental README files specify the complete historical batch searches, additional controls, sensitivity analyses and figure builds. The full archives also cover methods outside this small library.

| Topic | Path in the corresponding supplement |
|---|---|
| I · Equations, selection, optimization, controls | `field/`, `structure/`, `examples/` |
| I · Stellar reconstruction and computational costs | `tracers/`, `performance/`, `transport/` |
| I · Velocity thresholds and histograms | `gaia/`, `observed/` |
| II · Library search and temporal calibration | `recovery/`, `resolution/` |
| II · Missing epochs and estimated fields | `time/`, `bridge/` |
| Both · Figures, manuscript sources and verification | `paper/`, `verify.py`, `SHA256SUMS` |

The original Gaia development selection requires upstream material outside these archives. The public checks use aggregate scores. They cannot reconstruct the original star list. No observation of the Galactic acceleration is inferred from those scores. No survey credentials, live queries, production application, private test split or prior working history are required.
