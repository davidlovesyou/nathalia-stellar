# Reproduce the two studies

The [S119 preprints](../papers/README.md) use the S117 numerical archives. The four PDFs are two studies in English and Spanish. The tagged [software v0.1.0](https://doi.org/10.5281/zenodo.25234654) preserves the original release. Use this checkout for the additional clean training test in section 4.

## 1. Check the reported numbers offline

Run `python evidence/check.py` from the checkout. It validates the SHA-256 digests and recomputes counts, median errors and paired comparisons from the [score tables](../evidence/README.md). Its output includes negative controls and comparisons that missed their thresholds. Confidence intervals, the clean coefficient and the Gaia summaries here are archived inputs. With the package and Matplotlib installed, run `python evidence/preview.py` for the bilingual opening graphics or `python evidence/plot.py` for the detailed comparison.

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

The original Gaia development selection requires upstream material outside these archives. The public checks use aggregate scores. They cannot reconstruct the original star list. No observation of the Galactic acceleration is inferred from those scores. The documented checks use only the released inputs.

## 4. Retrain the main benchmark from seeds

The [retraining script](../evidence/retrain.py) checks both archive digests and runs their programs in temporary folders. Use the Python 3.11.13 reference environment with both unmodified ZIPs in `archives/`. The shorter inventory check omits training.

```sh
python -m pip install -r requirements-replay.txt
python -I -B evidence/retrain.py archives
python -I -B evidence/retrain.py archives --refit --jobs 6
```

Training starts without the stored weights. It uses six batches of 36 nominal-noise challenge fields. After both equation searches, the script compares the selected weights, operators, coefficients, scales and exterior errors with their archived counterparts. See [the reference log](../evidence/verification.txt) for the 216 matching networks, 432 equations and 1,944 error values. This check is sensitive to optimizer and numerical library differences across machines. The ten-condition archive contains more fits than this targeted rerun.

The two velocity analyses restart from aggregate counts. The tidal audit verifies the inputs and the fitted operators. A false flag in the velocity results means that a pre-specified scientific criterion was missed. The numerical replay checks whether that outcome was reproduced.

## 5. Reproduce the S119 extensions

Use `python -I -B tests/test_s119.py` after installing NumPy for a quick, offline cross-check. It reads the supplied tables, checks the sets of fields and the two possible gravitational profiles, solves 24 stacked least-squares problems and evaluates the coefficient identity in Paper II. These checks also run in the repository test suite.

To regenerate the evidence from the two original ZIPs in `archives/`, use the dependencies in [requirements-replay.txt](../requirements-replay.txt) and run the following commands from the root.

```sh
python -I -B evidence/S119/shape/test_audit.py
python -I -B evidence/S119/shape/audit.py archives --out rebuilt/shape --refit
python -I -B evidence/S119/transport/centroids.py archives/Nathalia_Stellar_II_S117_Supplement_David_Cartagena.zip --out rebuilt/transport
```

- **Paper I, pp. 10–12 and 19–20.** [Shape constraints](../evidence/S119/shape/) provides the two certificates, per-field decisions and ten input conditions. The 720 refits repeat direct and displaced fits. They use the archived neural weights for comparison. To rebuild Figures 7 and 8, install ReportLab and run `python -I -B evidence/S119/shape/figures.py --data rebuilt/shape --out figures`.
- **Paper II, pp. 14–15.** [Population means](../evidence/S119/transport/) regenerates 15 starting populations at three integration steps. The 1,080 windows share tracers. Compare the coefficient errors and condition numbers in Table 8 with `centroid_fits.json`.

S119 adds retrospective calculations to the original experiments. The S117 dataset DOIs resolve to their frozen inputs. For the added calculations record the commit of the checkout used, along with Python and dependency versions.
