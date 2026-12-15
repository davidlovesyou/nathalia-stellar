# Recompute the headline comparisons

From the repository root run `python evidence/check.py` with Python 3.11 or later. The script reads six small tables, checks their SHA-256 digests and recomputes the paired comparisons. It needs no additional packages or downloads. A pass means the archived S117 scores agree with the two [S119 preprints](../papers/README.md), including comparisons that missed their planned thresholds. To train the 216 nominal-noise challenge networks from scratch, see the [full instructions](../docs/reproduce.md) and [reference run](verification.txt).

The S119 additions have separate checks. [Shape constraints](S119/shape/) explains the two bounds for 19 and 22 cases. [First moments](S119/transport/) reproduces the 24 fits from the time windows. Run `python -I -B tests/test_s119.py` with NumPy from the repository root to check both sets of supplied results. See [section 5](../docs/reproduce.md) for the full replay.

The tables retain every comparator used in the checks, including the losing cases. Each row is a measurement. Several rows can describe the same physical system. The checks pair by identifier and count strict reductions in error. Ties contribute zero wins to either side.

## Paper I · Vertical gravity

| File | Scope and interpretation |
|---|---|
| [fields.csv](fields.csv) | Nominal noise, 216 simulated challenge fields, seven methods. Errors are percentages. `central` is the central slope error. The force columns `e50`, `e800`, `e_out`, `far` and `last` cover [0,50], [0,800], (800,1200], (1200,1600] and (1600,2400] pc respectively. |
| [tracers.csv](tracers.csv) | Error (%) in the missing 250–450 pc band for 240 other fields with 262,144 sampled positions each. Compare the five methods within each field. |
| [pressure.csv](pressure.csv) | Another 240 fields using the same numerical identifiers as the tracer trial. Compare weak Jeans fits with and without the pressure constraint within each detection scenario. Never join the two cohorts by field number. |
| [record.json](record.json) | Archived confidence intervals and two Gaia DR4 development summaries. The Brier score concerns a speed threshold. The gap score concerns a velocity histogram. Both measure prediction of velocities, with no direct stellar acceleration labels. Credit ESA/Gaia/DPAC. |

The planned comparison uses the geometric mean of per-field extracted (`distilled`) over direct CVFM error ratios in the first exterior band. The analysis floors both errors at 1e-10 percent. Support required a 95% upper endpoint below 0.90 and three interior criteria. The first condition failed. The joint count against the network across the three exterior bands was retrospective. `matched` gives the direct fit a comparable CPU budget.

## Paper II · Simulated tides

| File | Scope and interpretation |
|---|---|
| [pulses.csv](pulses.csv) | Dimensionless RMS per launch on 48 pulses. Compare full-field transport to the canonical collisionless Boltzmann equation (CBE) within each integration order and time step in Myr. For the recovered tide, compare against omission and the simpler amplitude-only fit. The background and temporal signal were supplied. |
| [correction.csv](correction.csv) | Exploratory follow-up on 48 distinct launches with changing frequency. The 148.8 factor divides the median RMS of the original partial fit by the median after extrapolating its coefficients. Canonical transport here receives the true force. |
| [epochs.csv](epochs.csv) | Localized signal with thinning and noise. For each of 16 fits, take the median of eight paired sparse RMS ratios from four launches under both signs. `skip` uses complete windows, `bridge` interpolates the missing epochs, and `all` retains all epochs. |

The tidal coefficient and bootstrap endpoints come from the archived fits and summaries. This check does not refit the models, rerun the simulations, resample intervals or query Gaia.

## Rebuild these tables

Extract the two original S117 supplement ZIPs into one directory, keeping their original folder names or naming those folders `I` and `II`. To regenerate without replacing the checked-in tables, run the following command.

```sh
python evidence/prepare.py /path/to/extracted-supplements --output rebuilt
```

The resulting six CSVs and `record.json` should be byte-identical to the copies here. The script pins the SHA-256 digest of each release manifest and checks every input it reads. The record lists the paths and digests of those inputs. Each full supplement includes its own `README.md`, `verify.py`, experiment protocols, generators and further controls. Use those instructions for the wider analyses and for the limits on reconstructing the original Gaia sample.
