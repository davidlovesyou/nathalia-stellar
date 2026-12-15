# A sharper concavity test for vertical gravity

Nathalia Stellar I · David Cartagena · S119 · 15 December 2026

**In 22 of 72 simulated fields with displaced layers, E-CVFM attained a lower interior force error than any concave sequence on the evaluation grid.** The S118 test proved 19 such cases. The tighter certificate adds fields 150, 178 and 258 using the same fitted curves. This retrospective analysis leaves the original hypothesis test and the [S117 archive](https://doi.org/10.5281/zenodo.25235667) intact.

| Method | Old dyadic test | Free concave sequence | Nondecreasing concave sequence with H(0) = 0 |
|---|---:|---:|---:|
| E-CVFM | 19 | 22 | 22 |
| Neural potential | 50 | 52 | 52 |
| Interpolation | 31 | 33 | 34 |

A count measures how often the estimator crosses a restriction on **shape**. E-CVFM improved on direct CVFM in all 72 interior comparisons, while the network beat E-CVFM in all 72 and interpolation beat it in 45. The separate 197/216 extrapolation result uses an extracted equation and the first exterior band across six challenge families.

## Run the checks

The offline tests check analytic examples, outward rounding, input safeguards and the supplied results. To regenerate the tables, download just [the original Paper I ZIP](https://zenodo.org/records/25235667) to an archive directory and retain its name. Run these commands in this folder with Python 3.11 or newer.

```sh
python -I -B test_audit.py
python -I -B audit.py /path/to/archives --out rebuilt
python -I -B audit.py /path/to/archives --out refitted --refit
```

The reference environment was Python 3.11.13, NumPy 2.3.0, SciPy 1.15.2 and threadpoolctl 3.6.0 on macOS arm64. The script checks the complete SHA-256 digest before extracting and importing the original programs in a temporary directory. It needs neither a project checkout nor survey data.

- The **default** evaluates stored fits, regenerates the synthetic references and interpolation, reconstructs the two concavity tests, and checks errors against the archived CSV. It uses the network weights without retraining the networks.
- **`--refit`** additionally runs the original direct search and displacement selection for both batches of 36 under each of ten observation conditions. The 720 paired fits reproduced all acceptance decisions and both sets of interior scores exactly here. This check reports differences and rejects a changed decision or an absolute error discrepancy of at least 10⁻⁸ percentage points. Different optimizer and math-library builds can affect the results of this extra test.

## Read the files

- [fields.csv](fields.csv) contains the 72 nominal cases, one per field. IDs 144–179 are paired layers (`shelf`), and 252–287 are single upper layers (`upper`). All four model errors refer to the interior from 0 through 800 pc. The `shifted` column uses the extension rule. The `dyadic` column gives the earlier lower bound. The columns `lower` and `upper` enclose the minimum error of any concave sequence. The suffix `_origin` adds H(0) = 0 and nonnegative slope. The sign of `margin_pp` is positive for a strict improvement. Its absolute value is a conservative lower bound on the separation. Binary flags `_old`, `_free` and `_origin` identify improvements for each test. The `extra` flag marks the three newly certified cases.
- [grids.csv](grids.csv) gives 216 grid evaluations. The same 22 field IDs cross the bound at spacings of 1, 0.5 and 0.25 pc. The three resolutions use the same nominal fits. A continuum result would require an additional argument.
- [conditions.csv](conditions.csv) contains 720 paired observations. `accepted` records the layer-selection rule and `hit` records a crossing of the free concavity floor. `shifted` and `direct` are the interior errors. `e_out` and `direct_e_out` are the corresponding archived errors in (800, 1,200] pc. All force errors are relative L2 percentages. On fallback the shifted model retains the direct fit.
- [sensitivity.csv](sensitivity.csv) reports the denominator, retained layers, crossings, overlap with nominal crossings, which newly certified IDs remain, and medians of the extension-rule errors by design. The same 72 fields recur in every row. Under a fresh noise draw, 21 fields cross, with 20 common to the original 22 including all three new cases. Fields 162 and 278 leave the set and 171 enters.
- [summary.json](summary.json) reports the main counts and numerical tolerances. [refit.csv](refit.csv) and [refit.json](refit.json) report the optional re-fitting check against full-precision archived errors, separately from the shape audit.

The observation designs are `noise` (nominal), `repeat` (new noise), `exact` (exact force and gradient), `force` (exact force only), `force_noise` (noisy force only), `strong` (fourfold noise), `gap` (central omission), `hole` (250–450 pc omitted), `random` (random thinning) and `selection` (height-dependent retention and noise). See the archive's `field/fields.py` for all masks and random streams. The omission tests here concern force labels. The pressure experiment in Paper I uses different fields and a different observation model.

With exact force alone the extension rule crossed the bound 28 times, versus 23 with exact force and gradient. Force alone lowered interior error in 43 of 72 pairs but lowered exterior error in only 16. These counts do not identify a causal explanation or justify dropping gradients for new observations.

## Why the interval is valid

For a reference vector F, the error of H is 100 ‖H − F‖₂ / ‖F‖₂. Let D take consecutive second differences. Concavity means DH ≤ 0 on this equally spaced grid. For any nonnegative multipliers λ, the vector v = Dᵀλ satisfies vᵀH ≤ 0. Cauchy–Schwarz then bounds the minimum error from below by 100 max(0, vᵀF) / (‖v‖₂ ‖F‖₂), using zero for the zero witness. A feasible candidate H supplies an upper bound.

The old test uses one nonnegative chord witness per dyadic spacing, retaining the largest bound. The new search proposes a piecewise-linear curve by tridiagonal least squares at a set of knots and obtains candidate multipliers by double summation of the residual from the right boundary. Removing or adding knots affects tightness. The proof relies on independently checked feasible witnesses.

The audit converts sampled binary64 values to exact integers over powers of two. For the primal witness, running minima of the proposed slopes enforce discrete concavity. For the dual witness, clipped multipliers are multiplied by 2²⁴ and rounded to nonnegative integers. Scaling all multipliers does not change the bound. In the origin test, v₀ can be set to zero since H₀ = 0. The primal is checked to start at zero and have nonnegative final slope, which implies nonnegative slope everywhere by concavity.

All squared relative errors and certificate endpoints use rational arithmetic. Integer square roots round the printed lower and upper endpoints outward to 14 decimal places. Read those columns as decimal strings if retaining the directed rounding is important. A field is classified only when its error and the appropriate bound are separated by more than 10⁻⁸ percentage points. Near ties abort the calculation. A hit under the old test is sufficient and a miss is inconclusive. A miss under the new test requires an explicit concave curve with strictly lower error than the evaluated model. These certificates apply to the sampled numerical vectors, conditional on their generation and the stated finite grids.

## Rebuild Figures 7 and 8

Install ReportLab (reference version 4.4.10) and run `python -I -B figures.py --out figures` in this folder. It produces vector PDF figures in English under `figures/I` and Spanish under `figures/I_es`. To use freshly generated data, add `--data refitted`. The diamond in Figure 7 is the new lower bound minus the extended fit error. The ring uses the earlier dyadic bound. Figure 8 orders fields by ID within each family.
