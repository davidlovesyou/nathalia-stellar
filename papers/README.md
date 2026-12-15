# Nathalia Stellar · A guide to the evidence

**David Cartagena** · Independent Researcher · [ORCID](https://orcid.org/0009-0003-4138-0919) · [BibTeX](references.bib)

| Preprint · S119 | English | Español | New analysis |
|---|---|---|---|
| I · Compact equations predict vertical gravity beyond the fitted region | [Paper I](paper-I.pdf) | [Artículo I](paper-I.es.pdf) | [Limits of concave force models](../evidence/S119/shape/) |
| II · Recovering tidal accelerations from the collective motion of simulated stars | [Paper II](paper-II.pdf) | [Artículo II](paper-II.es.pdf) | [Information in population means](../evidence/S119/transport/) |

Neither preprint has undergone peer review. The Spanish PDFs translate the English preprints. The S119 analyses revisit the same simulations. They clarify what the data can identify and which results depend on modelling assumptions.

## I · Predicting gravity

**Beyond the last measurement.** The study extracted a compact force equation from each network trained on force and gradient measurements below 800 pc. In the first exterior band, from 800 to 1,200 pc, the extracted equation reduced median force error from **5.76% to 0.66%**. It improved on the network in **197 of 216 fields**. Fitting the same equation family directly to measurements also beat the network 197 times.

- [Field scores](../evidence/fields.csv) · Pair rows by `field` and compare `e_out` for `distilled`, `direct` and `network`. The planned comparison was extraction versus direct fitting. The geometric mean of paired error ratios was 0.920. Its 95% interval of 0.837–1.011 missed the required upper endpoint below 0.90. The three-band comparison in Figure 1 was retrospective.
- [New shape test](../evidence/S119/shape/fields.csv) · Inside 800 pc, a displaced layer let the extended equation beat every concave sequence on the grid in **22 of 72 fields**. In field 150 the equation scored 0.43445%. The earlier bound of 0.41572% left the comparison open. The tighter lower bound of 0.51000% settled it with the same fitted equation. To check Figure 7, compare the table columns `shifted`, `dyadic` and `lower`. The network achieved lower interior errors than the extended equation in all 72 fields.
- [Sensitivity to the data](../evidence/S119/shape/sensitivity.csv) · The [three grid spacings](../evidence/S119/shape/grids.csv) give the same 22 fields. Changing the noise draw retains 20 and adds one. The ten observation designs reuse the same 72 fields.

**Across a gap.** The [first tracer experiment](../evidence/tracers.csv) compared a compact equation with a mesh. A [separate pressure experiment](../evidence/pressure.csv) tested whether stars on either side of a 250–450 pc gap could improve the estimate inside it. Under uniform detection, median error fell from **6.06% to 3.03%** across 240 fields. Ignoring unequal detection reversed that benefit. The two experiments reuse field numbers for different populations.

Figure 11 shows why a successful prediction can still depend on the force family. Two potentials produce the same observable distribution outside the gap but different force gradients inside it. The [Gaia DR4 checks](../evidence/record.json) use aggregate stellar velocities. The force errors above come from simulations.

## II · Recovering a tide

**Finding the missing term.** With the background force and time signal supplied, a search over 13 terms recovered a coupling of **−0.1799972** for an injected **−0.18** in clean simulations. The fit uses population snapshots without matching individual stars across epochs.

- [Double-pulse forecasts](../evidence/pulses.csv) · For drift–kick–drift (DKD) at 0.0625 Myr, the recovered tide (`partial`) beat omission (`omit`) in **48 of 48 launches**. Supplying the spatial form and fitting only its amplitude (`fixed`) improved all 48 further.
- [New first-moment test](../evidence/S119/transport/centroid_fits.json) · Table 8 holds the three selected terms fixed. Select `scope = all` and `rule = Simpson`. The six fits have rank three, so the coefficients are unique within that linear model. Restricting the fits to unforced populations reduces the rank to two and leaves the tidal coefficient undetermined. The [1,080 windows](../evidence/S119/transport/centroid_windows.csv) reuse 15 populations at three resolutions.
- [Missing epochs](../evidence/epochs.csv) · With 15 epochs hidden, fitting complete time windows reduced the paired forecast error by more than 5% over interpolation in **15 of 16 fits** for a localized response.

**Checking the numerical method.** With the entire force supplied, compare `full` with `cbe` in the double-pulse table. At 0.25 Myr, learned coefficients won all 48 DKD comparisons and lost all 48 with kick–drift–kick. At 0.0625 Myr, canonical collisionless transport won with both update orders. In [48 separate launches with changing frequency](../evidence/correction.csv), Richardson extrapolation reduced median forecast error **148.8-fold** relative to the original calibration of the same partial model. This ratio measures prediction error. The canonical model with the true force still achieved the lowest median.

## Reproduce and cite the results

Run `python3 evidence/check.py` from the repository root with Python 3.11 or later to check the [original score tables](../evidence/). The [reference log](../evidence/verification.txt) reports **19** cases under the earlier shape bound. The [S119 shape instructions](../evidence/S119/shape/) reproduce the tighter **22** and the [S119 transport instructions](../evidence/S119/transport/) reproduce Table 8.

| Resource | Scope |
|---|---|
| [Paper I archive · S117](https://doi.org/10.5281/zenodo.25235667) | Includes 2,880 selected neural weight vectors. The [clean training replay](../docs/reproduce.md) covers 216 nominal-noise networks. Reconstructing the original Gaia sample requires additional survey inputs. |
| [Paper II archive · S117](https://doi.org/10.5281/zenodo.25235675) | Includes the simulation generators. The historical transfer test starts from 1,152 stored force estimates. The upstream procedure for those estimates is outside the archive. |
| [Software · v0.1.0](https://doi.org/10.5281/zenodo.25234654) | The [archived source](https://github.com/davidlovesyou/nathalia-stellar/tree/v0.1.0) predates both S119 analyses. |

The Zenodo DOIs identify the software and original datasets. For the manuscripts, use the S119 preprint entries in [references.bib](references.bib). For a specific S119 calculation, include the repository commit you ran.
