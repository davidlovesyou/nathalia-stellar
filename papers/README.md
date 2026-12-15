# Nathalia Stellar · Notes for scientific review

**David Cartagena** · Independent Researcher · [ORCID](https://orcid.org/0009-0003-4138-0919)

The two S118 English manuscripts address distinct questions. Their Spanish counterparts provide reading translations. Both are preprints. The DOI links below cite the archived inputs and the software.

## Paper I · Predicting vertical gravity

[English](paper-I.pdf) · [Español](paper-I.es.pdf) · [Evidence](https://doi.org/10.5281/zenodo.25235667)

Can a compact force equation extrapolate beyond the heights used to fit it? The most useful checks are the nominal paired analysis on 216 fields, the spatially masked tracer test and the separate velocity tests from Gaia. The comparison between the two equation-fitting routes is distinct from either route's comparison to a network.

1. Compare Figure 1 with Tables 1 and 2. The all-band count is retrospective. The planned test is the first exterior band and three interior criteria. The direct route under a comparable CPU budget is a sensitivity control.
2. Assess how the finite model family, selection function and optional pressure constraint affect recovery. Review the pair of indistinguishable fields before interpreting uniqueness.
3. Use Appendix A and the [clean replay](../docs/reproduce.md) to separate the 216 freshly trained nominal-noise comparisons from the larger archive of 2,880 selected networks. The historical single-field pilot is a separate diagnostic. The survey checks start from aggregate counts.

## Paper II · Identifying a time-dependent force

[English](paper-II.pdf) · [Español](paper-II.es.pdf) · [Evidence](https://doi.org/10.5281/zenodo.25235675)

Can snapshots of stellar populations recover a missing spatial term when the time dependence is supplied? The work distinguishes recovery of a tidal component from discretization errors learned from the simulation.

1. Compare the selected operator with an omitted tide and with a known spatial form whose amplitude alone is fitted. Inspect the effect of supplying the full force before comparing numerical methods.
2. Repeat Table 1 and check the reversal under changes to time step and order of updates. The factor 148.8 concerns a separate calibration comparison within the learned model.
3. Distinguish regenerating the double-pulse populations from reusing earlier static-force estimates. The historical bridge uses earlier supplied fits and is independent of the new CVFM representation.

## Reproducibility and scope

[Software DOI](https://doi.org/10.5281/zenodo.25234654) · [Source at the archived tag](https://github.com/davidlovesyou/nathalia-stellar/tree/v0.1.0) · [References for research assets](references.bib)

The frozen S117 archives include the earlier manuscript versions. S118 updates presentation, availability and verification details. The [audit log](../evidence/verification.txt) reports an internal rerun on the reference system. It uses the public files and introduces no new test population.
