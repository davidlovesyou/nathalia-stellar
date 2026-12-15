# Can population averages identify a tide?

Nathalia Stellar II · S119 · Sections 14–15 · Table 8 · David Cartagena

This retrospective diagnostic reuses the 15 clean simulated populations of the second cohort. It asks whether the measured means constrain three **specified** terms, and why their fitted coefficients still depend on simulator resolution. Table 1 selected those terms with oscillatory tests. This diagnostic holds them fixed, uses first moments and leaves the original selection and forecast results unchanged. Both groups are reused for fitting here. Neither provides new out-of-sample evidence.

## Reproduce the calculation

Download the original ZIP from the [Paper II simulation archive, S117](https://doi.org/10.5281/zenodo.25235675). From this directory, with Python 3.11 or later and NumPy installed, run the following command. The reference run used Python 3.11.13 and NumPy 2.3.0.

```sh
python3 -I -B centroids.py /path/to/Nathalia_Stellar_II_S117_Supplement_David_Cartagena.zip --out new-results
```

The script checks SHA-256 hashes of the complete archive and its `recovery/simulation.py` module, then loads only that module in a temporary directory. It regenerates all populations from seeds. It needs no saved network weights, survey data or connection to a service. Numerical libraries and hardware can change the last digits.

## Inputs and design

Each of the nine training and six selection populations contains 73,728 tracers. For each population we replay the same initial state with kick–drift–kick (KDK) steps of 0.125, 0.0625 and 0.03125 Myr. We sample every 0.5 Myr from 0 to 24 Myr. Each one-Myr window contributes the two scalar relations

```text
change in mean x = a U
change in mean w = b G + c T
```

Here U integrates the mean scaled velocity, G integrates the mean of the known background acceleration evaluated at each height, and T integrates the known modulation times the mean scaled height. The integrals use scaled time, as defined in Paper II. For each group and step, the three coefficients are unique in this least-squares model exactly when the vector U is nonzero and the columns G and T are independent. With zero modulation, T vanishes and c is unconstrained.

* [Window data](centroid_windows.csv) contain 1,080 rows. The columns `split`, `seed_index`, `clock`, `step_Myr` and `window_start_Myr` identify the group, generator index, forcing, resolution and window. The group is part of the seed. The differences `dx` and `dw` refer to the means. The suffix `_s` denotes Simpson quadrature from the three snapshots and `_k` sums the native internal KDK drifts and half-kicks. Adjacent windows share epochs and tracers. Resolutions repeat the same populations.
* [Fits](centroid_fits.json) contain 24 records across two groups, three steps, two subsets and two quadrature rules. The label `choose` means selection. The field `rows` counts windows. The three norms are Euclidean column lengths, `rank` refers to the full block design and `kappa` is the singular-value ratio for the two force columns scaled separately to unit length. In the unforced subset `c` and `kappa` are null.

## Read Table 8

Choose `scope = all` and `rule = Simpson`. The signed error is 10⁶ × (c + 0.18). It decreased as the integration step shrank while each design retained rank three. The unforced subsets had rank two.

| KDK step (Myr) | Training error | Selection error | Training κ | Selection κ |
|---:|---:|---:|---:|---:|
| 0.12500 | 2.280 | 2.455 | 1.654 | 1.042 |
| 0.06250 | 0.581 | 0.620 | 1.654 | 1.042 |
| 0.03125 | 0.156 | 0.161 | 1.654 | 1.042 |

The internal KDK sums use information between observations. By construction they satisfy the discrete update for the injected coefficients β₀ = (1, 1, −0.18). They provide a numerical check only. For the full-rank Simpson fits, `native_residual_max` measures the largest absolute mismatch in that discrete identity. With the Simpson and internal block designs S and K, `predicted_shift_abc` gives the post-fit projection S⁺(K − S)β₀ from equation (13), where S⁺ is the Moore–Penrose inverse. The field `shift_discrepancy_max` compares that projection to the observed coefficient shifts. The maximum discrepancy across the six fits was below 10⁻¹⁴ in the reference run. This agreement concerns the same simulated paths. It cannot establish accuracy relative to continuous orbits, uniqueness across physical models or performance on a survey.
