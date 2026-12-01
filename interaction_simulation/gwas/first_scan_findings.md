# First simulated association scan

## Dataset and execution
The first planned cohort contained 500 individuals and 5,000 variants.
Its repetition index was 0; it was not selected for an interesting result.

PLINK reported 5,000 additive results with no missing regression
statistics or reported fit errors.

## Computational checks
Sample identifiers and order matched between the phenotype file and
the binary genotype sample file.

Python OLS agreed with PLINK for the four causal variants, null0001,
and null0044. The latter tested G in PLINK, so its coefficient was
sign-reversed before comparison with Python's A-counting model.

Estimates, standard errors and p-values agreed within relative
tolerance 1e-4 and absolute tolerance 1e-8.
This checks selected regressions, not every regression in the scan.

## Initial observations
Among the four causal variants:
- causal001 did not pass nominal p < 0.05.
- causal002 and causal003 passed nominal significance but not
  the scan-wide threshold.
- causal004 passed the scan-wide threshold of p < 0.00001.

These statements concern the four causal variants only; they do not
summarise discoveries among the null variants.

A known nonzero effect need not be detected in a particular sample.
One repetition cannot estimate detection power.

## Interpretation limits
The phenotype was generated jointly from four causal variants,
whereas each association regression fitted one variant at a time.
Finite-sample correlations and residual noise can contribute to
differences between estimated and generating effects.

This exercise uses synthetic independent variants and unrelated
individuals. It is not evidence about actual canine loci or neutering.

## Evidence
See evidence/n500_rep000/ for the scan, logs and regression comparison.
See evidence/n500_rep000_generation.json for generation provenance.
