# Phase A: sample size and association detection

## Completed analysis
We analysed 100 predefined independent cohorts at each sample size:
500 and 2,000 individuals, with the same 5,000-variant specification.
Pilot repetitions were included exactly once.

All 200 scans passed result-checksum, variant-identity, coordinate,
sample-count and regression-output checks before final aggregation.
Individual-level file checksums were not rechecked during aggregation.

## Main result
At the scan-wide threshold p < 0.00001, estimated detection rates were:

| Variant | A frequency | Effect per A | n=500 | n=2000 |
| --- | ---: | ---: | ---: | ---: |
| causal001 | 0.10 | 0.20 | 1% | 21% |
| causal002 | 0.10 | 0.35 | 15% | 99% |
| causal003 | 0.30 | 0.20 | 5% | 88% |
| causal004 | 0.30 | 0.35 | 66% | 100% |

Larger samples improved detection while the generating genetic effects
remained unchanged. Stronger association evidence therefore need not
indicate a larger underlying effect.

The power figure reports 95% Wilson intervals across repetitions.
Detection in 100 of 100 repetitions does not establish certain detection.

## Effect estimation and null results
Mean effect-estimate bias ranged from approximately -0.0042 to 0.0172.
Ordinary 95% interval coverage ranged from 93% to 98%.
These estimates have Monte Carlo uncertainty.

Mean nominal rejection fractions among null variants were approximately
5% at both sample sizes. At least one scan-wide null rejection occurred
in 4 of 100 smaller cohorts and 2 of 100 larger cohorts.

Zero false positives in the pilot did not imply zero false-positive
probability in the full simulation.

## Limits
These results apply to independent synthetic variants and unrelated
individuals under the specified phenotype model. They do not estimate
power in a real canine cohort or identify real causal genes.

This phase contains no neuter-status variable or interaction test.
Differences in significance do not themselves establish effect differences.

## Evidence
- evidence/final/scan_summary.tsv
- evidence/final/causal_results.tsv
- evidence/final/final_effect_summary.tsv
- evidence/final/final_null_summary.tsv
- evidence/final/run_provenance.json
- figures/phase_a_power.png and .pdf

## Completion boundary
Phase A simulation, validation, summaries and teaching figures are complete.
The next phase addresses genotype-by-group interaction.
