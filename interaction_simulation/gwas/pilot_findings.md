# Phase A technical pilot

## Execution
All ten planned pilot cohorts completed: repetitions 0-4 at sample
sizes 500 and 2000. Each scan contained 5,000 additive results.
Result checks found no missing regression statistics or fit errors.

The first 500-individual scan retains its original separate provenance.
The other nine runs have runner completion manifests.

## Observations
At the scan-wide threshold p < 0.00001:
- The 500-individual scans detected 0-1 causal variants per scan.
- The 2,000-individual scans detected 3-4 causal variants per scan.
- No null variants crossed the threshold in these ten scans.

Nominal null hits ranged from 232 to 268 per scan.
The expected count at p < 0.05 is 4996 * 0.05 = 249.8.

These descriptive results are consistent with improved detection at
larger sample size. Five repetitions per sample size are insufficient
for precise power estimates. Zero observed scan-wide null hits does
not imply a zero false-positive probability.

## Decision
Proceed with the predefined settings and seeds.
Include these pilot repetitions once in the final 100 per sample size.
Use n2000_rep000 for the planned Manhattan-QQ teaching figure.

## Evidence
- evidence/pilot/scan_summary.tsv
- evidence/pilot/causal_results.tsv
- evidence/pilot/*_completion.json
- evidence/n500_rep000/
- evidence/n2000_rep000/
