# Synthetic QC findings

## Observed results
The modified dataset began with 200 samples and 100 variants.
Sequential filtering removed:
- dog001 for sample missingness > 0.05.
- snp001 for variant missingness > 0.05.
- snp002 for minor allele frequency < 0.01.
- snp003 for Hardy-Weinberg exact-test p < 1e-6.

The final dataset contained 199 samples and 97 variants.
No additional samples or variants were removed.

## What this demonstrates
The observed removals matched the deliberate modifications.
Frequency, missingness and genotype proportions describe different
properties: the rare variant passed the HWE check, while the variant
with a heterozygote deficit had an allele frequency near 50%.

Removing dog001 changed the denominator for snp001 missingness from
200 to 199. Sequential filters therefore operate on changing datasets.

## Limits
These are synthetic, unrelated individuals and illustrative thresholds.
An HWE departure in real data does not by itself establish a technical
error. This exercise does not validate thresholds for canine breeds,
measure association bias or perform a GWAS.

## Evidence
- evidence/generation.json: seed, source commit and input checksums.
- evidence/changes.tsv: deliberately changed genotype entries.
- evidence/filter_summary.tsv: observed counts and removals.
- Retained PLINK logs, reports, FAM and BIM files in evidence/.

The Python unit tests cover generation and export. PLINK execution
and stage-by-stage identifier checks were performed separately.
