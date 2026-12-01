# Simulated GWAS: sample size and association signals

## Question
How does sample size affect detection of genetic associations when
the underlying allele frequencies and genetic effects are unchanged?

## Relationship to the wider project
This exercise connects PLINK data handling and QC to the planned
genotype-by-neuter-status interaction simulation.

This first stage has no neuter-status variable or interaction.
The original interaction scenarios remain unchanged.

## Dataset
- 5,000 independent, biallelic autosomal variants.
- Synthetic coordinates distributed across canine chromosomes 1-38.
- Unrelated synthetic individuals.
- Complete diploid genotypes coded as copies of allele A.
- No deliberate QC defects, population structure or relatedness.
- These variants do not represent actual canine loci.

Use a fixed variant specification across cohorts and repetitions.
Four variants have nonzero effects:

| Variant | A allele frequency | Effect per A allele |
| --- | ---: | ---: |
| causal001 | 0.10 | 0.20 |
| causal002 | 0.10 | 0.35 |
| causal003 | 0.30 | 0.20 |
| causal004 | 0.30 | 0.35 |

The other 4,996 variants have zero effects.
Draw their allele-frequency parameters once from Uniform(0.05, 0.50)
and preserve the resulting variant specification.

## Phenotype
Generate each genotype from Binomial(2, its allele-frequency parameter).

Y = sum of the four causal genotype dosages times their effects
    + independent Normal(0, 1) residual noise.

The intercept is zero.
Residual standard deviation is 1; total phenotype variance is not
constrained to 1. Do not standardise Y separately within cohorts.

## Sample-size comparison
- Smaller cohort: 500 individuals.
- Larger cohort: 2,000 individuals.
- Technical pilot: 5 repetitions per sample size.
- Main analysis: 100 repetitions per sample size.

Generate independent cohorts, not nested subsamples.
Use distinct reproducible random streams for the variant specification
and each cohort repetition. Record the master seed and stream scheme
before generation.

## Association analysis
Use PLINK 2 additive linear regression of Y on each variant separately.
No covariates are needed for this deliberately unstructured simulation.

Match effect alleles before comparing estimates with the known effects.
Check selected PLINK estimates against Python regression results.

## Interpretation thresholds
- Nominal association: p < 0.05.
- Scan-wide association: p < 0.05 / 5000 = 0.00001.

The scan-wide threshold is Bonferroni correction for this teaching
panel. It is not a proposed threshold for a real canine GWAS.

## Outputs
- Fixed variant specification and simulation settings.
- One inspected pilot scan with allele-aligned regression checks.
- Detection rates for each causal variant at each sample size.
- False-positive summaries for the null variants.
- Monte Carlo uncertainty for repeated-simulation summaries.
- A teaching Manhattan/QQ figure and a power comparison figure.
- A short interpretation connecting sample size to GWAS signal strength.

Use the first repetition for illustrative scan plots.
Do not search for a more dramatic example.

## Boundaries
No imputation, LD simulation, fine-mapping, gene prioritisation,
breed structure or real canine data in this stage.
Do not reuse the deliberately modified QC dataset.

A synthetic association does not establish anything about a real gene.
Different significance levels do not themselves demonstrate
different genetic effects.

## Status
Scientific design documented; interfaces and implementation pending.

## Variant-table interface

Function: build_variant_table(rng)
Module: interaction_simulation/gwas/variants.py

Input:
A numpy.random.Generator supplied by the caller.

Output:
A pandas DataFrame containing 5,000 rows, ordered by chromosome
and then base-pair position, with these columns:
- variant_id
- chromosome
- position
- counted_allele
- other_allele
- allele_frequency
- beta
- is_causal

Layout:
- Chromosomes 1-22 contain 132 variants each.
- Chromosomes 23-38 contain 131 variants each.
- Within each chromosome, positions are 1000, 2000, 3000, etc.
- counted_allele is A and other_allele is G throughout.
- All variant identifiers and chromosome/position pairs are unique.

Causal variants:
- causal001: chromosome 1, position 66000, frequency 0.10, beta 0.20.
- causal002: chromosome 2, position 66000, frequency 0.10, beta 0.35.
- causal003: chromosome 3, position 66000, frequency 0.30, beta 0.20.
- causal004: chromosome 4, position 66000, frequency 0.30, beta 0.35.

These four entries occupy existing layout positions; they are not
additional rows.

Null variants:
- Name null0001 through null4996 in genomic row order, skipping
  the four causal positions.
- Draw 4,996 frequency parameters from Uniform(0.05, 0.50),
  assigning them in that same order.
- beta is 0 and is_causal is False.

For causal variants, is_causal is True.
Chromosome and position columns have integer dtypes.
Allele-frequency parameters and beta have floating-point dtypes.
is_causal has a Boolean dtype.

The function does not generate individual genotypes, write files,
run PLINK or modify an existing table.

## Random-stream scheme

Master seed: 20261202.
This is a fixed reproducibility identifier, not a generation timestamp.

Construct streams using:
numpy.random.SeedSequence(master_seed, spawn_key=key)
and pass the resulting SeedSequence to numpy.random.default_rng.

Keys:
- Variant specification: (0,)
- Cohort: (1, sample_size, repetition_index)

Sample size is 500 or 2000.
Repetition indices run from 0 through 99.
The pilot uses indices 0 through 4.

The main analysis includes the pilot repetitions once; pilot runs
are not extra independent repetitions.
If implementation changes invalidate pilot outputs, regenerate them
using the same keys and record the corrected code version.

Construct each stream directly from its key so that execution order
does not change results. Do not reuse a cohort RNG across repetitions.

Generate and save the variant table once, then reuse it for all cohorts.
Record the NumPy version alongside the seed and stream scheme.
