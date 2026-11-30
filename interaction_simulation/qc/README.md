# Synthetic genotype QC exercise

## Question
How do sample and variant quality-control filters change the data
entering an association analysis?

## Scope
A small teaching dataset with 200 synthetic unrelated individuals
and 100 autosomal variants. No association analysis is performed here.

The individuals and coordinates are synthetic. These data do not
represent a dog breed or an empirical canine cohort.

## Design
Generate a reproducible complete genotype matrix first, then create
a separate copy containing deliberately introduced problems:

- One variant with approximately 20% missing genotypes.
- One very rare variant.
- One variant with a strong heterozygote deficit.
- One individual with approximately 20% missing genotypes.

Use distinct variants for the three variant-level modifications.
Introduce the individual's missing calls at otherwise unmodified loci.

Preserve the clean matrix and record the modified sample, variants
and genotype entries in an answer key.

These modifications demonstrate filter behaviour. They do not
establish that a particular anomaly causes false association.

## Planned filter order
1. Sample missingness: remove individuals with missingness > 0.05.
2. Variant missingness: remove variants with missingness > 0.05.
3. Minor allele frequency: remove variants with MAF < 0.01.
4. Hardy-Weinberg equilibrium: remove variants with p < 1e-6.

These thresholds are illustrative, not recommendations for real
canine GWAS. Real thresholds require study-specific justification.

## Interpretation
Filtering changes the data on which subsequent statistics are
calculated. Record sample and variant identifiers after each stage.

Do not assume that only deliberately modified entries will fail.
Compare observed removals with the answer key and explain differences.

A Hardy-Weinberg departure is a diagnostic flag, not proof of a
genotyping error. Population structure and other biological processes
can also produce departures in real datasets.

## Deliverables
- A small, tested synthetic-data generator.
- A recorded seed and modification answer key.
- Reproducible PLINK commands and retained logs.
- One table of sample and variant counts at each filter stage.
- A short interpretation comparing expected and observed removals.

## Boundaries
No new dependencies, imputation, association testing, population
structure modelling or general-purpose QC framework.

Generated genotype files belong under tmp/.
Keep small documentation, answer keys and summary evidence in Git.

## Status
Design documented; generator interface and tests come next.
