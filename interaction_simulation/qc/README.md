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
Completed: tested genotype generation and PED/MAP export, PLINK reporting, sequential filtering and identifier checks.
The modified dataset went from 200 samples and 100 variants to 199 samples and 97 variants, with the expected removals.
See findings.md and evidence/filter_summary.tsv.

## Generator contract

Function: build_qc_example(rng)
Module: interaction_simulation/qc/generate.py
Input: a numpy.random.Generator; the caller records the seed.

Return a dictionary containing:
- sample_ids: dog001 through dog200, in order.
- variant_ids: snp001 through snp100, in order.
- clean: complete integer genotype array of shape (200, 100).
- modified: separate integer array of the same shape.
- changes: DataFrame with columns sample_id, variant_id,
  original_dosage, modified_dosage, reason.

Rows represent individuals and columns represent variants.
Dosages 0, 1 and 2 count a designated allele, not necessarily the
minor allele. Missing genotypes use -1 internally.

Generate the baseline independently from Binomial(2, 0.30).
Preserve it unchanged and introduce these modifications into a copy:

1. snp001: set exactly 40 randomly selected individuals to missing,
   excluding dog001. Reason: variant_missingness.
2. snp002: set all dosages to zero except dog002, with dosage 1.
   Designated-allele frequency before filtering: 1/400.
   Reason: rare_variant.
3. snp003: randomly assign 100 individuals dosage 0 and the other
   100 dosage 2. Reason: heterozygote_deficit.
4. dog001: set exactly 20 randomly selected variants to missing,
   selecting only from snp004 through snp100.
   Reason: sample_missingness.

Record every changed entry exactly once, excluding assignments that
leave the baseline value unchanged. Order records by source sample
order, then source variant order. Before/after values must match
the matrices. The four modification regions do not overlap.

Recreating the RNG with the same seed reproduces all outputs.
The function advances the supplied RNG normally.
The clean and modified arrays must not share memory.
The function does not write files, run PLINK or filter data.

Tests will check dimensions, identifiers, genotype values,
reproducibility, separate arrays, deliberate modification patterns
and completeness of the change record.

"Clean" means no deliberately introduced problems; it does not
guarantee that every variant passes statistical QC filters.

## PED/MAP export contract

Function:
write_ped_map(genotypes, sample_ids, variant_ids, prefix)

Module:
interaction_simulation/qc/export.py

Inputs:
- A two-dimensional integer genotype array.
- Ordered sample and variant identifiers matching its dimensions.
- An output prefix, normally beneath tmp/plink_qc/.

Allele convention:
- Dosage counts copies of A.
- 0 becomes G G.
- 1 becomes A G.
- 2 becomes A A.
- Missing dosage -1 becomes 0 0.
- PLINK may label alleles differently; interpret results by allele
  identity, not by assuming A1 always represents our designated allele.

PED output:
- One row per sample, preserving input order.
- FID and IID both equal the supplied sample identifier.
- Paternal and maternal identifiers are 0.
- Sex is 0 (unknown); phenotype is -9 (missing).
- Genotype allele pairs follow input variant order.
- No header.

MAP output:
- One row per variant, preserving input order.
- All variants use synthetic chromosome 1.
- Variant identifiers come from the input.
- Genetic distance is 0.
- Base-pair positions are 1000, 2000, 3000, and so on.
- Coordinates are illustrative, not mapped canine loci.
- No header.

Validation before writing:
- Both matrix dimensions are nonzero.
- Identifier counts match the corresponding dimensions.
- Identifiers are unique within each list, nonempty strings,
  and contain no whitespace.
- Genotypes have an integer dtype and values only in {-1, 0, 1, 2}.
- Neither destination file already exists.

Behaviour:
- Create the parent directory if needed.
- Write files named by appending .ped and .map to the prefix.
- Return the two pathlib.Path objects in PED, MAP order.
- Do not mutate the input matrix or identifier lists.
- Do not run PLINK, filter genotypes or generate phenotypes.

Tests:
- Use a small hand-defined matrix containing all four dosage values.
- Check exact allele conversion, metadata, coordinates and ordering.
- Check rejection of invalid inputs before output files are written.
- Check that existing output files are not overwritten.
