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

## Cohort-generator interface

Function:
simulate_cohort(variants, n_samples, rng, *, residual_sd=1.0)

Module:
interaction_simulation/gwas/cohort.py

Inputs:
- variants: a DataFrame containing variant_id, counted_allele,
  allele_frequency and beta, in the required genotype-column order.
- n_samples: a positive integer, excluding Boolean values.
- rng: a supplied numpy.random.Generator.
- residual_sd: finite, nonnegative numeric value, excluding Booleans.

Production simulations use residual_sd=1.0.
Zero is permitted for deterministic equation tests.
Small variant tables and sample sizes are permitted for unit tests.

Validation before simulation:
- The variant table is nonempty and contains the required columns.
- Variant IDs are unique, nonempty strings without whitespace.
- counted_allele is A for every variant.
- Allele frequencies and effects are finite numeric values,
  excluding Booleans.
- Every allele-frequency parameter lies strictly between 0 and 1.
- Invalid inputs raise ValueError.

Output:
A dictionary containing:
- sample_ids: strings sample000001 through sampleNNNNNN, in order.
- variant_ids: variant identifiers in input row order.
- genotypes: integer array of shape (n_samples, n_variants).
- phenotypes: DataFrame with columns FID, IID, genetic_value,
  residual and Y, in the same sample order.

FID and IID both equal sample_ids.
Genotype column order follows table row order, not its index labels.
Genotypes count copies of allele A and contain only 0, 1 and 2.

Generation:
1. Draw independent Binomial(2, p) genotypes using each variant's
   allele-frequency parameter.
2. Calculate genetic_value as the genotype matrix multiplied by
   the beta vector.
3. Draw independent Normal(0, residual_sd) residuals.
4. Set Y = genetic_value + residual, with no standardisation.

The supplied variant table is not mutated.
The supplied RNG advances normally.
Recreating the RNG with the same seed reproduces all outputs.
Sample identifiers are local to each cohort; cohorts must not be
merged on these identifiers without an additional cohort identifier.

The function does not write files, run association tests or filter
variants. Finite-sample allele frequencies need not equal their
generating parameters. Do not redraw a cohort to obtain nicer results.

Tests:
- Dimensions, identifiers, ordering and permitted genotype values.
- Reproducibility and preservation of the input variant table.
- Y equals genetic_value plus residual.
- With zero residual SD, Y equals the known genetic contribution.
- Invalid inputs are rejected.

## Exporter extension for GWAS coordinates

Extend the existing function in interaction_simulation/qc/export.py:

write_ped_map(
    genotypes, sample_ids, variant_ids, prefix,
    *, chromosomes=None, positions=None
)

Existing behaviour:
- When both optional arguments are omitted, retain chromosome 1
  and positions 1000, 2000, etc.
- Existing QC exports and their tests must remain unchanged.

Explicit coordinates:
- chromosomes and positions must either both be supplied or both
  be omitted.
- Each must be a one-dimensional sequence matching the variant count.
- Chromosomes must be integers from 1 through 38.
- Positions must be positive integers.
- Boolean values are not accepted as integers.
- Chromosome/position pairs must be unique.
- Invalid coordinates raise ValueError before any output is written.

Preserve the supplied variant order; do not sort the genotype matrix
or its associated coordinates.
Do not mutate the supplied coordinate sequences.

All existing identifier, genotype and overwrite checks still apply.
Allele A remains the counted allele.
PED contents and the return value remain unchanged.
Only MAP chromosome and position fields use the optional coordinates.

For the GWAS export, supply chromosome and position columns from
the same ordered variant table used to generate the cohort.
Phenotype-file creation will be handled separately.

## Single-cohort runner

Function:
run_cohort(variant_path, output_dir, *, n_samples, repetition,
           master_seed=20261202, plink="plink", plink2="plink2")

Module:
interaction_simulation/gwas/run.py

Purpose:
Generate, export and scan one cohort using the existing tested
functions and the PLINK commands verified in the first scan.

Inputs:
- Path to the saved variant specification.
- A new output directory for this cohort.
- Sample size: 500 or 2000.
- Repetition index: an integer from 0 through 99.
- Master seed and executable names or paths.
- Boolean values are not accepted as integer settings.

Before execution:
- Validate settings and the saved variant specification.
- Verify its SHA256 against the variant-table checksum recorded in
  evidence/n500_rep000_generation.json.
- Load the verified bytes using pandas read_csv with its default
  float parser. Exact recovery of the saved specification was
  confirmed with the locked pandas 3.1.1 environment.
- Require 5,000 unique variants and the documented four causal variants.
- Check both PLINK executables are available.
- Refuse to overwrite an existing output directory.

Execution:
- Use stream key (1, n_samples, repetition).
- Reuse simulate_cohort and write_ped_map.
- Preserve the saved chromosome, position and allele conventions.
- Write a phenotype file containing only FID, IID and Y.
- Convert PED/MAP with PLINK 1.9.
- Run PLINK 2 with --glm allow-no-covars.
- Use subprocess argument lists and check return codes.
- Run sequentially; do not introduce parallel execution.

Result validation:
- Exactly 5,000 ADD rows with unique variant IDs matching the input.
- OBS_CT equals the requested sample size for every variant.
- ERRCODE is "." for every variant.
- BETA, SE and P are finite; SE is positive and P lies in [0, 1].
- Tested alleles are A or G.
- Result coordinates match the saved variant specification by ID.
- Binary sample identifiers and order match the phenotype file.

Provenance:
- Record settings, stream key, variant-table checksum, code commit
  and working-tree status.
- Record Python package versions and PLINK versions.
- Record executed commands and checksums of input/output files.
- Write a successful completion manifest only after validation passes.
- Return the completed manifest as a dictionary.

Failure handling:
- Raise a clear error on invalid input, failed commands or invalid results.
- Retain available logs and partial files for diagnosis.
- Never label a failed run as complete or silently exclude it.
- Do not retry with another seed.

Storage:
- Individual-level files and full repeated-scan outputs remain under tmp/.
- Preserve small cohort manifests and analysis summaries in the project
  before removing temporary data.
- No automatic cleanup in the first implementation.

Pilot:
- Reuse the verified n500_rep000 result; do not count it twice.
- Run n500 repetitions 1-4 and n2000 repetitions 0-4.
- Inspect the pilot before starting the full repeated analysis.

Runner source-verification detail:
- Find n500_rep000_generation.json beside the supplied variant table.
- Read its sha256 entry named
  interaction_simulation/gwas/evidence/variants.tsv.
- Compare that recorded hash with the supplied file's actual SHA256.
- A mismatch raises ValueError before output-directory creation or
  external command execution.
- A missing reference manifest raises FileNotFoundError.

Completion record:
- Write output_dir/completion.json only after commands and result
  validation succeed.
- Failed execution must not create this completion record.

## Figure 1 specification
Use the preserved n2000_rep000 scan, selected before inspecting results.

- Left panel: Manhattan plot of all 5,000 variants.
- Highlight and label the four known causal variants.
- Show the scan-wide threshold p = 0.00001.
- Right panel: QQ plot using only the 4,996 known null variants.
- Sort null p-values ascending and compare -log10(p) with
  -log10(i / (m + 1)), where i=1,...,m and m=4996.
- The diagonal represents agreement with uniform-reference quantiles.
- No confidence envelope or genomic-inflation estimate is included.
- Reject nonpositive p-values rather than silently clipping them.
- Verify the source scan checksum before plotting.
- Save PNG and PDF versions and the plotted QQ coordinates.
- Interpret this as one predefined teaching run, not a power estimate.

## Repeated-analysis summary contract

Purpose:
Summarise the 100 predefined repetitions at each sample size.
Include pilot repetitions 0-4 once, alongside repetitions 5-99.

### Per-run records
Retain, for each causal variant:
- Sample size and repetition index.
- Variant ID, generating allele frequency and true A-allele effect.
- Tested allele, A-aligned estimate, standard error and p-value.
- Number of observations.
- 95% confidence-interval limits.
- Nominal and scan-wide rejection indicators.
- Whether the interval contains the generating effect.

For each scan, also retain:
- Number of null variants tested.
- Null rejection counts and fractions at both thresholds.
- Whether any null variant passes each threshold.

Use strict p < 0.05 and p < 0.00001 comparisons.

### Effect alignment and confidence intervals
If PLINK tests A, retain BETA.
If it tests G, negate BETA to express the effect per A allele.
Standard errors and two-sided p-values are unchanged.

For these intercept-plus-one-genotype regressions:
- Residual degrees of freedom = OBS_CT - 2.
- 95% interval = A-aligned estimate +/- t(0.975, df) * SE.
- Coverage includes equality at either interval boundary.

These are ordinary per-variant intervals, not simultaneous intervals.
Calculate coverage using all valid repetitions, not only discoveries.
Use the preserved PLINK text precision consistently.

### Causal-variant summaries
Group by sample size and variant ID.
Report:
- Number of repetitions.
- Mean estimated A-allele effect.
- Bias: mean estimate minus generating effect.
- Bias Monte Carlo SE: sample SD of estimates / sqrt(R).
- 95% interval coverage proportion.
- Detection proportion at each significance threshold.

For each detection or coverage proportion q:
- Monte Carlo SE = sqrt(q * (1 - q) / R).
- Also report a 95% Wilson binomial interval, including when q is 0 or 1.

Do not pool the four causal variants into one power estimate:
their allele frequencies and effects differ.

### Null summaries
For each sample size and significance threshold:
- Mean of the per-scan null rejection fractions.
- Monte Carlo SE = sample SD of those fractions / sqrt(R).
- Proportion of scans with at least one null rejection.
- Its binomial Monte Carlo SE and 95% Wilson interval.

Do not treat all null-variant tests across scans as independent
replicates when calculating uncertainty for the mean fraction.

### Completeness and failures
Require exactly repetitions 0-99 at each sample size for final summaries.
Each repetition must have four distinct causal records and one scan record.
Verify common variant identity and generating settings across runs.

Do not silently omit failed runs, duplicate repetitions or missing records.
Investigate failures before producing final estimates.
A pilot-only summary must be labelled as such.

### Interpretation
Power and coverage are simulation estimates with Monte Carlo uncertainty.
The generating effects are joint effects; the fitted regressions are
single-variant models. Independence makes their population marginal
effects equal to the generating effects, while finite samples can differ.

These results describe the stated synthetic design, not power in an
actual canine cohort.

### Effect-summary interface

Function:
summarise_effect(estimates, standard_errors, observation_counts,
                 *, true_effect)

Module: interaction_simulation/gwas/summaries.py

Inputs:
- Equally sized, one-dimensional sequences for one variant at one
  sample size, with at least two repetitions.
- estimates: finite numeric effects already aligned to allele A.
- standard_errors: finite, strictly positive numeric values.
- observation_counts: integers greater than 2, identical across
  repetitions for this fixed-sample-size experiment.
- true_effect: a finite numeric scalar.
- Boolean values are invalid for all numeric inputs.

Calculations:
- Per-repetition 95% t interval with df = observation_count - 2.
- Coverage includes equality at either interval boundary.
- Mean estimate and bias relative to true_effect.
- Bias MCSE: sample standard deviation of estimates / sqrt(R).
- Coverage summary via summarise_proportion.

Return a dictionary containing:
- repetitions
- mean_estimate
- bias
- bias_mcse
- ci_lower: NumPy array of per-repetition lower limits
- ci_upper: NumPy array of per-repetition upper limits
- covered: Boolean NumPy array
- coverage: dictionary returned by summarise_proportion

Reject invalid inputs with ValueError; do not silently drop records.
Do not mutate inputs or write files.
The caller checks variant identity and repetition completeness.
