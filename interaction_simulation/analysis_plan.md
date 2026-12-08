# Interaction simulation analysis plan

## Shared settings
- Genotype distribution: Binomial(2, 0.30).
- Intercept: 0.
- Group main effect: 0.30.
- Residual distribution: Normal(mean=0, standard deviation=1).
- Master random seed: 20261121.
- Repetitions: 1,000 per scenario.
- Technical pilot: 20 repetitions per scenario.
- Significance rule: two-sided p < 0.05.
- Confidence intervals: 95%.

These are illustrative settings, not estimates from canine research.
The significance threshold is for a single-variant demonstration,
not a genome-wide discovery analysis.

## Scenarios

| Scenario | Intact n | Neutered n | Intact genetic effect | Neutered genetic effect | Interaction |
|---|---:|---:|---:|---:|---:|
| A: Same effect, unequal samples | 200 | 2000 | 0.15 | 0.15 | 0 |
| B: Different effects, larger samples | 2000 | 2000 | 0.15 | 0.35 | 0.20 |
| C: Different effects, smaller samples | 200 | 200 | 0.15 | 0.35 | 0.20 |

## Models
Fit ordinary least squares:
1. Y ~ G within intact individuals.
2. Y ~ G within neutered individuals.
3. Y ~ G + N + G:N in the combined dataset.

Retain effect estimates, standard errors, confidence intervals
and p-values. Record group sizes and observed allele frequencies.

Check that the combined interaction estimate equals the difference
between the two group-specific slope estimates within numerical tolerance.

## Repeated-simulation summaries
For each scenario, report:
- Association rejection rate in each group.
- Frequency of significance in exactly one group.
- Interaction rejection rate.
- Mean interaction estimate and bias.
- Coverage of the true interaction by its 95% confidence interval.
- Monte Carlo standard errors for rejection proportions.

Interaction rejection measures false-positive rate in A and power
in B and C. Discordant group significance is not an interaction test.

## Figures
1. Effect estimates and confidence intervals from the first repetition
   of each scenario, with known true effects indicated.
2. Frequencies of discordant group significance and significant
   interaction across repeated simulations, with Monte Carlo uncertainty.

Do not search for a more dramatic illustrative repetition.

## Reproducibility
Use distinct reproducible random streams for scenarios and repetitions.
Record settings, seed, software versions, code version and fit failures.
Store per-repetition model summaries rather than all individual-level
synthetic datasets.

## Completion criteria
A tested implementation, checked results table, two figures and
a short interpretation explaining findings and limitations.

## Status
Complete: tested generation and model fitting, accepted technical
pilot, 1,000 verified final repetitions per scenario, uncertainty
summaries, six validated teaching scans and both Phase B figures.
See final_findings.md for interpretation and evidence locations.
The predefined simulation and scan stopping limits have been reached.

## Data-generator interface
simulate_dataset(settings, rng)

Inputs:
- settings: mapping containing n_intact, n_neutered, allele_frequency,
  intercept, beta_g, beta_n, beta_gn and residual_sd.
- rng: an explicitly supplied NumPy random Generator.

Output:
- A pandas DataFrame with columns G, N, Y.
- Exactly n_intact + n_neutered rows.
- Intact rows first (N=0), then neutered rows (N=1).
- Integer genotype dosage G in {0, 1, 2}.
- Floating-point outcome Y in arbitrary units.

Behaviour:
- Generate genotypes with the same allele frequency in both groups.
- Generate independent normally distributed residuals.
- Apply the documented data-generating equation.
- Do not mutate settings, write files or fit models.
- The supplied random generator advances as draws are consumed.

Validation:
- Group sizes must be positive integers, excluding booleans.
- Allele frequency must be finite and strictly between 0 and 1.
- Model coefficients must be finite.
- Residual standard deviation must be finite and nonnegative.
- Zero residual standard deviation is permitted for deterministic tests.

## Model-fitting interface
fit_models(table)

Input:
- A DataFrame containing numeric columns G, N and Y.
- G contains genotype dosages in {0, 1, 2}.
- N contains group labels in {0, 1}, with both groups present.
- Y contains finite continuous outcomes.
- Each group must have at least three observations and variation in G.
- Missing or invalid values are rejected, not silently dropped.

Models:
- Intact: Y ~ 1 + G.
- Neutered: Y ~ 1 + G.
- Combined: Y ~ 1 + G + N + G:N.

Inference:
- Ordinary least squares with conventional, nonrobust standard errors.
- Two-sided t-tests and 95% t-based confidence intervals.
- Separate models estimate residual variance within each group.
- The combined model estimates a common residual variance.
- Full-rank designs and positive residual degrees of freedom are required.

Output:
A DataFrame with three rows, ordered:
- intact: genotype coefficient from the intact-only model.
- neutered: genotype coefficient from the neutered-only model.
- interaction: G:N coefficient from the combined model.

Columns:
- effect
- estimate
- standard_error
- ci_lower
- ci_upper
- p_value
- n
- allele_frequency

For group rows, n and allele_frequency describe that group.
For the interaction row, n is the total sample size and
allele_frequency is missing because the contrast has no single
group-specific allele frequency.

The function does not mutate its input, write files or classify
results as significant. Nonfinite inference outputs raise an error.

## Phase B execution contract

Use the existing simulate_dataset and fit_models functions.
Master seed: 20261121.

Scenario identifiers:
- A: 0
- B: 1
- C: 2

Construct each RNG directly using:
numpy.random.default_rng(
    numpy.random.SeedSequence(
        20261121, spawn_key=(stage, scenario_id, repetition)
    )
)

Stages:
- Technical pilot: stage 0, repetitions 0-19 per scenario.
- Final analysis: stage 1, repetitions 0-999 per scenario.

Pilot repetitions are separate from the final analysis.
Execution order must not change a repetition's data.
Never replace a failed repetition with a different seed.

Use the scenario settings already specified in this document.
For each repetition, retain the three model rows plus:
- stage
- scenario
- repetition
- true_effect

True effects by output row (intact, neutered, interaction):
- A: 0.15, 0.15, 0.00
- B: 0.15, 0.35, 0.20
- C: 0.15, 0.35, 0.20

Check interaction estimate equals neutered minus intact slope:
relative tolerance 1e-8; absolute tolerance 1e-10.

A successful pilot contains 60 repetitions and 180 model rows.
A successful final analysis contains 3,000 repetitions and 9,000
model rows, with no duplicate or missing scenario/repetition/effect keys.

Record settings, stream scheme, software versions, Git commit,
working-tree status and result checksum.
Record any failure with its stage, scenario and repetition.
Do not silently omit failures or mark an incomplete batch complete.
Refuse to overwrite an existing batch output directory.

Pilot acceptance:
- All planned fits complete with finite inference outputs.
- Sample counts and effect labels match the contract.
- All slope-difference checks pass.
- Results are reproducible for a selected fixed stream.

Pilot acceptance does not depend on achieving particular p-values,
rejection rates or effect estimates.

Use final-stage repetition 0 for each scenario's illustrative results.
Do not select examples based on significance.

The repeated analysis fits one designated variant in Python.
It does not run thousands of full GWAS scans.
Any separate group-GWAS teaching panels must preserve the designated
variant and phenotype from the predefined illustrative repetition.

## Stopping rules and scope guardrails

Phase A is complete. Reopen it only for a concrete defect or an
explicitly agreed scope change.

For Phase B:
- Run exactly 20 pilot repetitions per scenario using pilot streams.
- Accept the pilot on computational correctness, not significance,
  effect direction or proximity to expected rejection rates.
- After pilot acceptance, run exactly 1,000 final repetitions per scenario.
- Do not add repetitions to obtain more favourable findings.
- Investigate failures; never silently exclude or replace them.
- If a defect requires regeneration, retain the original settings and
  stream keys and document the correction.
- Reuse tested generation, fitting and summary functions.
- Additional implementation must serve a stated analysis requirement
  or resolve a demonstrated defect.

Close Phase B when all planned runs are accounted for, summaries
include Monte Carlo uncertainty, the predefined illustrative results
and two Phase B figures are complete, and interpretation and
reproduction instructions are saved.

The milestone must end with passing tests, committed results and
a clean working tree. Completion does not depend on detecting an
interaction or obtaining a particular rejection rate.

LD simulation, real canine data, fine-mapping and causal-gene
identification require a separate scope decision.

## Group-GWAS teaching figure

Purpose:
Show group-specific association scans beside the corresponding
genetic-effect estimates and formal interaction interval.

Use final-stage repetition 0 for each scenario A, B and C.
Reconstruct these datasets using the committed stream scheme.
Verify their fitted results against the saved final model records.

Preserve the original G, N and Y exactly.
Add 4,999 independent null variants; they do not contribute to Y.
The resulting panel contains 5,000 variants, including the target.

Teaching-panel master seed: 20261121.
Separate streams:
- Null allele-frequency specification: (2, 0).
- Null genotypes for scenario_id: (2, 1, scenario_id).

Draw the 4,999 null frequency parameters once from Uniform(0.05, 0.50).
Reuse that specification across scenarios.
Generate null dosages independently from Binomial(2, p).
Keep these streams separate from phenotype generation.

Use the existing 5,000-position synthetic chromosome layout.
Place target001 at chromosome 1, position 66000.
Assign null0001 through null4999 to remaining positions in genomic order.
All dosages count A; the other allele is G.
These coordinates do not identify actual canine loci.

Split each reconstructed cohort by N.
Run one PLINK 2 additive linear scan per group:
three scenarios times two groups, six scans in total.
Use the existing PED/MAP exporter and verified PLINK commands.

Validate result identities, coordinates, observation counts,
tested alleles and finite regression statistics.
Compare target001 with the corresponding saved Python group fit:
A-aligned estimate, standard error and two-sided p-value.
Use relative tolerance 1e-4 and absolute tolerance 1e-8 for PLINK
text precision. Keep the combined Python interaction inference.

Show the scan-wide reference p = 0.05 / 5000 on Manhattan panels.
Keep this distinct from the predefined single-target interaction
analysis threshold p < 0.05.

Preserve settings, stream keys, commands, versions, checksums,
scan results and target regression comparisons.
Individual-level files remain under tmp/.

Stop after the six predefined scans pass validation and the figure
is readable. Do not select another repetition or change effects
based on the appearance of the scans.
