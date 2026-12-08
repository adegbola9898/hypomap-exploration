# One-locus educational design — frozen version 1.0

Date: 8 December 2026
Status: design frozen before implementation and generation
Project: paper-guided synthetic locus-to-gene extension to hypomap-exploration

## 1. Question and completion boundary

How can a regional association signal, a formal genotype-by-neuter test, LD and expression evidence help prioritise a gene, while leaving uncertainty about the causal variant and mechanism?

This is a new educational extension. Completed Phase A and B results remain closed. It is not a reanalysis of the paper's dogs, a replication of its laboratory experiments, or evidence that DENND1B has neuter-dependent effects in real dogs.

The deliverable is one reproducible worked example with three predefined scenarios, a small repeated evaluation, three figures and an interpretation. No additional loci or scenarios are added after observing results.

## 2. Published anchor and evidence firewall

Use the audited CanFam3.1 locus chr7:3,062,016–5,279,201, with published lead rs24430444 at chr7:5,004,016 T>C. The candidate roster is NR5A2, PTPRC, ATP6V1G3, NEK7, LHX9, DENND1B and CRB1.

Source: Wallis et al., Science, DOI https://doi.org/10.1126/science.ads2145. Supporting source audit: DENND1B_source_audit_bundle.zip, prepared 8 December 2026. Dataset reference: https://doi.org/10.5061/dryad.0vt4b8h85.

The published anchor is a reference annotation, not a simulated measurement. Every generated variant gets a SIM-prefixed ID; none gets a real rsID. Gene names are real labels, but all generated expression, regulation, outcomes, interactions and effect sizes are artificial. Numeric choices below are illustrative rather than estimates from the paper.

Exclude S4 candidate coordinates from simulation inputs. C137:C294 remain unresolved in the source; provisional arithmetic reconstructions are not accepted annotations. Real gene boundaries, enhancer intervals and variant consequences will not be invented. The gene panel is a candidate roster, not a physical gene track.

Published human evidence is presented in a separate cited evidence column. It is not pooled with synthetic observations or used to force DENND1B to rank first.

## 3. Fixed synthetic regional specification

- 101 biallelic variants, SIM0001–SIM0101, in ordered artificial positions spanning the audited interval.
- Position j (zero based): 3,062,016 + floor(j * 2,217,185 / 100).
- Counted allele A, other allele G for every synthetic variant; these letters are not claims about the reference sequence at those coordinates.
- Generating frequency 0.30 at each variant.
- Generate two independent haplotypes per unrelated individual. First allele is Bernoulli(0.30). At each subsequent variant, retain the previous allele with probability 0.98; otherwise redraw Bernoulli(0.30). Genotype is the sum of the two haplotypes.
- Adjacent correlation is induced by this artificial copying process. It does not reproduce measured canine LD or a physical recombination map.
- No genotype missingness, breed structure, imputation or relatedness.
- N=0 means intact and N=1 means neutered. Genotype distributions are identical across groups; N is a simulation label, not an observational treatment assignment.

This simple LD construction is chosen to teach why nearby markers can share a signal. It must be described as artificial in each regional plot.

## 4. Synthetic expression and trait mechanism

Each subject has seven continuous expression measurements in arbitrary units. Independent residuals for every gene and the trait are Normal(0,1).

E_DENND1B = 0.60 * G_SIM0051 + expression_error

E_LHX9 = 0.60 * G_SIM0056 + expression_error

The other five candidate genes have expression equal to their independent expression errors. This is a deliberately small synthetic model, not a biological assertion that these genes lack regulatory variation.

Y = 0.30 * N + (theta0 + thetaN * N) * E_effector + trait_error

No phenotype or expression standardisation, clipping or redraws. Y is an obesity-related continuous teaching trait, not a literal 1–9 BCS measurement. Expression residual variation enters Y through the equation, so phenotype variance may differ by group; interaction inference must allow heteroskedasticity.

| Scenario | Intact n | Neutered n | Effector in answer key | theta0 | thetaN | Purpose |
|---|---:|---:|---|---:|---:|---|
| A | 200 | 2000 | DENND1B | 0.40 | 0 | Same mechanism, unequal sample sizes |
| B | 2000 | 2000 | DENND1B | 0.40 | 0.40 | True synthetic effect modification |
| C | 2000 | 2000 | LHX9 | 0.40 | 0.40 | Linked alternative effector challenges a DENND1B prior |

The population direct-variant marginal effects are 0.24/0.24 for A and 0.24/0.48 for B and C at their respective generating variant. Correlated markers may also associate. The answer key is recorded separately and is not passed to ranking or plotting functions until evaluation/overlay.

## 5. Analysis contracts

1. Fit Y ~ 1 + G separately in each group for all 101 variants. Fit Y ~ 1 + G + N + G:N jointly. Use HC3 robust standard errors with explicitly fixed asymptotic normal inference throughout; do not reuse conventional-variance inference from the earlier project without adaptation. Verify combined interaction estimates equal the difference between group slopes.
2. Retain estimates, SE, ordinary 95% intervals, p-values and sample counts. Test two-sided nominal p < 0.05 and regional p < 0.05/101. These are regional thresholds, not genome-wide thresholds. Do not use discordant significance as the interaction test.
3. Calculate observed genotype r-squared and report a descriptive LD set consisting of the lead and variants with r-squared >= 0.8 to it. This is not a credible set, fine-mapping result or causal-variant probability.
4. Fit each gene's expression against each variant, adjusting for N, with the same robust inference. Retain all seven expression-association profiles; label expression evidence synthetic.
5. Compare regional trait and expression profiles and fit Y ~ 1 + N + E_gene + E_gene:N for each candidate. Report this as observational support in the synthetic data, not a validated mediation or causal-gene test. Correlated profiles alone do not establish colocalisation.
6. Use an evidence matrix rather than a fabricated combined score: gene, expression lead, trait/LD overlap, expression–trait association, interaction estimate, and separate published evidence. Report ambiguity. No automated declaration of a 'responsible gene'.
7. Reveal the generating answer key only after evidence tables are produced. Evaluate whether the true effector is supported and whether linked alternatives remain plausible. Scenario C must be reported even if the method favours DENND1B incorrectly.

Formal Bayesian fine-mapping, formal colocalisation and causal mediation are outside version 1. They require a separate methodological amendment, not a name attached to a visual comparison.

## 6. Repetitions and streams

Master seed: 20261208. Use NumPy SeedSequence with spawn_key=(stage_id, scenario_id, repetition, component_id).

- Stage 0: technical pilot, 5 repetitions per scenario.
- Stage 1: final evaluation, 100 repetitions per scenario.
- Scenario IDs: A=0, B=1, C=2.
- Component IDs: genotype=0, expression=1, trait residual=2.
- Within the expression stream, use the candidate order in section 2 consistently.
- Pilot and final streams are disjoint; do not include pilot runs in final estimates.
- Figures use final repetition 0 from each scenario, never a selected dramatic result.

Total authorised experimental batches: 15 pilot runs and 300 final runs. Unit tests use separate test seeds and are not experimental repetitions.

## 7. Outputs, uncertainty and provenance

Retain per-run regional association, interaction, gene-expression association, candidate evidence and answer-key evaluation records. Retain small settings/manifests with source hashes, code commit, working-tree status, package versions, stream keys, commands and output checksums. Individual-level synthetic data remain under tmp/ unless needed for a predefined reconstruction check.

Summarise interaction rejection, interval coverage and discordant group significance at the generating variant; label this answer-key evaluation, not a variant chosen by observed p-value. Also retain regional null rejection counts, recognising LD and using scans as the uncertainty unit. For proportions report Monte Carlo SE and 95% Wilson intervals; report failures explicitly. Do not pool scenarios.

Three figures only:

1. Regional group-association and interaction panels with LD context, all three scenarios.
2. Candidate-gene evidence matrix/profile comparison, with the published versus simulated distinction visible.
3. Repeated-evaluation summary with Monte Carlo uncertainty.

Include a short mechanism schematic within the findings document if useful, explicitly labelled as the simulated equation. No synthetic laboratory assay figure is required.

## 8. Validation gates and stopping rules

Before generation: document interfaces and schemas, add tests, then implement. Tests cover LD generator reproducibility and allele counting; deterministic expression/trait equations; alignment; robust inference against an independent reference; invalid inputs; no overwrite; manifests; scenario completeness; and separation of answer key from evidence generation.

Pilot acceptance is technical: expected dimensions, finite valid inference, sample/variant/gene alignment, correct streams, recorded failures, and independent reconstruction of repetition 0. It is not conditional on obtaining expected significance or recovering a preferred gene.

On failure: retain logs and partial outputs; diagnose the defect; rerun only invalidated work with its original settings and keys after a recorded correction. Never substitute seeds or discard an inconvenient valid run.

After 100 valid final repetitions per scenario: stop generation regardless of estimated power, interval width or gene-ranking ambiguity. Do not increase sample sizes, LD strength, effect sizes or repetitions to improve the story.

Completion requires passing appropriate tests, verified manifests and complete records, the three figures, findings/limitations, reproduction instructions and a committed clean repository checkpoint. Changes after this freeze require a dated amendment explaining the reason and which outputs are invalidated. Unresolved source S4 coordinates do not block this wholly synthetic design because they are excluded.

## 9. Next implementation milestone only

1. Add this design and its source-audit reference to the repository as a documentation commit.
2. Define the variant/haplotype and dataset interfaces, then add their first tests.
3. Review those tests before implementing the generator.

Do not begin the pilot, add a new genomic locus, analyse the real Dryad dogs or reopen the completed Phase A/B analyses at this milestone.
