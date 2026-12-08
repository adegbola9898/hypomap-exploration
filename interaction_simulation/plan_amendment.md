# Master-plan amendment

Date: 2026-12-02
Baseline: Master project plan, Revision 2, 23 November 2026.

## Purpose
Record subsequent design decisions while preserving the original
plan, completed work and central scientific question.

## Phase A random streams
Use the settings committed before Phase A generation:
- Master seed: 20261202.
- Variant-table key: (0,).
- Cohort key: (1, sample_size, repetition_index).

This replaces the master plan's shared-seed proposal for Phase A.
The original Phase B interaction seed remains 20261121.

## Phase A pilot
Repetitions 0-4 at each sample size serve as the technical pilot
and are included once in the final 100 repetitions per sample size.
This replaces the proposed separate Phase A pilot streams.

The pilot checks execution and correctness. Do not select seeds
or change scientific settings to obtain more favourable results.
If a software defect invalidates a run, regenerate it with the
original settings and key after correction, recording the change.

Phase B retains separate pilot and final streams, whose detailed
mapping must be documented before those experiments.

## Figures
Add a Manhattan preview from the first 500-individual cohort,
repetition 0. It has been generated and visually reviewed.

This does not replace final Figure 1: Manhattan and null-variant
QQ plots from the 2,000-individual cohort, repetition 0.

The power figure, group-specific GWAS/effect figure and repeated
interaction figure remain planned.

## Unchanged scope
Phase A retains 5,000 independent variants, four causal variants,
sample sizes 500 and 2000, and 100 repetitions per sample size.
Report power, bias, interval coverage, null rejection summaries
and Monte Carlo uncertainty.

Phase B retains the original A/B/C scenarios and 1,000 final
repetitions per scenario.

No LD, breed structure, imputation or fine-mapping is added.
Synthetic coordinates must not be annotated as actual canine loci.

## Evidence
- c704011: Phase A design and random-stream scheme.
- 3263132: first scan and selected regression verification.
- gwas/README.md
- gwas/evidence/n500_rep000_generation.json

## Historical checkpoint (2026-12-02)
The first 500-individual scan, selected Python regression comparisons
and Manhattan preview are complete.
The single-cohort runner contract is documented; implementation
and the remaining pilot runs are pending.
