# Sample size, association signals and genetic-effect differences

## Central question
Does stronger association evidence indicate a larger genetic effect,
or can it arise from differences in statistical power?

These simulations distinguish association within a group from a
formal test of whether genetic effects differ between groups.

## Phase A: unchanged effects, different sample sizes
We analysed 100 independent repetitions at each sample size using
5,000 independent synthetic variants and four nonzero genetic effects.

At the scan-wide threshold p < 0.00001, detection proportions were:

| Variant | A frequency | Effect per A | n=500 | n=2000 |
| --- | ---: | ---: | ---: | ---: |
| causal001 | 0.10 | 0.20 | 1% | 21% |
| causal002 | 0.10 | 0.35 | 15% | 99% |
| causal003 | 0.30 | 0.20 | 5% | 88% |
| causal004 | 0.30 | 0.35 | 66% | 100% |

Increasing sample size improved detection without changing the
generating effects. Stronger association evidence therefore need
not indicate a larger underlying genetic effect.

The power figure includes 95% Wilson intervals across repetitions.
Detection in 100 of 100 repetitions does not establish certainty.

## Phase B: association versus interaction
We analysed 1,000 final repetitions for each predefined scenario.
The separate technical pilot was excluded from these summaries.
All tests used the single-target threshold p < 0.05.

| Scenario | Intact n | Neutered n | True interaction | Intact rejection | Neutered rejection | Exactly one group significant | Interaction rejection |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 200 | 2000 | 0.00 | 27.1% | 99.5% | 72.8% | 4.3% |
| B | 2000 | 2000 | 0.20 | 99.5% | 100.0% | 0.5% | 98.1% |
| C | 200 | 200 | 0.20 | 26.9% | 87.4% | 68.3% | 24.3% |

### Scenario A: equal effects, unequal samples
Both groups had the same generating slope, 0.15. Nevertheless,
exactly one group was significant in 72.8% of repetitions.
The formal interaction rejection rate was 4.3%, with a 95% Wilson
interval of approximately 3.2%-5.7%.

Discordant significance was common without a true effect difference.
It must not be interpreted as an interaction test.

### Scenario B: different effects, larger samples
The generating slopes were 0.15 and 0.35. Both groups usually showed
association, while the interaction test detected their difference
in 98.1% of repetitions (95% Wilson interval: 97.1%-98.8%).

Significance in both groups does not establish equal genetic effects.

### Scenario C: different effects, smaller samples
The generating slopes remained 0.15 and 0.35, but each group contained
only 200 individuals. Interaction detection fell to 24.3%
(95% Wilson interval: 21.7%-27.1%).

A nonsignificant interaction does not establish equal effects.
The interval and the study's ability to detect a difference matter.

## Estimation and uncertainty
Mean interaction estimates were -0.000834, 0.200263 and 0.197486
for A, B and C, respectively.

Bias estimates were small relative to their Monte Carlo standard
errors. Ordinary 95% interaction-interval coverage was 95.7%,
94.9% and 94.5%, respectively.

Proportion summaries include Monte Carlo standard errors and
95% Wilson intervals. Coverage uses the saved combined-model
confidence intervals, whose residual degrees of freedom are n - 4.

## Teaching scans
The group-specific GWAS panels use final repetition 0 from each
scenario, selected before inspecting results. Original target
genotypes and phenotypes were preserved while 4,999 independent
null variants were added.

All six PLINK target regressions agreed with the corresponding
Python estimates, standard errors and p-values after allele alignment.

The Manhattan reference is p = 0.00001 for 5,000 tests.
The formal interaction analysis uses the separately specified
single-target threshold p < 0.05. These thresholds serve different
purposes and are not interchangeable.

## Limits
The individuals, variants and coordinates are synthetic.
There is no LD, breed structure, relatedness, confounding or real
canine genomic annotation. Residuals follow the specified normal,
constant-variance model.

Group labels describe the simulation; these results do not establish
a causal effect of neutering or identify any real causal gene.
An association peak alone does not identify a responsible gene.

## Conclusion
Association strength depends on both effect size and statistical
precision. Compare genetic effects directly using an interaction
estimate and its uncertainty, rather than comparing whether separate
group p-values cross a threshold.

## Evidence and figures
- gwas/evidence/final/: Phase A summaries and provenance.
- evidence/final/: Phase B results, verification and scenario summary.
- evidence/teaching/: six verified teaching scans and comparisons.
- gwas/figures/n2000_rep000_manhattan_qq.pdf
- gwas/figures/phase_a_power.pdf
- figures/phase_b_teaching.pdf
- figures/phase_b_repeated.pdf

## Completion
The planned simulations, validation, summaries and four principal
figures are complete. No additional repetitions or alternative
illustrative examples were selected based on the findings.
