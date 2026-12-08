# Generator interfaces

## Synthetic regional genotypes

Module:
interaction_simulation/locus_to_gene/genotypes.py

Function:
simulate_genotypes(n_samples, rng)

Inputs:
- n_samples: a positive integer, excluding Python and NumPy Booleans.
- rng: a supplied numpy.random.Generator.
- Invalid inputs raise ValueError before consuming random draws.

Fixed design:
- 101 ordered variants, SIM0001 through SIM0101.
- Chromosome 7.
- Position j: 3062016 + (j * 2217185) // 100, for j = 0,...,100.
- Counted allele A; other allele G.
- Generating allele frequency 0.30.
- Haplotype retention probability 0.98.
- Coordinates and allele labels describe synthetic variants, not
  reference-sequence annotations or measured canine LD.

Output:
A dictionary containing:
- variants: DataFrame with columns variant_id, chromosome, position,
  counted_allele, other_allele, allele_frequency, in that order.
- haplotypes: integer array with shape (n_samples, 2, 101).
- genotypes: integer array with shape (n_samples, 101).

Haplotypes contain only 0 and 1.
Genotypes equal haplotypes.sum(axis=1) and contain only 0, 1 and 2.
Integer arrays use NumPy int64.

Random-draw order:
1. Draw the first allele for all individuals and both haplotypes:
   rng.binomial(1, 0.30, size=(n_samples, 2)).
2. For each subsequent variant, in increasing column order:
   a. Draw retention indicators using
      rng.random(size=(n_samples, 2)) < 0.98.
   b. Draw replacement alleles using
      rng.binomial(1, 0.30, size=(n_samples, 2)).
   c. Retain the preceding allele where the indicator is true;
      otherwise use the replacement allele.
3. Replacement draws are consumed for every haplotype, including
   those whose preceding allele is retained.

The supplied RNG advances normally.
Recreating its initial state reproduces all outputs.
No global RNG, file writes, model fitting, phenotype generation,
answer-key annotation, filtering or redraws occur.

Validation:
- Dimensions, schema, identifiers, positions and integer dtypes.
- Allowed allele counts and exact haplotype-to-genotype agreement.
- Reproducibility and supplied-RNG advancement.
- Agreement with a small reference reconstruction of the draw order.
- Invalid inputs rejected without changing the supplied RNG state.

Empirical frequencies and correlations need not equal their generating
parameters exactly. Do not reject or redraw a valid sample because
its realised LD or allele frequencies look unusual.

## Synthetic expression and phenotype

Module:
interaction_simulation/locus_to_gene/phenotypes.py

Function:
simulate_phenotypes(
    genotypes, n_intact, scenario, expression_rng, trait_rng
)

Purpose:
Generate expression and Y from the frozen synthetic mechanism.
Consume the genotype matrix produced by simulate_genotypes;
do not generate or reorder genotypes.

Inputs:
- genotypes: a two-dimensional NumPy integer array with 101 columns.
  Values must be 0, 1 or 2; Boolean arrays are invalid.
  Columns must follow SIM0001 through SIM0101.
- n_intact: integer excluding Booleans, with
  0 < n_intact < number of genotype rows.
- scenario: exactly "A", "B" or "C".
- expression_rng and trait_rng: distinct numpy.random.Generator
  objects. The caller supplies independently seeded streams.
- Small groups are permitted for unit tests. The eventual runner
  enforces the frozen experimental sample sizes.

Validate all inputs before consuming either RNG.
Invalid inputs raise ValueError.
Neither the genotype array nor its ordering is changed.

Sample and gene ordering:
- Sample IDs: sample000001, sample000002, etc.
- The first n_intact rows have N=0; remaining rows have N=1.
- Gene order:
  NR5A2, PTPRC, ATP6V1G3, NEK7, LHX9, DENND1B, CRB1.
- All output tables share this sample order and an index named IID.

Generation:
1. Draw expression errors with expression_rng.normal(
       0.0, 1.0, size=(n_samples, 7)
   ).
   Columns follow the gene order above.
2. Add 0.60 * genotypes[:, 50] to the DENND1B column.
3. Add 0.60 * genotypes[:, 55] to the LHX9 column.
4. Select the synthetic effector and expression coefficient:
   A: DENND1B, coefficient 0.40 for both groups.
   B: DENND1B, coefficient 0.40 + 0.40 * N.
   C: LHX9, coefficient 0.40 + 0.40 * N.
5. Draw trait errors with trait_rng.normal(
       0.0, 1.0, size=n_samples
   ).
6. Calculate:
   Y = 0.30 * N + coefficient * effector_expression + trait_error.

No standardisation, clipping, filtering or redraws.
These are synthetic expression units and a continuous teaching
trait, not measured canine expression or literal BCS values.

Output:
A dictionary with exactly:
- expression: floating-point DataFrame with the seven gene columns.
- phenotypes: DataFrame with columns N and Y; N is integer and
  Y is floating point.

Do not return the effector label, generating coefficients or
residuals in these analysis-facing tables. The runner will record
the answer key separately for evaluation.

Reproducibility:
- Recreating both RNG states reproduces all outputs.
- Both supplied RNGs advance according to the documented draws.
- No global RNG, file writes or model fitting.
- Equal starting expression RNG states and identical genotypes
  produce identical expression across scenarios.
- Changing only the trait RNG cannot change expression.

Tests:
- Schema, sample alignment, group ordering and input preservation.
- Exact reconstruction of expression and Y from fixed RNG states.
- Scenario A/B/C equations, including column 50 versus column 55.
- Reproducibility, stream separation and RNG advancement.
- Invalid inputs rejected without advancing either valid RNG.
