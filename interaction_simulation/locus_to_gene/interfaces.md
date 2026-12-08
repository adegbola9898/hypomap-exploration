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
