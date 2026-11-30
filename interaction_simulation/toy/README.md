# Hand-built PLINK teaching dataset

## Purpose
Understand genotype representation, binary conversion, missingness
and phenotype matching before running association analyses.

All five individuals, three variants, coordinates and phenotype
values are synthetic. No biological conclusions are intended.

## Inputs
- toy.map: chromosome, variant ID, genetic distance and position.
- toy.ped: six sample metadata fields followed by allele pairs.
- pheno.txt: quantitative phenotype matched through FID and IID.

The PED phenotype field is -9 (missing).
The genotype pair 0 0 denotes missing genotype data.

## Hand-calculated expectations

| Variant | Allele counts | Observed allele copies | Minor-allele frequency |
|---|---|---:|---:|
| snp1 | A=4, G=6 | 10 | 0.40 |
| snp2 | C=6, T=2 | 8 | 0.25 |
| snp3 | A=3, T=7 | 10 | 0.30 |

One genotype is missing: dog4 at snp2.
Variant missingness: snp2 = 1/5.
Sample missingness: dog4 = 1/3.
Overall genotyping rate: 14/15.

## Completed checks
- PLINK loaded five individuals and three variants.
- Frequencies and missingness matched the hand calculations.
- Binary-to-text export preserved all genotype entries, including
  the missing entry, allowing for allele order within unphased pairs.
- Sample identifiers, metadata and variant order were preserved.
- All five phenotype values loaded as quantitative data.
- Reversing phenotype-file rows preserved every ID-matched assignment.

These were executed integration checks. They have not yet been
packaged as automated pytest tests.

## Reproduction commands
Run from the repository root:

```bash
mkdir -p tmp/plink_toy

plink --file interaction_simulation/toy/toy --dog \
  --make-bed --out tmp/plink_toy/toy

plink --bfile tmp/plink_toy/toy --dog --freq --missing \
  --out tmp/plink_toy/toy_check

plink --bfile tmp/plink_toy/toy --dog --recode \
  --out tmp/plink_toy/toy_roundtrip

plink --bfile tmp/plink_toy/toy --dog \
  --pheno interaction_simulation/toy/pheno.txt \
  --pheno-name obesity_score --make-bed \
  --out tmp/plink_toy/toy_pheno
```

To repeat the phenotype-order check, reverse the data rows of
pheno.txt while retaining its header, load it with the same options
under a different output prefix, and compare the phenotype column
of both FAM files by FID and IID.

## Limitations
- No explicit missingness, MAF or HWE filters were applied.
- No association analysis was performed.
- Five invented individuals are insufficient for biological inference.

## Provenance
- Tool versions and binary checksums: ../plink_installation.json
- Generated files are under the Git-ignored tmp/plink_toy/ directory.
- Selected execution logs and reports are retained in evidence/.
