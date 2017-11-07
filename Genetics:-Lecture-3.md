# Lecture 3: Introduction to PLink
___

## Overview
- Free, open-source GWAS analysis toolset
- https://www.cog-genomics.org/plink2
- __Data management__ tasks
  * __Import__ data in a variety of formats
  * __Recode__ and __reorder__ files
  * __Merge__ two or more files
  * __Subset__ SNPs or individuals
  * __Flip__ strand of SNPs
  * __Compress__ data in binary format
- Summary statistics
  * alle/genotype frequencies
  * HWE test
  * missing genotype rates
  * inbreeding, IBS/IBD statistics for individuals and pairs of individuals
  * non-Mendelian transmission in family data
  * sex checks
  * tests for non-random genotyping failure
- Basic association testing: Case-Control
  * standard allelic tests
  * Fisher's exact test
  * Cochrane-Armitage trend test
  * Mantel-Haenszel and Breslow-Day tests for stratified samples
  * Dominant/recessive and general models
  * Model comparison tests (e.g. general versus multiplicative)
- Family-based association (TDT, sibship tests)
- Quantitative traits, association and interaction
- Association conditional on one or more SNPs
- Asymptotic and empirical p-values
- Flexible clustered permutation scheme
- Post-imputation analysis: importing probability of the alleles
- Multi-marker predictors, haplotypic tests
- Copy number variants (CNVs) analysis
- Gene-based tests
- Epistasis
- Gene-environment interaction with continuous/dichotomous environmental factors
- Meta-analysis


## Input Files
- Genotype data is text file:
  * Pedigree file (*.ped)
  * Map file (*.map)
- Genotype data is binary file:
  * Fam file (*.fam)
  * Bim file (*.bim)
  * Bed file (*.bed)

## Pedigree File (*.ped)
- The first 6 columns are mandatory:
  * Family ID
  * Individual ID
  * Paternal ID
  * Maternal ID
  * Sex: 1-Male; 2-Female; Other-Unknown
  * Phenotype

## Map File (*.map)
- Four columns:
  * Chromosome (1-22, X or 0 if unplaced)
  * SNP identifier (rs number)
  * Genetic distance (in Morgan)
  * Base-pair position (in bp)

### Task 1: Creating binary file
```
## input: myfile.ped, myfile.map
plink --file myfile --make-bed --out myfile
```
generates
- `myfile.fam`
- `myfile.bed`
- `myfile.bim`

## Data management tasks:
- Inclusion/Exclustion criteria options:
  * `--keep mylist.txt`; `--remove mylist.txt`
  * `--extract mysnps.txt`; `--exclude mysnps.txt`
  * `--chr 6`; `--from rs273744 --to rs89883`
- Other:
  * `--make-bed`; `--recode`; `--bmerge`
- Using files with genotypes:
  * `--pheno`; `--all-pheno`; `--mpheno`

## Quality Control
- Summary statistics options:
  * Minor allele frequencies: `--freq`
  * SNP missing rate: `--missing`
  * Individual missing rate: `--missing`
  * Hardy-Weinberg Equilibrium: `--hardy`
- Inclusion/Exclusion Criteria
  * MAF: `--maf`
  * SNP missing rate: `--geno`
  * Individual missing rate: `--mind`
  * HWE: `--hwe`


## Association Analysis
- Basic association testing: `--assoc`; `--qassoc`
- Stratified analysis: `--within myclusterfile.dat`
- Covariates: `--covar -- mycovfile.dat`
- GxE interaction: `--gxe mycovfile.dat`

## Example: GWAS of Transferrin
- Input files:
  * `Transferrin.fam`
  * `Transferrin.bed`
  * `Transferrin.bim`
  * `SNP_List.txt` contains a list of SNPs of interest
  *   
- Use the R script to inspect the files:
  * Sample size: number of individuals
  * Number of SNPs
  * Is the phenotype distributed approximately normal?
- Quality check
  * Allele frequencies: `plink --bfile Transferrin --freq --out Trans_freq`
  * Calculate missing rates: `plink --bfile Transferrin --missing --out Trans_missing`
  * HWE: `plink --bfile Transferrin --hardy --out Trans_hardy`
- Run a GWAS:
```
plink --bfile Transferrin --pheno Tr.pheno --maf .05 --geno .01 --hwe .001 --assoc --out Trans_GWAS_add
```
- GWAS on a subset of SNPs:
```
plink --bfile Transferrin --pheno Tr.pheno --extract SNP_List.txt --assoc --out Trans_GWAS_add_subset
```
- LD of the subset of SNPs
```
plink --bfile Transferrin --extract SNP_List.txt --r2 --out Trans_LD_subset
```