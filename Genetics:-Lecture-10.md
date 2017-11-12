# Lecture 10: Power and Sample Size
___

## Power/Sample size calculation
- Essential for design and analysis of future sequencing studies.
- The input information includes:
  * Region information
    - LD structure and MAF spectrum
    - Region size to test
  * Causal variants information
    - Effect size (continuous traits) or odds ratios (dichotomous traits)
    - The proportion of variants being causal.
    - The proportion of variants of negative effects.
  * Binary traits
    - Case/control ratio
    - Prevalence
 
## Workflow
- Set up analysis plan: Choose the genotyping/sequencing platform
- Variant calling and quality control: Check DNA contamination, global QC and per-variant QC
- Bioinformatic assay and functional annotation of the variants
- Test for rare variants association
- Prioritization of the association signals: Select genes/variants based on both statistical significance and biological relevance
- Replication of the top regions on different samples.

### Genotyping platform
- __High-depth whole-genome sequencing (WGS)__ is the most informative, but cost ...
- The other alternative choices:
  * Low-depth WGS
  * Whole exome sequencing (WES)
  * High-coverage Exome chip
  * GWAS chip followed by imputation

### Extremd phenotype sampling
- Rare variants can be __enriched__ in samples with __extreme phenotypes__
- With fixed budget, sequencing the extreme phenotypes can increase the power:
  * For __continuous traits__: Select individuals with __extreme trait values__ after adjusting for covariates.
  * For __binary traits__: Select individuals based on __known risk factors__ (e.g., T2D with family hx, low BMI, early onset)
- Extreme continuous phenotype (ECP) can be dichotomized, and then apply methods for binary traits.
- Dichotomization can lead to loss of information and result in decreasing power.
- Barnett, et al. (2013), Genet. Epi.
  * Modeling ECP as __truncated normal distribution__.

### Variant filtering
- Filtering based on variant frequencies
  * __Rationale__: most of the non-synonymous/stop-gain/splicing-discrupting variants are rare.
  * Use reference data, e.g., 1kgenomes
  * Remove variants with higher MAFs
- Filtering based on variant functionality
  * Functionality score for individual variant
  * SIFT, polyphen-2, etc.
  * Increase sensitivity, but reduce specificity

### Further prioritization
- __Phenotype spectrum__
- __Gene prioritization__ based on the __prior knowledge__ of genes on the related phenotypes.
- __Publicly available controls__
- Integrated with __other genomic information__
- __Validation__ using the __targeted sequencing__ on new cases and controls.

## Additional concerns
- QC
  * Are the observed variants really variants?
  * Batch effects
- Population stratification (PS)
  * Use same PCs from common variant variants analysis to correct for PS
  * Rare variants analysis require much larger set of PCs
- Accommodating common variants
  * How to deal wtih common variants? Assessing joint effects with common variants? or adjust for effect of common variants?
- Prediction
  * In a new sample, what is the proportion of old/novel variants?
- Prioritization of single variants
  * How to choose individual variants?
  * Feature selection methods may be useful, but no ability to control type I error.
  * Bioinformatics and functional tools may be useful.
- Design choices:
  * Want to enrich for variants (extreme phenotypes)
  * Specialized methods required.
- Dealing with admixed samples.
- Related individuals.
- Complex phenotypes.