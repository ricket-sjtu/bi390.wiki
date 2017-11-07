# Lecture 4: Gene/Pathway-level Association Study
___

## Standard Strategy for Single Variant Analysis
1. For each SNP, compute a statistic to measure the association
2. Compute a p-value for statistical significance
3. Adjust for multiple comparisons
  * Family-wise error rate (FWER)
  * False discovery rate (FDR)
4. Follow-up study
  * Direct report of the result
  * Meta-analysis
5. Auxillary analysis

## Standard approach: Limitations
1. Under strict genome-wide significance level (say, 5e-8), we may find nothing significant.
2. An untyped causal SNP is in LD with multiple typed SNPs, but the typed SNPs may only show moderate effects.
3. A common disease is usually complex (multigenic effect)
  * Most individual SNPs have only moderate effects.
  * It is essential to analyze the joint effect of multiple SNPs with moderate effects.
4. Reproducibility issue: Non-strict thresholds may result in many false positives.
5. The underlying biological mechanism is our interest, but, how to go from SNPs to functions?

## 