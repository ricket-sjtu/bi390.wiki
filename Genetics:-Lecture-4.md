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

## Multi-SNPs Approach
- a.k.a multi-locus testing, gene-based analysis, pathway analysis
- IDEA: form multiple SNPs as a SNPs set:
  * within a gene
  * within a pathway
  * within the evolutionarily conserved regions
  * within a moving window
  * any selected SNPs based on some criteria

## Pros of Gene or pathway based approaches
- Reduced multiple testing burdens
  * From millions of SNPs to hundreds of genes, to tens of pathways
- Captured multiple SNPs effects:
  * Aggregate multiple modest effects
  * Elucidate the effect of untyped SNPs
  * Possibly captured complex interactions
- Formed a biologically meaningful unit

## Pathway and Gene Sets Analysis
- Most biological functions are the concerted action of multiple genes, forming signaling pathways or functional modules.
- Relies on our prior knowledge of the genes, belonging to which genes, which pathways, or which functional groups
- Numerous annotation databases
  * KEGG Pathway
  * Gene ontology (GO) Consortium
  * MetaCore
  * Ingenuity
  * etc.

## GO Taxonomy
- 3 principal ontologies
  * Biological processes (BP)
  * Molecular function (MF)
  * Cellular components (CC)
- Directed acyclic graph (DAG)
- Hierarchical structure from broad terms to narrow terms
- Each term is associated with multiple genes.
- Filtering should be done to reduce the junk in the data.

## KEGG Pathway
- A cleaner network of gene pathway than GO.
- Much smaller.
- Metabolic pathway + disease pathway + other traits related pathways


## Question:
- A bunch of SNPs is inside a gene pathway.
- But how do we test whether the pathway is associated with a given disease/trait?


## Statistical approaches for gene/pathway level testing?
- Gene-level testing
  * Minimum p-value testing (__minP__)
  * Combinatorial p-value testing
  * Averaging/Collapsing tests
  * Variance component (VC) tests
- Pathway-level testing
  * Over-representation analysis (ORA)
  * Gene set enrichment analysis (GSEA)
  * minP, collapsing, Combined p-value, VC-tests
  * Graph theory methods

## minP method
- IDEA: Let the smallest individual SNP p-value be the p-value for the entire pathway.
- Multiple testing correction:
  * Bonferroni correction
  * Compute the effective number of tests
  * Permutation-based approach

## Combined p-value approach
- IDEA: Combine the p-values across the SNPs in the gene
- Steps: 
1. Test each individual SNP for association.
2. Combine the p-value for top SNPs, e.g., using Fisher's method
- Challenge: NO LD among the SNPs
  * Permutation-based study
- Variations include taking only top few p-values


## Averaging/Collapsing approach
- IDEA: Can we collapse multiple SNPs into a single value?
- __Weighted average__:
$$
C_i = \sum_{j=1}^p w_j x_{ij}
$$
  * $C_i$ is a __super-SNP__;
  * test for association between $C = \{C_i\}$ and outcome $y$, using linear regression
- Common approaches to get $w_j$:
  * Simple average
  * Inverse of MAF
  * p-values from previous studies
  * PCA (1st or many)
  * Supervised approaches

## Similarity-based method: Global test
- a.k.a variance-component method
- Regression model to predict the phenotype based on SNPs:
$$
g(E(y_i)) = \alpha'Z + \beta_1 x_{i1} + \beta_2 x_{i2} + \ldots + \beta_p x_{ip} 
$$
where
  * $x_{ij}$ is the genotype value for the $j^{\text{th}}$ SNP for the $i^{\text{th}}$ individual
  * $Z_i$ is the covariates
  * $g(\cdot)$ is the link function (e.g., logit)
- Testing for the joint effect of the SNPs is equivalent to testing:
$$
H_0: \beta_1 = \beta_2 = \dots = \beta_{N_s} = 0
$$
- Assuming $\beta_i$'s are iid with mean 0 and variance $\tau^2$, this can turn testing into:
$$
H_0: \tau^2 = 0
$$
- Can use either asymptotic or permutation to obtain the p-values.

## Variance-component method: Kernel regression
- Generalize the variance-component method to nonparametric regression setting:
$$
g(E(y_i)) = \alpha'\mathbf{Z} + h(\mathbf{X}_i) 
$$
where $h(\mathbf{X}_i)$ models nonparametrically the effects of the SNP sets.
- Allows for "complex" effects of the SNPs on outcome:
  * interactions
  * non-linearity
- More often used in __analysis of rare variants__.

## Over-representation Analysis (ORA)
- Start from a list of "significant" SNPs:
  * based on multiple comparsons as mentioned earlier
  * 100 SNPs with smallest p-values
  * Top 5\% SNPs with smallest p-values
  * Many other ways ...
- Look for an over-representation of the SNPs in the pathway among most "significant" SNPs
- Or over-representation of "most significant" SNPs in the pathway
- Testing methods:
  * Fisher's exact test
  * $\chi^2$-test
  * Hypergeometric test
  * Binomial proportions $z$-test
- Choice of test is unimportant in practice

## ORA: Critism
- All of the tests above require __assumption of independence__ among SNPs.
- Bias of gene lengths
- Alternative approach:
  * Conduct a gene-level approach (multiple regression) to get a single p-value for all the SNPs in the gene.
  * Apply ORA on the genes (rather than SNPs) level
- LD and length bias are NOT the biggest issue.

## Gene Set Enrichment Analysis (GSEA)
1. Rank all $N$ SNPs/genes based on their p-values to obtain $L$, the SNPs/genes list
2. Calculate the enrichment score (ES) for the data set:
  * For the $i$-th gene in $L$, $G_i$
$$
X_i = \begin{cases}
\sqrt{N_{S^c}/N_S} & \mbox{if } G_i \in S \\\\
\sqrt{N_{S}/N_{S^c}} & \mbox{if } G_i \not\in S 
\end{cases}
$$
  * The enrichment score for $S$:
$$
ES(S) = \max_{1 \le j \le N} \| \sum_{i=1}^j X_i \|
$$
- Compute the p-value:
  * Randomly permute the class label;
  * Re-rank the SNPs/genes
  * Recompute the $ES(S)$ based on the generated ranked list
  * Repeat the approach $n$ times
  * Calculate the empirical p-value

## Statistical consideration
> $H_0$: Pathway is not associated with the outcome.

### Two different null hypotheses
- Competitive Null Hypothesis:
> The SNPs in $S$ are as often associated with the outcome as the the SNPs not in $S$.
  * Over-representation analysis (ORA)
  * GSEA
- Self-contained Null Hypothesis:
> No SNPs in $S$ are associated with the outcome.
  * Variance-component tests
  * minP
  * Collapsing

## Reference
- Wang, Kai, Mingyao Li, and Maja Bucan. ”Pathway-based
approaches for analysis of genomewide association studies.”
The American Journal of Human Genetics (2007): 1278-1283.
- Yu, Kai, et al. ”Pathway analysis by adaptive combination of
Pvalues.” Genetic epidemiology (2009): 700-709.
- Wu, Michael C., et al. ”Powerful SNP-set analysis for
case-control genome-wide association studies.” The American
Journal of Human Genetics 86.6 (2010): 929-942.
- Wu, Michael C., and Xihong Lin. ”Prior biological
knowledge-based approaches for the analysis of genome-wide
expression profiles using gene sets and pathways.” Statistical
methods in medical research (2009): 577-593.
- Goeman, Jelle J., and Peter Bhlmann. ”Analyzing gene
expression data in terms of gene sets: methodological issues.”
Bioinformatics (2007): 980-987.
  