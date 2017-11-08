# Lecture 6: GWAS on Samples with Population Structures
___

## Genome-wide association studies
- Large-scale genomic studies with
  * Tens of thousands of individuals
  * Millions of genotyped SNPs
  * Phenotype or trait values, dichotomous or quantitative (continuous)
- The observations in association studies can be confounded by population structures
  * Population structure means the existence of subgroups in the population with ancestral difference.
- Neglecting the population structure can lead to __false positives__ or __spurious association__.
- Serious concern for almost all association studies.

## Genotype and phenotype data
- Let $Y=(y_1, \ldots, y_n)^T \in \mathbb{R}^n$ denotes the phenotypic data.
- For a single SNP $s$, the genotype data is $G_s = (g_1^s, g_2^s, \ldots, g_n^s)$ where $g_i^s \in \{0,1,2\}$ indicates the number of reference alleles for individual $i$ at SNP $s$.


## Correcting for population structure: Genomic control
- Devlin and Roeder (1999)
- Algorithm:
1. For each SNP, compute the Cochrane-Armitage trend test statistic:
$$
A_{r_s} = Nr_{G_s Y}^2
$$
where $r_{G_s Y}$ is the correlation between the genotype at $s$ and the phenotype $Y$.
2. If no population structure is present, $A_{r_s}$ will follow $\chi^2(df=1)$
3. If population structure is present, then the distribution will deviate from $\chi^2(df=1)$ due to an inflated variance.
4. Compute the correction factor for cryptic structure:
$$
\lambda = \frac{\text{median}(A_{r_s})}{.456}
$$
where .456 is the median for a standard $\chi^2$ distribution with one degree of freedom.
5. The uniform inflation factor can now be used to correct for the Cochrane-Armitage trend test statistic:
$$
\tilde{A_{r_s}} = \frac{A_{r_s}}{\lambda}
$$
6. Now $\tilde{A_{r_s}} \sim \chi^2_{df=1}$ can be used to compute the $p$-value.


## Correcting for population structure: PCA
- Price et al. (2016): __EIGENSTRAT__
1. Conduct PCA on the standardized genetic correlation matrix, and compute the top principal components.
2. Use the top PCs as covariates in a multiple linear regression model to correct for population structure:
$$
Y = \beta_0 + \beta_1 X + \beta_2 PC_1 + \beta_3 PC_2 + \ldots + \epsilon
$$
3. $H_0: \beta_1 = 0$ versus $H_a: \beta_1 \neq 0$
- Key points:
  * EIGENSTRAT was developed for unrelated samples with population structure.
  * Method may be invalid for data with related samples.
- Missing or misspecified relatedness can lead to spurious associations in genetic association studies.

## Correcting for population structure and relatedness: Linear mixed models (LMMs)
$$
\mathbf{Y} = \mathbf{W\beta + G_s \gamma + g + \epsilon}
$$
- __Fixed effect__:
  * $\mathbf{W} \in \mathbb{R}^{n \times (w+1)}$ is the matrix of covariates including the intercept term
  * $\mathbf{\beta} \in \mathbb{R}^{(w+1)}$ is the coefficent for covarites, denoting the effect of each covariate.
  * $\gamma$ is the scalar association parameter of interest, measuring the effect of genotype on phenotype.
- __Random effects__:
  * $\mathbf{g} \in \mathbb{R}^n \sim N(\mathbf{0}, \sigma_g^2 \mathbf{\Psi})$ denotes the polygenic effects.
     - $\sigma_g^2$ represents additive genetic variance
     - $\mathbf{\Psi} \in \mathbb{R}^{n \times n}$ is the matrix for pairwise measures of genetic relatedness.
  * $\epsilon \in \mathbb{R}^n \sim N(0, \sigma_e^2 \mathbf{I})$
     - $\sigma_e^2$ represents non-genetic variance due to non-genetic effects
     - i.i.d 
- The problem for cryptic structure:
> The relatedness matrix $\mathbf{\Psi}$ is unknown.
- Then how to do?

## EMMAX: Using empicial genetic relatedness matrix (EGRM)
- Kang et al. (2010), Nat Genet
- $\hat{\mathbf{\Psi}}$ was estimated using SNPs across the whole genome:
$$
\hat{\psi_{ij}} = \frac{1}{S}\sum_{i=1}^S \frac{(G_i^s - 2 \hat{p_s})(G_j^s - 2\hat{p_s})}{2\hat{p_s}(1-\hat{p_s})}
$$
where 
  * $S$: number of SNPs used for inference (larger is better)
  * $G_i^s$: the genetic value for SNP $s$
  * $\hat{p_s}$: expected frequency for SNP $s$
- The EMMAX mixed model first considers the following model without including any of the SNPs as fixed effect:
$$
\mathbf{Y} = \mathbf{W\beta + g + \epsilon}
$$
- The variance components, $\sigma_g^2$ and $\sigma_e^2$, are then estimated using either maximum likelihood or restricted maximum likelihood (REML), with $Cov(\mathbf{Y})$ set to $\sigma_g^2 \mathbf{\hat{\Psi}} + \sigma_e^2 \mathbf{I}$ in the likelihood with fixed $\hat{\mathbf{\Psi}}$. 
- The EMMAX statistic is the score statistic for testing:
  * $H_0: \gamma = 0$
using a generalized regression with $Var(\mathbf{Y}) = \Sigma$ evaluated at $\hat{\Sigma} = \hat{\sigma_g}^2 \mathbf{\hat{\Psi}} + \hat{\sigma_e}^2 \mathbf{I}$
- EMMAX computes $\hat{\sigma_g}^2$ and $\hat{\sigma_e}^2$ only once to reduce computational burden.

## GEMMA: Computationally Efficient approach
- Zhou and Stephens (2012), Nat Genet
- Very similar to EMMAX:
$$
\mathbf{Y} = \mathbf{W\beta + G^s \gamma + g + \epsilon}
$$
- An "exact" method that obtains maximum likelihood estimates of variance components, $\hat{\sigma_g}^2$ and $\hat{\sigma_e}^2$ for each SNP $s$ being tested for association.
 
## Other LMM Approaches for Quantitative Traits
- Zhang at al. (2010), Nat Genet
- Lippert et al. (2011), Nat Methods
- Zhou & Stephens (2012), Nat Genet
- Svishcheva (2012), Nat Genet

## GMMAT: Logistic Mixed Model for Dichotomous Phenotypes
$$
\log\left( \frac{\pi_i}{1-\pi_i}\right) = \mathbf{W \beta + G_s \gamma + g}
$$
- Chen et al. (2016), AJHG
- Logistic regression analysis of a binary trait for GWAS with population structure and relatedness.
- __Random Effects__
  * $\mathbf{g} \in \mathbb{R}^n \sim N(\mathbf{0}, \tau_g \mathbf{\Psi})$ is the polygenic effect.
  * $\tau_g$ is the variance component parameter for polygenic effects.
- GMMAT tests for the association parameter under the null hypothesis:
> $H_0: \gamma = 0$

## ROADTRIPS: Testing for Dichotomous Phenotypes
- Thornton and McPeek (2010), Am. J. Hum. Genet.
- Also incoporates an empirical covariance matrix, $\hat{\mathbf{\Psi}}$
- Developed for valid association testing in case-control samples with partially or completely unknown population and pedigree structure.
- Extended to a number of tests including Pearson's $\chi^2$ tests and Cochrane-Armitage trend test.


## Reference
- Chen H, Wang C, Conomos MP, Stilp AM, Li Z, Sofer T,
Szpiro AA, Chen W, Brehm JM, Celedn JC, Redline S,
- Papanicolaou GJ, Thornton T, Laurie CC, Rice K, Lin X
(2016) Control for Population Structure and Relatedness for
Binary Traits in Genetic Association Studies via Logistic Mixed
Models. American Journal of Human Genetics. 98,653-666.
- Devlin B, Roeder K (1999). Genomic control for association
studies. Biometrics 55, 997-1004.
- Kang, H. M., Sul, J. H., Service, S. K., Zaitlen, N. A., Kong,
S.Y., Freimer, N. B., Sabatti, C. Eskin, E. (2010) Variance
component model to account for sample structure in
genome-wide association studies. Nature Genetics 42,
348-354.
- Price AL, Patterson NJ, Plenge RM, Weinblatt ME, Shadick
NA, Reich D (2006). Principal components analysis corrects
for stratification in genome-wide association studies. Nature
Genet. 38, 904-909.
- Thornton, T., McPeek, M.S. (2010). ROADTRIPS:
Case-Control Association Testing with Partially or Completely
Unknown Population and Pedigree Structure. Am. J. Hum.
Genet. 86, 172-184.
- Zhou, X., Stephens, M. (2012). Genome-wide efficient
mixed-model analysis for association studies. Nature Genetics
44,821-824.