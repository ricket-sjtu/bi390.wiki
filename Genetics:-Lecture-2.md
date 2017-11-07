# Lecture 2: Genetic Testing of QTL
___


## Quantitative Genetics
- When the phenotype of interest is quantitative ...
- __Quantitative trait loci (QTL)__ mapping
- conducted on __GWAS__ with common variants
- No simple Mendelian basis
- Genetic factors + environmental factors
- Examples: Blood pressure, cholesterol levels, IQ, height, weight, etc.

## Quantitative Genetic Models
- $Y = G + E$ (Ronald Fisher) where 
  * $Y$: Phenotype value
  * $G$: Genetic value
  * $E$: Environmental deviation
- Since we often set $E(E) = 0$, so $E(Y) = E(G)$


## Single-locus genetic model
- $G = A + D$, where
  * $G$: Genetic value
  * $A$: Additive component
  * $D$: Deviations of additivity as a resul of dominance
- Since $Cov(A, D) = 0$, thus $Var(G) = Var(A) + Var(D)$:
  * $\sigma_G^2 = \sigma_A^2 + \sigma_D^2$
  * $\sigma_A^2$: additive genetic variance
  * $\sigma_D^2$: dominance genetic variance

## Heritability
- $Y = G + E = A + D + E$
- __Narrow-sense heritability__:
$$
h^2 = \frac{\sigma_A^2}{\sigma_Y^2}
$$
- The proportion of the total phenotypic variation due to additive effects.
- __Broad-sense heritability__:
$$
H^2 = \frac{\sigma_G^2}{\sigma_Y^2}
$$


## QTL mapping
- Linear regression with genetic markers as the predictors and including other covariates
- __Additive model__:
$$
y = \beta_0 + \beta \times \\#\textrm{minor_alleles}
$$
- __Dominant model__:
$$
y = \beta_0 + \beta \times I(G \neq "AA")
$$
- __Recessive model__:
$$
y = \beta_0 + \beta \times I(G == "aa")
$$
- __Two degrees of freedom model__:
$$
y = \beta_0 + \beta_{Aa} \times I(G == "Aa") + \beta_{aa} \times I(G == "aa") 
$$


## Additive genetic model
$$
Y = \beta_0 + \beta_1 X + \epsilon
$$
- $X$: Number of copies of alternative allele $a$
- Nice to interpret
- Coefficient of determination $R^2$ can be interpreted as __SNP heritability__.
- __Statistical testing__:
  * $H_0: \beta_1 = 0$ vs. $H_1: \beta_1 \neq 0$
  * $T = \frac{\hat{\beta_1}}{\sqrt{var(\beta_1)}} \sim t_{N-2} \approx N(0,1)$ for large $N$.
  * $T^2 = \frac{\hat{\beta_1}^2}{var(\beta_1)} \sim F_{1,N-2} \approx \chi^2_1$ for large $N$.
 where
$$
var(\hat{\beta_1}) = \frac{\sigma_{\epsilon}^2}{S_{XX}}
$$ where $S_{XX}$ is the corrected sum square of $X_i$s.

## Calculating Statistical Power
$$
Y = \beta_0 + \beta_1 X + \epsilon
$$
- For simplicity, we pre-standardize $Y$ so that $\sigma_Y^2 = 1$
- Let $p(A) = p$
$$
\sigma_Y^2 = \beta_1^2 \sigma_X^2 + \sigma_{\epsilon}^2 = 2p(1-p)\beta_1^2 + \sigma_{\epsilon}^2
$$
- Let $h_s^2 = 2p(1-p)\beta_1^2$, then
$$
h_s^2 = 1 - \sigma_{\epsilon}^2
$$
- therefore,
$$
Var(\hat{\beta_1}) = \frac{\sigma_{\epsilon}^2}{S_{XX}} \approx \frac{\sigma_{\epsilon}^2}{N(2p(1-p))} = \frac{1-h_s^2}{2Np(1-p)}
$$
- To compute the power, we need to obtain the expected value of the non-centrality parameter $\lambda$ of the chi-squared distribution:
$$
\lambda = E(T)^2 \approx \frac{\beta_1^2}{Var(\hat{\beta_1})} = \frac{N h_s^2}{1 - h_s^2}
$$

## Computing the Requried Samples Size
$$
N = \frac{h_s^2}{1-h_s^2}\left(z_{1-\alpha/2} + z_{1-\beta} \right)^2
$$
where $\alpha$ is the type-I error, while $\beta$ is the type-II error. Thus $1-\beta$ is the power we want to achieve.
- [Genetic power calculator](https://pngu.mgh.harvard.edu/~purcell/gpc)


## LD-mapping of the QTL
- Generally the true QTL is not genotyped in a GWAS study.
- However, we can exploit the linkage disequilibrium around the ancestral mutation.
- Let $r^2$ is the __LD correlation between true QTL and the genotyped SNP__.
- Therefore the proportion of the phenotypic variation explained by the SNP is approximately $r^2 h_s^2$
- Required sample size for detection:
$$
N \approx \frac{r^2 h_s^2}{1-r^2 h_s^2}\left(z_{1-\alpha/2} + z_{1-\beta} \right)^2
$$
- __Power of LD mapping__ depends on:
  * Experimental samples size $N$
  * Linkage disequilibrium correlation between true QTL and the SNP $r^2$
  * Variance explained by the causal variants $h_s^2$
  * Significance level $\alpha$