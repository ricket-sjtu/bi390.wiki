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
y = \beta_0 + \beta \times I(G \eq "aa")
$$
- __Two degrees of freedom model__:
$$
y = \beta_0 + \beta_{Aa} \times I(G \eq "Aa") + \beta_{aa} \times I(G \eq "aa") 
$$