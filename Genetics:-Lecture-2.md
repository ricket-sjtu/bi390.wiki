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