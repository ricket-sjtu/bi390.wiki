# Lecture 7: Interaction Analysis
___

## Outline
- Introduction to the concept of statistical interaction
- Standard testing of gene-environment interaction
- More sophisticated GxE tests
- Even Francier Methods - Higher-order interactions

## What is statistical interaction?
- a.k.a __multiplicative interaction__, __Effect modification__
> One variable changes the effect of the other on outcome, resulting in deviation from additivity.

## GxE interactions
- Complex diseases are caused by interplay of gene and environment.
- Identification of GxE can aid disease prevention.
- What is "environment"?
  * Non-genetic
  * Exposures, objective measures
  * Treatment
  * Other SNPs

## Marginal analysis of GxE interactions
- IDEA: Assess statistical interaction between a single exposure of interest and each SNP
- Testing approaches:
  * Two-way interaction in regression model (standard)
  * Alternative designs
  * Testing joint G and GxE effects
  * Others
- Multiple comparison corrections: Bonferroni, FDR

## Stanard two-way interaction analysis for quantitative trait
$$
y_i = \beta_0 + \beta_g G_i + \beta_e E_i + \beta_{ix} G_i E_i + \epsilon_i
$$
- Test for interaction effect:
> $H_0: \beta_{ix} = 0$
- If $H_0$ is true,
$$
E[y_i] = \begin{cases}
\beta_0 + \beta_e E_i & G_i = 0\\\\
\beta_0 + \beta_g + \beta_e E_i & G_i = 1
\end{cases}
$$
- If $H_0$ is false,
$$
E[y_i] = \begin{cases}
\beta_0 + \beta_e E_i & G_i = 0\\\\
\beta_0 + \beta_g + (\beta_e + \beta_{ix}) E_i & G_i = 1
\end{cases}
$$
- Operation:
  * Regress $y$ on $G$, $E$ and $GxE$;
  * Test for $H_0: \beta_{ix}=0$ using any 1-df tests.
- Things to be careful
  * __Scale__: particularly for continuous $y$;
  * Malspecified model can result in considerable inflation of type I error;
  * The power is relatively low.


## Alternative strategies?
- Exploit additional assumptions
- Case-only analysis
- Muti-SNPs by E testing (extension of gene/pathway level analysis, but much harder)
- Intelligently selecting which SNPs to test


## Joint tests of G + GxE
- MAIN IDEA: Instead of just testing
$$
H_0: \beta_{ix} = 0
$$
we test
$$
H_0: \beta_g = \beta_{ix} = 0
$$ via 2-df test.
- Primarily useful for gene discovery: significance does NOT EXPLICITLY inform interaction analysis.
- A toy data:
  * $Y=1$

| | $G=1$ | $G=0$ |
| --- | --- | --- |
|$E=1$ | 112 | 64 |
|$E=0$ | 112 | 112 |

  * $Y=0$

| | $G=1$ | $G=0$ |
| --- | --- | --- |
|$E=1$ | 100 | 100 |
|$E=0$ | 100 | 100 |

## Joint G + GxE Analysis
- $logit(Pr(Y=1| G, E)) = \beta_0 + \beta_1 G + \beta_2 E$
  * $p(H_0: \beta_1=0) = .070$, not significant!
- $logit(Pr(Y=1| G, E)) = \beta_0 + \beta_1 G + \beta_2 E + \beta_3 GE$
  * $p(H_0: \beta_3=0) = .051$, not significant!
  * But $p(H_0: \beta_1=\beta_3=0) = .029$, significant!

## Multi-SNPs by E interaction
- Instead of looking at a single SNP at a time, can we conduct analysis at multi-SNPs level?
- IDEA:
  * Group SNPs in region/gene/pathway
  * Test join interaction between all SNPs and an environmental factor
- Many approaches for main SNP effects are intuitively applicable, but failed:
  * Interaction term = $G \times E$ is correlated with both $G$ and $E$, which makes permutation methods more challenging.
  * Null model should be correctly captured.
- Consider the following GLM:
$$
g(\mu_i) = \mathbf{X}_i^T \beta_1 + \beta_2 E_i + \mathbf{G}_i^T \beta_3 + \mathbf{G}_i^T E_i \beta_4
$$
  * Outcome: $Y_i$ from exponential distribution family and $\mu_i = E(Y_i)$
  * Non-genetic covariates $\mathbf{X}_i \in \mathbb{R}^q$
  * Environment factor $E_i$
  * A group of $p$ variants $\mathbf{G_i} = (G_{i1}, \ldots, G_{ip})^T \in \mathbb{R}^p$
  * A $p$-vector of interaction terms $S_i = (G_{i1}E_i, G_{i2}E_i, \ldots, G_{ip}E_i)^T$
- We are interested in testing:
$$
H_0: \beta_4 = 0
$$