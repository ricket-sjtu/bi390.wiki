# Lecture 8: Rare variants and Collapsing tests
___

## GWAS: Limitations
- GWAS focus on __common__ variants (MAF $\ge 5\%$) whose effects are smaller ($RR=1.2-1.5$);
- __Missing heritability__: Significant GWAS loci only explain a small proportion of the trait heritability.
- Possible reasons:
  * GxG and GxE interactions?
  * Many common causal variants with a very small effects?
  * Epigenetics?
  * __Rare vairants__?

## Common versus rare variants?
- Common variants
  * $MAF > .01 - .05$
  * Strong LD with adjacent variants
- Rare variants
  * $MAF \le 0.01$
  * Relatively novel variants
  * Often weak correlation with other variants

## Why do we care about the rare variants?
- Well, in fact, most of the functional variants are rare.
- But unfortunately, compared to common variants, individual rare variant study is severely underpowered.
- Sample size required to observe a rare variant with $MAF=p$ with at least $\theta$ chance:
$$
n > \frac{\ln(1-\theta)}{2\ln(1-p)}
$$
  * When $\theta=0.999$, then required minimum sample size should be

      | MAF | 0.1 | 0.01 | 0.001 | 0.0001 |
      | :---: | --- | --- | --- | --- |
      | $n$ | 33 | 344 | 3453 | 34537 |
  * That means large sample size is required to observe a rare variant.
- There are a lot more rare variants than common, resulting in higher multiple testing burden.
- Much larger sample size is needed to achieve a sufficient statistical power.


## Association of rare variants: Challenges
- Individual rare variant analyses are underpowered.
- __Cost-effective study design__ is needed to genotype a large number of individuals.
- __Powerful statistical methods and strategies__ are required to test for association:
  * Set-based analysis: region/gene/pathway/network analysis
  * Integrated analysis utilizing the other functional knowledge


## Region-based analysis of rare variants
- Strategy:
  * Identify all observed variants (common/rare) within a sequenced (sub-)region
  * Region can be within a gene, or within a regulatory region
  * Test the joint effects of both common and rare variants while adjusting for covariates.

## Regression models
- $p$ variants within a given region:
$$
\mathbf{G}_i = (g_{i1}, g_{i2}, \ldots, g_{ip})^T, g_{ij} \in \{0, 1, 2\}
$$
- Covariates $\mathbf{X}_i$ can be age, gender, PCs (for population stratification)
- Continuous/binary traits:
$$
g(\mu_i) = \alpha_0 + \mathbf{X}_i^T \mathbf{\alpha} + \mathbf{G}_i^T \mathbf{\beta}
$$
- Test of no region effect:
$$
H_0: \mathbf{\beta} = (\beta_1, \beta_2, \ldots, \beta_p) = 0
$$

## Statistical tests: Categories
- Burden/Collapsing tests
- Supervised/Adaptive Burden/Collapsing tests
- Variance component (similarity) based tests
- Omnibus tests: Hedge against different scenarios

## Burden tests
- Aggregate rare variant information in a region into a __summary dose variable__.
  * Binary Collapsing: CAST
  * CMC
  * Count Collapsing: MZ (GRANVIL)
  * Weighted sum tests
- Most powerful if _all rare variants are causal variants with the same effect size and same direction.

## Burden tests: Principle
- If $p$ is large, then multivariate test $\mathbf{\beta} = 0$ is not powerful.
- __Collapsing__:
  * Suppose $\beta_1 = \beta_2 = \dots = \beta_p = \beta$
  * $g(\mu_i) = \alpha_0 + \mathbf{X}_i^T \alpha + C_i \beta$
  * $C_i = \sum_{j=1}^p g_{ij}$ is the genetic burden
  * Test $H_0: \beta = 0$
- __Example__: Collapse rare variants

| $Y$ | $G_1, G_2, G_3, G_4$ | $C$ |
| --- | --- | --- |
| 1 | 1,0,0,0 | 1 |
| 1 | 0,1,0,0 | 1 |
| 1 | 0,0,1,1 | 2 |
| . | .,.,.,. | . |
| 0 | 0,0,0,0 | 0 |
| 0 | 0,0,0,0 | 0 |
| 0 | 0,0,0,0 | 0 |

- Different models to compute $C_i$:
  * __CAST__: Existence of any rare variants can cause loss of function of a region:
$$
C_i = \begin{cases}
1 & \sum_{j=1}^p g_{ij} > 0 \\\\
0 & \sum_{j=1}^p g_{ij} = 0
\end{cases}
$$
  * __MZ-test__: Dominant genetic model:
$$
C_i = \sum_{j=1}^p I(g_{ij} > 0)
$$
  * __Weighted burden__: Assuming that rarer variant has larger effect
$$
C_i = \sum_{j=1}^p w_j g_{ij}
$$
where
$$
w_j = 1/\sqrt{\text{MAF}_j(1-\text{MAF}_j)}
$$

## Burden test: CMC test
- Li and Leal (2008), Am. J. Hum. Genet.
- One of the variant of burden test
- Algorithm:
  * Group variants based on their MAFs;
  * Collapse each group using CAST approach;
  * Conduct Hotelling's test

## Burden test: Original weighted sum
- Madsen and Browning (2008), Plos Genet
- __Binary trait without covariates__
- __Control only MAF__ and __rank sum test__
  * $w_j = 1/\sqrt{q_j^u (1-q_j^u)}$, where $q_j^u$ is the estimated MAF from control samples only.
  * Test statistic:
$$
C_i = \sum_{j=1}^p w_j g_{ij}; T_{wst} = \sum_{i \in case} rank(C_i)
$$
  * Compute p-value from normal approximation:
$$
Z = (T_{wst} - \hat{\mu})/\hat{\sigma}
$$

## Power of burden tests
- It depends on
  * Number of the variants of effect
  * Number of the variants of no effect
  * Direction of the effects
- Very powerful if most of the variants have effects of same direction.
- Combining multiple variants can greatly increase the power of test on a single variant, respectively.


## Burden tests: Mixed effect directions
- If the effects are of different directions, then the test would lose power.
- But how can we do? Several different approaches have been developed to estimate the effect directions and incorporate them into the burden test:
  * Adaptive Sum Test
  * Estimated regression coefficient (EREC) test

## Burden test: Adaptive sum test
- Han F. and Pan W. (2010), Hum. Hered.
- Fit individual SNP models:
$$
\text{logit}(P(Y=1)) = \alpha_0 + g_j \beta_j
$$
  * then we can set the weights according to the model above:
$$
w_j = \begin{cases}
-1 & \hat{\beta}_j < 0 \mbox{ and } p < .05 \\\\
1 & \mbox{otherwise}
\end{cases}
$$
- And compute $C_i$:
$$
C_i = \sum_{j=1}^p w_j g_{ij}
$$
- Apply it to the final model:
$$
\text{logit}(P(Y=1)) = \alpha_0 + C_i \beta
$$
- Compute $p$-values using permutation.
- Step-up procedure assign $w_j = 0$ if $g_j$ is unlikely associated with the trait of interest.
- Pros:
  * of __robust power__.
- Cons:
  * $p$-value is computed through permutation or bootstrapping, which is computationally intensive.



## Burden tests: Estimating REgression Coefficient (EREC) approach
- MOTIVATION: __True $\beta_j$ is the optimal weight__.
- IDEA:
  * Estimate $\hat{\beta}_j$ by fitting regression model on each individual SNP;
  * Use $w_j = \hat{\beta}_j + \delta$ when the sample size is small ($n < 2000$);
  * Calculate $C_i = \sum_{j=1}^p w_j g_{ij}$;
  * Compute statistic: $T_{EREC} = \sum_{i=1}^n C_i (y_i - \hat{\mu_{0,i}})$
  * Use __score test statistic__ and __parametric bootstrap__ to estimate the $p$-value.
- Cons:
  * Regression on individual SNP is difficult for very rare variants.
  * The constant $\delta$ is arbitrary.
 