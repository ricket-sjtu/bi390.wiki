# Lecture 1: Case-Control Association Testing
___

## 1. Introduction
- Association mapping is now widely used in identifying loci involved 
with complext traits
- Genome-wide association study is now very popular by synchronously 
including millions of loci
- The sample of subjects should be considered unrelated.
- Case-control studies essentially test for independence between 
trait/phenotype and allele/genotype


## 2. Case-control studies
- Allelic association tests
    * Allele is treated as the sampling unit
    * Typically make an assumption of HWE.
    * Alleles within each individual are conditionally independent, 
        given the trait value.
- Genotype association tests
    * Individual is treated as the sampling unit
    * HWE assumption is not needed

## Pearson's $\chi^2$ test for allelic association
- Tests for deviation from independence between trait and allele
- Consider a single marker with 2 allelic type (SNP) labeled "0" 
and "1"
- Contingency table shows the counts of individuals in each cell
- Hypotheses:
    * $H_0$: no association between the row and column variables
    * $H_a$: an association between the two variables
- Computation
    * Expected cell count
    * $\chi^2$ statistic
    * Degree of freedom

### Allelic association with $\chi^2$-test: An example
- Leber Hereditary Optic Neuropathy (LHON) disease
- Marker rs6767450
- Genotype-level contingency table:

| Genotype | CC | CT | TT |
| --- | --- | --- | --- |
| Cases | 6 | 8 | 75 |
| Controls | 10 | 66 | 163 |

- Allele-level contingency table:

| Allele | Cases | Control |
| --- | --- | --- |
| T | 158 | 392 |
| C | 20 | 86 |

- $\chi^2 = 4.369$
- $\text{p-value} = .037$

### Allelic association with Fisher's exact test: An example
- Contingency tables with cells less than 5 observations
- Consider the table below:

| Alleles | Cases | Controls | Total |
| --- | --- | --- | --- |
| T | 21 | 14 | 35 |
| C | 3 | 10 | 13 |
| Total | 24 | 24 | 48 |

- The marginal counts of the table are fixed.
- Let $X$ be the number of case alleles that are T. A test based on 
$X$ can be conducted.
- Under the null hypothesis, $X$ will have a hypergeometric distribution:
$$
P(X=x) = \frac{\binom{35}{x} \binom{13}{24-x}}{\binom{48}{24}}
$$
- In R, `dhyper(x, 35, 13, 24)` can compute the p-value.

### The Armitage-trend test for genotype association
- The Armitage-trend test is the most common genotypic test for unrelated 
individuals
- Consider a single marker with two alleles, say "0" and "1"
- Let

$$
Y_i = \left{\{} \begin{array}{ll}
2, & \mbox{if individual } i \mbox{ has homozygous (0,0)}\\
1, & \mbox{if individual } i \mbox{ has heterozygous (0,1)}\\
0, & \mbox{if individual } i \mbox{ has homozygous (1,1)}
\end{array}\right.
$$

- Let

$$
X_i = \begin{cases}
1, \text{if individual } i \text{ is a case}\\
0, \text{if individual } i \text{ is a control}
\end{cases}
$$

- A simple linear regression model:
$$
Y = \beta_0 + \beta_1 X + \epsilon
$$

- $H_0: \beta_1 = 0$ vs. $H_a: \beta_1 \neq 0$

- Armitage-trend test statistic:
$$
A_r = \frac{\hat{\beta_1}^2}{\text{VAR}(\hat{\beta_1})} = Nr_{xy}^2
$$
where $r_{xy}$ is the correlation between genotype variable $Y$ and 
phenotype variable $X$.
- Note that the variance estimate for $Y$ that is used in the calculation 
of the Armitage-trend test is the sum of squared deviations of $Y$ from 
the fitted value of $Y$ for intercept-only model.
- Under $H_0$, $A_r \sim \chi^2(df=1)$
- The Armitage-trend test can be shown to be valid when HWE does not 
hold.

# The Armitage-trend test: An example
- Here is the contingency table:

| Genotype | CC | CT | TT |
| --- | --- | --- | --- |
| Cases | 6 | 8 | 75 |
| Controls | 10 | 66 | 163 | 

- Compute the Armitage-trend test statistic:
$$
A_r = Nr_{xy}^2
$$
- In R:

```{r}
genotype.arm <- c(rep(2,6), rep(2, 10), rep(1, 8), rep(1, 66), rep(0, 75), rep(0, 163))
phenotype.arm <- c(rep(1, 6), rep(0, 10), rep(1, 8), rep(0, 66), rep(1, 75), rep(0,163))
(Ar <- sum(phenotype.arm) * cor(genotype.arm, phenotype.arm)^2)
(pval <- 1 - pchisq(Ar, 1))
```

# The odds-ratio
- What are odds? A "gambling-friendly" measure of chance.
- What are odds ratios?
- What are the ORs for genotypes:
    * Choose a reference genotype, say, `CC`
    * Compute the odds ratio for the other genotypes:
        - $OR_{TT} = \frac{\text{odds of disease in an individual with TT genotype}}{\text{odds of disease in an individual with CC genotype}}$
        - $OR_{CT} = \frac{\text{odds of disease in an individual with CT genotype}}{\text{odds of disease in an individual with CC genotype}}$
    * $OR=1$ implies no association.
    * $OR<1$ or $OR>1$ implies existence of association.

# Computing the odds ratio for genotypes
- Logistic regression is commonly used to compute the odds ratios and 
confidence intervals for genotypes
- Let $\pi_i$ be the probability that individual $i$ is affected and let $G_i$ 
be the genotype of individual $i$:
$$
\log(\frac{\pi_i}{1-\pi_i} \big| G_i) = \beta_0 + \beta_{CT} \text{I}(G_i=CT) + 
\beta_{TT} \text{I}(G_i=TT)
$$
where $I(\cdot)$ is the indicator function.
- The coefficient estimates for $\hat{\beta_{CT}}$ and $\hat{\beta_{TT}}$ can 
be used to calculate odds ratios by exponentiating the esimates:
$$
\begin{align}
OR_{CT} = \exp(\hat{\beta_{CT}})\\
OR_{TT} = \exp(\hat{\beta_{TT}})
\end{align}
$$
- The 95\%CI can be computed as:
$$
\exp(\hat{\beta} \pm 1.96 \times se(\hat{\beta}))
$$

# Odds ratios based on allele counting
- Allelic odds ratios essentially assumes an additive model
- Genotype `TT` has twice the risk (or protection) of heterozygous genotype `CT`

| Alleles | Cases | Controls |
| --- | --- | --- |
| T | $n_A$ | $n_B$ |
| C | $n_C$ | $n_D$ |

- Then odds ratio for allele `T` can be computed:
$$
\begin{array}{lcl}
OR_{T} &=& \frac{\text{odds of disease with T allele}}{\text{odds of disease with C allele}}\\
&=& \frac{(n_A/n_B)}{(n_C/n_D)}\\
&=& \frac{n_A n_D}{n_B n_C}
\end{array}
$$
- $\text{se}(\log \text{OR}) = \sqrt{1/n_A + 1/n_B + 1/n_C + 1/n_D}$
- Thus we can compute the 95\%CI of the ORs:
$$
\exp(\log(OR) \pm 1.96 \times \text{se}(\log(OR)))
$$