# Lecture 9: Kernel (Variance Component) Tests and Omnibus Tests on Rare Variants
___

## Kernel (Variance Component) Tests
- Burden tests are not powerful if _the variants are of different effect directions or many of the variants are of not effects_.
- Variance components tests, a "similarity" based test, have been proposed to address it. 

## C-alpha Test
- Neal BM, et al (2011), Plos Genet.
- __Case-control studies without covariates__.
- Here is the confusion matrix for a variant:

  |  | a | A | Total |
  | --- | --- | --- | --- |
  | Case | $r_{j1}$ | $r_{j2}$ | $r$ |
  | Control | $s_{j1}$ | $s_{j2}$ | $s$ |
  | Total | $n_{j1}$ | $n_{j2}$ | $n$ |

- Under $H_0$:
$$
r_{j1} \sim \text{Binomial}(n_{j1}, q), q = r/n
$$
  * For __risk-increasing__ variants:
$$
r_{j1} - n_{j1}q > 0
$$
  * Fr __risk-decreasing__ variants:
$$
r_{j1} - n_{j1}q < 0
$$
- Test statistic:
$$
T_{\alpha} = \sum_{j=1}^p (r_{j1} - n_{j1}q)^2 - \sum_{j=1}^p n_{j1}q(1-q)
$$
  * The test statistic is robust in the presence of opposite association directions.
- Weighting scheme:
$$
T_{\alpha} = \sum_{j=1}^p w_j (r_{j1} - n_{j1}q)^2 - \sum_{j=1}^p w_j n_{j1}q(1-q)
$$
- The statistic is used for testing the __overdispersion due to genetic effects__.
  * Neyman's $C(\alpha)$ test
- $p$-value is computed using __permutation__ based on __normal approximation__ of the distribution of the statistics.
  * Does not work well when $p$ is small or moderate.
- Pros:
  * Robust in the presence of opposite association directions.
- Cons:
  * Permutation is computationally intensive.
  * Cannot adjust for covariates.

## Sequence Kernel Association Test (SKAT)
- Wu, et al (2011, 2012), Am. J. Hum. Genet.
- Recall the original regression model:
$$
g(\mu_i) = \alpha_0 + \mathbf{X}_i^T \alpha + \mathbf{G}_i^T \beta 
$$
- Variance Component Tests:
  * Assume $\beta_j \sim D(0, w_j^2 \tau)$
  * $H_0: \tau = 0  \Leftrightarrow H_0: \beta_1 = \dots = \beta_p = 0$
- $\beta_j \sim D(0, w_j^2 \tau)$: $\tau=0$ is on the boundary of the hypothesis.
- Score test statistic for $\tau=0$:
$$
Q_{SKAT} = (\mathbf{y} - \hat{\mu_0})^T \mathbf{K} (\mathbf{y} - \hat{\mu_0})
$$
where $\mathbf{K} = \mathbf{GWWG^T}$ is the weighted linear kernel:
  * $\mathbf{W} = \text{diag}(w_1, w_2, \ldots, w_p)$

- The C-alpha test is the special case of SKAT:
  * No covariates
  * Flat weights
  * $Q_{SKAT} = \sum_{j=1}^p (r_{j1} - n_{j1}q)^2$
- $Q_{SKAT}$ is the weighted sum of the score test statistic for each single variant.

$$
\begin{array}{lcl}
Q_{SKAT} &=& (\mathbf{y} - \hat{\mu_0})^T \mathbf{GWWG^T} (\mathbf{y} - \hat{\mu_0}) \\\\
&=& \sum_{j=1}^p w_j^2 \mathbf{g_j}^T (\mathbf{y}-\hat{\mu_0}) \\\\
&=& \sum_{j=1}^p w_j^2 U_j^2
\end{array}
$$
  * where $U_j = \sum_{i=1}^n (g_{ij} - \mu_{0i})$
  * In fact $U_j$ is the score of SNP-$j$ only model:
$$
g(\mu_i) = \alpha_0 + \mathbf{X_i}^T \alpha + g_{ij}\beta_j
$$

## SKAT
- $Q_{SKAT}$ asymptotically follows a __mixture of $\chi^2$-distribution__ under $H_0$:
$$
\begin{array}{lcl}
Q_{SKAT} &=& (\mathbf{y} - \hat{\mu_0})^T \mathbf{K}(\mathbf{y} - \hat{\mu_0}) \\\\
&=& (\mathbf{y} - \hat{\mu_0})^T \hat{V}^{-1/2} \hat{V}^{1/2}\mathbf{K} \hat{V}^{1/2} \hat{V}^{-1/2}(\mathbf{y} - \hat{\mu_0}) \\\\
&=& \sum_{j=1}^p \lambda_j [\mathbf{u_j}^T \hat{V}^{-1/2}(\mathbf{y} - \hat{\mu_0})]^2 \\\\
&\approx& \sum_{j=1}^p \lambda_j \chi^2_{1,j} 
\end{array}
$$
where $\lambda_j$ and $\mathbf{u_j}$ are __eigenvalue and eigenvector__ of $\mathbf{P^{1/2}KP^{1/2}}$, and $\mathbf{P} = \widehat{V}^{-1} - \widehat{V}^{-1} \tilde{X}(\tilde{X}^T \hat{V}^{-1} \tilde{X})^{-1} \tilde{X}^T \hat{V}^{-1}$ is the __projection matrix__ to account for estimated $\alpha$.

## SKAT: Computing the $p$-value
- $p$-value can be computed by inverting the characteristic function using Davies' method (1973, 1980).
  * Characteristic function:
$$
\varphi_x(t) = E(e^{itx})
$$
  * Characteristic function of $\sum_{j=1}^p \lambda_j \chi^2_{1,j}$:
$$
\varphi_x(t) = \prod_{i=j}^p (1 - 2\lambda_j i t)^{-1/2}
$$
  * Inverse formula:
$$
P(X < u) = \frac{1}{2} - \frac{1}{\pi} \int_0^{\infty} \frac{lm[e^{-itu}\varphi_x(t)]}{t} dt
$$

## SKAT: Small sample adjustment
- Lee, et al. (2012), Am J Hum Genet
- When the sample size is small and the trait is binary, the asymptotics does not work well.
- __SKAT statistic__:
$$
\begin{array}{lcl}
Q_{SKAT} &=&  (\mathbf{y} - \widehat{\mu_0})^T \mathbf{K}(\mathbf{y} - \widehat{\mu_0}) \\\\
 &=& \sum_{v=1}^p \lambda_v \eta_v^2
\end{array}
$$
where $\eta_v$s are asymptotically independent and follows __$N(0,1)$__.
- When the trait is binary and the sample size is small:
  * $Var(\eta_v) < 1$;
  * $\eta_v$s are negatively correlated.
- Mean and variance of $Q_{SKAT}$:

  | | Mean | Variance |
  | --- | --- | --- |
  | Large sample | $\sum \lambda_j$ | $\sum \lambda_j^2$ |
  | Small sample | $\sum \lambda_j$ | $\sum \lambda_j \lambda_k c_{jk}$ |
- Adjust the null distribution of $Q_{SKAT}$ using the estimated small sample variance.

## Small sample adjustment
- Variance adjustment failed to accurately approximate the far tail region.
- __Kurtosis adjustment__ does:
  * Estimate the kurtosis of $Q_{SKAT}$ using parametric bootstrap;
  * $\hat{\gamma}$ (the estimated kurtosis)
  * Estimated degrees of freedom: $\widehat{df} = 12/\hat{\gamma}$
  * The distribution under null hypothesis:
$$
(Q_{SKAT} - \sum_{j=1}^p \lambda_j^2) \frac{\sqrt{2\widehat{df}}}{\sqrt{\sum \lambda_j \lambda_k c_{jk}}} + \widehat{df} \sim \chi^2_{\widehat{df}}
$$

## General SKAT
$$
g(\mu_i) = \alpha_0 + \mathbf{X}_i \alpha + h_i
$$
where $h_i \sim GP(\mathbf{0}, \tau K)$.
- Kernel function $K(G_i, G_j)$ measures genetic similarity between two subjects.
- Examples:
  * Linear kernel indicates linear effects:
$$
K(Z_i, Z_j) = w_1^2 Z_{i1}Z_{j1} + \ldots + w_p^2 Z_{ip} Z_{jp}
$$
  * IBS kernel (Epistatic effect: SNP-SNP interaction):
$$
K(Z_i, Z_j) = \frac{\sum_{k=1}^p w_k^2 IBS(Z_{ik}, Z_{jk})}{2p}
$$


## Omnibus Tests
- Questions:
  * Which groups of variants test? i.e., what is the threshold for "rare"?
  * Which type of test should I use? Variance component or burden?
- Truth is unknown: it depends on the situation.
- Omnibus tests: work well across situations.

## Variance Threshold (VT) test
- Price AL, Kryukov GV, et al. (2010) Am J Hum Genet
- Use a fixed threshold for rare variant: .01, .05, .01?
- Choosing an appropriate threshold can have a huge impact on the power: prefer to restrict analysis to the meaningful variants.
- Find the __optimal threshold__ to increase the power:
  * Weight:
$$
w_j(t) = \begin{cases}
1 & MAF_j \le t \\\\
0 & \mbox{otherwise}
\end{cases}
$$
  * $C_i(t) = \sum w_j(t) g_{ij}$
  * Test statistic:
$$
Z_{max} = max_t Z(t)
$$
where $Z(t)$ is the $Z$-value of $C_i(t)$.
  * Price et al. propose to use permutation to compute the $p$-value.
  * Lin and Tang (2011) calculated the $p$-value through numerical integration using normal approximation.
- Pros:
  * More robust than using a fixed threshold.
  * Provide information on the MAF ranges of the causal variants.
- Cons:
  * Lose power if there are opposite association directions.

## SKAT versus Collapsing
- Collapsing tests are more powerful when a large proportion of the variants are causal and effects are in the same direction.
- SKAT is more powerful when a small proportion of the variants are causal and effects have mixed directions.
- Both scenarios can happen when scanning the genome.
- Best test to use depends on the underlying biology
  * Difficult to choose which test to use in practice.

- A unified approach is required to work well under both situations.
  * __Omnibus tests__

## Combine $p$-values of Burden and SKAT
- DerKach A et al. (2013), Geneti Epi
- __Fisher method__:
$$
Q_{Fisher} = -2\log(P_{burden}) - 2\log(P_{SKAT})
$$
  * $Q_{Fisher} \sim \chi^2_{df=4}$ when the two $p$-values are independent.
  * Since they are not independent, $p$-value is calculated through resampling.
  * __Mist (Sun et al, 2013) modifies the SKAT statistic to make them independent.

## Combine test statistics: Unified test statistic
- Lee et al. (2012). Biostatistics
- Combine test of burden and SKAT:
$$
Q_{\rho} = (1 - \rho)Q_{SKAT} + \rho Q_{burden}
$$
  * $\rho=0$: SKAT tests
  * $\rho=1$: Burden test

## Unified test statistic: Derivation
- Model:
$$
g(\mu_i) = \mathbf{X_i \alpha + G_i \beta}
$$
where $\beta_j/w_j$ follows an arbitrary distribution with mean 0 and variance $\tau$; and the correlation between $\beta_j$s is $\rho$.
- Special cases:
  * SKAT: $\rho = 0$
  * Burden: $\rho = 1$
  * Combined: $0 < \rho < 1$
- $Q_p$ is the test statistic for SKAT with $corr(\beta) = R(\rho)$
  * $R(\rho) = (1-\rho)\mathbf{I} + \rho \mathbf{1} \mathbf{1}^T$
  * $K(\rho) = \mathbf{GWR(\rho)WG^T}$
  $$
\begin{array}{lcl}
Q_p &=& (\mathbf{y} - \hat{\mu})^T K(\rho) (\mathbf{y} - \hat{\mu}) \\\\
&=& (1-\rho)Q_{SKAT} + \rho Q_{burden}
\end{array}
  $$
- 