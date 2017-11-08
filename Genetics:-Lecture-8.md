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
<center>

| MAF | 0.1 | 0.01 | 0.001 | 0.0001 |
| :---: | --- | --- | --- | --- |
| $n$ | 33 | 344 | 3453 | 34537 |

</center>