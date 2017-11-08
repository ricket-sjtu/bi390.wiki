# Lecture 5: Population structure inference
___

## What is population structure?
- Human originally spread across the world thousands of years ago.
- Migration and genetic drift led to genetic diversity between the isolated groups.
- The genetic ancestry difference among individuals from different populations, is called the __population structure__
- It is widely used in a variety of fields:
  * Population genetics
  * Genetic association
  * Personalized medicine
  * Forensics
- High-throughput technologies have triggered the advancement of inferring the population structures using high-density genetic markers.

## Using Principal component analysis (PCA) to infer the population structure
- PCA is the most widely used technique to identify and adjust for the ancestry difference among individuals in genetic association studies.
- PCA is a unsupervised learning approach for dimensionality reduction through orthogonal linear transformation of the original data to a new coordinate system.
- PCs are calculated as the covariates to explain the difference among the sample individuals in the genetic data
- EIGENSTRAT (Price et al., 2006) is a popular implementation of PCA.

## Data structure
- $n$ individuals, indexed by $i=1,2,\ldots,n$
- $m$ autosomal genetic markers, indexed by $j=1,2,\ldots,m$
- genetic value for marker $j$ of individual $i$ is $x_{ij} \in \{0,1,2\}$ to denote the number of reference alleles
- Center and standardize the genetic values:
$$
z_{ij} = \frac{x_{ij}}{\sqrt{p_j(1-p_j)}}
$$
where $p_j$ is the expected allele frequence for marker $j$.


## Genetic correlation estimation
- Given: $\mathbf{Z} \in \mathbb{R}^{n \times m}$
- genetic correlation matrix $\hat{\Phi} \in \mathbb{R}^{n \times n}$:
$$
\hat{\Phi} = \frac{1}{m} \mathbf{Z}\mathbf{Z}^T
$$
- $\hat{\phi}_{ij}$ is the average genome-wide correlation between individual $i$ and $j$.
- The individuals with same/similar ancestry show more genetically correlated than those with different ancestry.


## Standard PCA
- Standard PCA is performed by eigendecomposing the genetic correlation matrix $\hat{\Phi}$
- Orthogonal axes of variation, linear combination of SNPs, that best explain the genotypic variability amongst the $n$ individuals are identified.
- The results:
  * A set of $n$ length-$n$ eigenvectors, $(\mathbf{v}_1, \ldots, \mathbf{v}_n)$, where $\mathbf{v}_d$ is the column vector of coordinates along $d^{th}$ axis
  * and a corresponding set of eigenvalues, $(\lambda_1 \ge \lambda_2  \ge \ldots \ge \lambda_n)$ in decreasing order, where $\lambda_d$ is proportional to the percentage of variability explained by $\mathbf{v}_d$
- These eigenvectors (PCs) are used as surrogates for population structure.  

## PCA for related samples: PC-AiR algorithm
1. Estimate the relatedness of all pairs of individuals in the sample.
2. Partition the sample into unrelated set and related set.
3. Conduct PCA on the set of unrelated set.
4. Predict PCs for the set of related individuals based on the genetic similarities with the unrelated set.

## Admixed populations
- Some recent and ongoing genetic studies focused on __admixed populations__:
> population characterized by ancestry derived from two or more ancestral populations that were reproductively isolated.
- Admixed population arises from
  * transalantic slave trade
  * colonization of the Americans
  * other long-distance migrations 
 - Admixed population can be
  * highly genetically heterogeneous
  * forming population structure
 - Statistical methods for estimating admixture are available

## Supervised learning for ancestral admixture
- Methods for supervised learning of ancestry proportion for an admixed individual
  * ADMIXTURE
  * FRAPPE
- Common algorithms
  * Hidden Markov Models (HMMs)
  * Expectation-Maximization (EM)
- Example:
  * Sequence for an admixed individual:
  * Sequences for samples selected from "homogeneous" reference population:

## Reference
- Alexander, D.H., Novembre, J., Lange, K. (2009). Fast
model-based estimation of ancestry in unrelated individuals.
Genome Res. 19,1655-1664.
- Conomos MP, Miller M, Thornton T (2015). Robust Inference
of Population Structure for Ancestry Prediction and
Correction of Stratification in the Presence of Relatedness.
Genetic Epidemiology 39, 276-93
- Novembre, J., Johnson, T., Bryc, K., Kutalik, Z., Boyko,
A.R., Auton, A., Indap, A., King, K.S., Bergmann, S., Nelson,
M.R. (2008). Genes mirror geography within Europe. Nature
456, 98-101.
- Patterson,N., Price, A.L., Reich, D. (2006) Population
structure and eigenanalysis. PLoS Genet. 2, e190.
- Sabatti, C., Service, S. K., Hartikainen, A. L., Pouta, A.,
Ripatti, S., Brodsky, J., et al. (2009). Genome-wide
association analysis of metabolic traits in a birth cohort from
a founder population. Nature Genetics., 41, 35-46.