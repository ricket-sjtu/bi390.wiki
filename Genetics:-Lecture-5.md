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