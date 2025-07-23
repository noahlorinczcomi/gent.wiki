GenT tests the null hypothesis that no SNPs in the gene-specific set are associated with the disease trait. The image below shows an overview of the statistical and computational frameworks of the GenT method.

![](https://github.com/noahlorinczcomi/gent/blob/main/overview_images/gent_overview.png)

We now show how to load our example data for the *SYK* gene and perform a gene-based association test with GenT. Z-statistics are from the Alzheimer's disease (AD) GWAS by Bellenguez et al. (2022) and the LD matrix is estimated using 1000 Genomes Phase 3 European samples.
```
library(gent)
data=readRDS('example_GenT_data.Rds') # https://github.com/noahlorinczcomi/gent/tree/main/example_data/example_GenT_data.Rds
z=data$z # (vector) AD Z-statistics for 805 SNPs corresponding to SYK gene
LD=data$LD # (matrix) LD matrix for the 805 SNPs (allele-harmonized)
results=gent(z,LD)

str(results)
List of 5
 $ pval     : num 1.96e-06
 $ shape    : num 12.7
 $ rate     : num 0.0158
 $ mu_h0    : int 805
 $ sigma2_h0: num 51026
```