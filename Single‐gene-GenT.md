GenT tests the null hypothesis that no SNPs in the gene-specific set are associated with the disease trait. The image below shows an overview of the statistical and computational frameworks of the GenT method.

![](https://github.com/noahlorinczcomi/gent/blob/main/overview_images/gent_overview.png)

## Load example data
We now show how to load our example data for the *SYK* gene and perform a gene-based association test with GenT. Z-statistics are from the Alzheimer's disease (AD) GWAS by Bellenguez et al. (2022) and the LD matrix is estimated using 1000 Genomes Phase 3 European samples.
```
data_url="https://raw.githubusercontent.com/noahlorinczcomi/gent/main/example_data/example_GenT_data.Rds"
data=readRDS(url(data_url))
```

## Run analysis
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

The results represent the following:
* `pval`: P-value testing the gene-based null hypothesis
* `shape`: shape parameter of the Gamma null distribution
* `rate`: rate parameter of the Gamma null distribution
* `mu_h0`: expected value of the test statistic under the null hypothesis
* `sigma2_h0`: variance of the test statistic under the null hypothesis

## References
1000 Genomes Project Consortium. (2015). A global reference for human genetic variation. Nature, 526(7571), 68.

Bellenguez, C., Küçükali, F., Jansen, I. E., Kleineidam, L., Moreno-Grau, S., Amin, N., ... & Goldhardt, O. (2022). New insights into the genetic etiology of Alzheimer’s disease and related dementias. Nature genetics, 54(4), 412-436.