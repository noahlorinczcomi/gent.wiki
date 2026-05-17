# TL;DR 

```R
library(gent)
LD_matrix = 0.5^toeplitz(0:9)
z = MASS::mvrnorm(n=1, mu=rep(0,10), Sigma=LD_matrix)
result = gent(
    zs=z,         # vector of variant Z-statistics
    LD=LD_matrix  # LD correlated matrix allele-harmonized to ``z_statistics_vector`` 
)
```

---

GenT tests the null hypothesis that no SNPs in the gene-specific set are associated with the disease trait. The image below shows an overview of the statistical and computational frameworks of the GenT method.

![](https://github.com/noahlorinczcomi/gent/blob/main/overview_images/gent_overview.png)

## Load example data
We now show how to load our example data for the *SYK* gene and perform a gene-based association test with GenT. Z-statistics are from the Alzheimer's disease (AD) GWAS by Bellenguez et al. (2022) and the LD matrix is estimated using 1000 Genomes Phase 3 European samples.
```R
data_url="https://raw.githubusercontent.com/noahlorinczcomi/gent/main/example_data/example_GenT_data.Rds"
data=readRDS(url(data_url))
```

The data looks like this:
```R
str(data)
List of 2
 $ z : Named num [1:805] -3.35 -1.14 -3.34 -3.3 -1.01 ...
  ..- attr(*, "names")= chr [1:805] "rs12380216" "rs34993748" "rs10993665" "rs10993666" ...
 $ LD: num [1:805, 1:805] 1 -0.0802 0.95 0.9468 -0.3439 ...
  ..- attr(*, "dimnames")=List of 2
  .. ..$ : chr [1:805] "rs12380216" "rs34993748" "rs10993665" "rs10993666" ...
  .. ..$ : chr [1:805] "rs12380216" "rs34993748" "rs10993665" "rs10993666" ...
```

And represents the following:
* `ad_z`: vector of estimated SNP effect sizes on Alzheimer's disease risk
* `LD`: LD matrix for the tested SNPs (estimated using the 1000 Genomes Phase 3 European reference panel).

See our [Using the LD Matrix](https://github.com/noahlorinczcomi/gent/wiki/Using-the-LD-Matrix) page for instructions on how to download pre-computed LD or calculate your own.

## Run analysis
```R
library(gent)
library(magrittr)
results=data %$% gent(z, LD)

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