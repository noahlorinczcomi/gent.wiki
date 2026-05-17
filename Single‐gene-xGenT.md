# TL;DR

```R
library(gent)
LD_matrix = 0.5^toeplitz(0:9)
z = MASS::mvrnorm(n=1, mu=rep(0,10), Sigma=LD_matrix)
xqtl_Z = t(MASS::mvrnorm(5, rep(0, 10), Sigma=LD_matrix))
result = gent(
    zs=z,          # vector of variant Z-statistics
    R=LD_matrix,   # LD correlated matrix allele-harmonized to ``z_statistics_vector``,
    xqtl_Z=xqtl_Z  # variant x xQTL context (e.g., tissue) matrix of xQTL Z-statistics
)
```

---

xGenT tests the null hypothesis that no SNPs in the gene-specific set are associated with the disease trait using an xQTL-weighted statistic. The image below shows an overview of the statistical and computational frameworks of the xGenT method.

![](https://github.com/noahlorinczcomi/gent/blob/main/overview_images/xgent_overview.png)

## Load example data
We now show how to load our example data for the *RIPK2* gene and perform a gene-based association test integrating brain eQTLs with xGenT. Disease Z-statistics are from the Alzheimer's disease GWAS by Bellenguez et al. (2022); eQTL Z-statistics are from GTEx v8 (https://gtexportal.org/home/) in cerebellum, spinal cord, frontal cortex, cortex, and hippocampal tissues; the LD matrix is estimated using 1000 Genomes Phase 3 European samples.
```R
data_url="https://raw.githubusercontent.com/noahlorinczcomi/gent/main/example_data/example_xGenT_data.Rds"
data=readRDS(url(data_url))
```

The data looks like this:
```R
str(data)
 $ ad_z  : Named num [1:58] 2.098 2.012 1.123 -0.108 -2.627 ...
  ..- attr(*, "names")= chr [1:58] "rs218899" "rs218904" "rs7841459" "rs11988552" ...
 $ eqtl_z: num [1:58, 1:5] 0 0 0 0 1.47 ...
  ..- attr(*, "dimnames")=List of 2
  .. ..$ : chr [1:58] "rs218899" "rs218904" "rs7841459" "rs11988552" ...
  .. ..$ : chr [1:5] "cortex" "cerebellum" "frontal_cortex" "hippocampus" ...
 $ LD    : num [1:58, 1:58] 1 -0.581 -0.297 -0.101 0.892 ...
  ..- attr(*, "dimnames")=List of 2
  .. ..$ : chr [1:58] "rs218899" "rs218904" "rs7841459" "rs11988552" ...
  .. ..$ : chr [1:58] "rs218899" "rs218904" "rs7841459" "rs11988552" ...
```

See our [Using the LD Matrix](https://github.com/noahlorinczcomi/gent/wiki/Using-the-LD-Matrix) page for instructions on how to download pre-computed LD or calculate your own.

And represents the following:
* `ad_z`: vector of estimated SNP effect sizes on Alzheimer's disease risk
* `eqtl_z`: matrix of estimated SNP effect sizes on *RIPK2* gene expression cortex, cerebellum, frontal cortex, hippocampus, and spinal cord tissues. Tissues are in columns of `eqtl_z`.
* `LD`: LD matrix for the tested SNPs (estimated using the 1000 Genomes Phase 3 European reference panel).

## Run analysis
```R
library(gent)
library(magrittr)
results=data %$% gent(ad_z, LD, xqtl_Z=eqtl_z) # adding `xqtl_Z` weighting matrix makes it xGenT

str(results)
List of 5
 $ pval     : num 0.0948
 $ shape    : num 0.523
 $ rate     : num 0.00388
 $ mu_h0    : num 135
 $ sigma2_h0: num 34818
```

The results represent the following:
* `pval`: P-value testing the gene-based null hypothesis
* `shape`: shape parameter of the Gamma null distribution
* `rate`: rate parameter of the Gamma null distribution
* `mu_h0`: expected value of the test statistic under the null hypothesis
* `sigma2_h0`: variance of the test statistic under the null hypothesis

## References
Lonsdale, J., Thomas, J., Salvatore, M., Phillips, R., Lo, E., Shad, S., ... & Moore, H. F. (2013). The genotype-tissue expression (GTEx) project. Nature genetics, 45(6), 580-585.

1000 Genomes Project Consortium. (2015). A global reference for human genetic variation. Nature, 526(7571), 68.

Bellenguez, C., Küçükali, F., Jansen, I. E., Kleineidam, L., Moreno-Grau, S., Amin, N., ... & Goldhardt, O. (2022). New insights into the genetic etiology of Alzheimer’s disease and related dementias. Nature genetics, 54(4), 412-436.