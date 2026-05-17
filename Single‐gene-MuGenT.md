# TL;DR

```R
library(gent)
LD_list = lapply(1:5, function(.) 0.5^toeplitz(0:9))
z = t(MASS::mvrnorm(n=5, mu=rep(0,10), Sigma=LD_matrix))
result = mugent(
    Z=z,            # variant x ancestry or trait Z-statistics
    ldlist=LD_list  # ancestry- or trait-specific list of LD matrices
)
str(result)
```

---

MuGenT tests the null hypothesis that no SNPs in the gene-specific set for any population are associated with the disease trait. The image below shows an overview of the statistical and computational frameworks of the MuGenT method and also shows how to perform the MuGenT-PH (MuGenT population heterogeneity) test (see the **MuGenT-PH** subsection below).

![](https://github.com/noahlorinczcomi/gent/blob/main/overview_images/mugent_overview.png)

## Load example data
We show how to load our example data for the *PPP3CA* gene and perform a gene-based test of association with type 2 diabetes (T2D) integrating GWAS data from African American (AFA), East and South Asian (EAS, SAS), European (EUR), and Hispanic (HIS) populations. T2D Z-statistics are from GWAS by Suzuki et al. (2024) and the LD matrices are population-specific and estimated using 1000 Genomes Phase 3 samples.
```R
data_url="https://raw.githubusercontent.com/noahlorinczcomi/gent/main/example_data/example_MuGenT_data.Rds"
data=readRDS(url(data_url))
```

This is what the data looks like:
```R
str(data)
List of 2
 $ t2d_Z  : num [1:150, 1:5] 0.8 -0.832 -0.38 1.973 -1.875 ...
  ..- attr(*, "dimnames")=List of 2
  .. ..$ : chr [1:150] "rs12649554" "rs17030692" "rs2645371" "rs2132693" ...
  .. ..$ : chr [1:5] "EUR" "AFA" "EAS" "SAS" ...
 $ LD_list:List of 5
  ..$ : num [1:150, 1:150] 1 -0.00303 0.30058 0.17293 0.03474 ...
  .. ..- attr(*, "dimnames")=List of 2
  .. .. ..$ : chr [1:150] "rs12649554" "rs17030692" "rs2645371" "rs2132693" ...
  .. .. ..$ : chr [1:150] "rs12649554" "rs17030692" "rs2645371" "rs2132693" ...
  ..$ : num [1:150, 1:150] 1 0.08 0.3167 -0.0168 0.1342 ...
  .. ..- attr(*, "dimnames")=List of 2
  .. .. ..$ : chr [1:150] "rs12649554" "rs17030692" "rs2645371" "rs2132693" ...
  .. .. ..$ : chr [1:150] "rs12649554" "rs17030692" "rs2645371" "rs2132693" ...
  ..$ : num [1:150, 1:150] 1 0.4351 -0.5182 0.4365 0.0442 ...
  .. ..- attr(*, "dimnames")=List of 2
  .. .. ..$ : chr [1:150] "rs12649554" "rs17030692" "rs2645371" "rs2132693" ...
  .. .. ..$ : chr [1:150] "rs12649554" "rs17030692" "rs2645371" "rs2132693" ...
  ..$ : num [1:150, 1:150] 1 -0.216 0.517 -0.337 0.17 ...
  .. ..- attr(*, "dimnames")=List of 2
  .. .. ..$ : chr [1:150] "rs12649554" "rs17030692" "rs2645371" "rs2132693" ...
  .. .. ..$ : chr [1:150] "rs12649554" "rs17030692" "rs2645371" "rs2132693" ...
  ..$ : num [1:150, 1:150] 1 0.1839 -0.4125 0.4283 0.0191 ...
  .. ..- attr(*, "dimnames")=List of 2
  .. .. ..$ : chr [1:150] "rs12649554" "rs17030692" "rs2645371" "rs2132693" ...
  .. .. ..$ : chr [1:150] "rs12649554" "rs17030692" "rs2645371" "rs2132693" ...
```

See our [Using the LD Matrix](https://github.com/noahlorinczcomi/gent/wiki/Using-the-LD-Matrix) page for instructions on how to download pre-computed LD or calculate your own.

## Run analysis
```R
library(gent)
library(magrittr)
results=data %$% mugent(t2d_Z,LD_list)

str(results)
List of 5
 $ pval     : num 5.52e-47
 $ shape    : num 8.42
 $ rate     : num 1.68
 $ mu_h0    : num 5
 $ sigma2_h0: num 2.97
```

The results represent the following:
* `pval`: P-value testing the gene-based null hypothesis
* `shape`: shape parameter of the Gamma null distribution
* `rate`: rate parameter of the Gamma null distribution
* `mu_h0`: expected value of the test statistic under the null hypothesis
* `sigma2_h0`: variance of the test statistic under the null hypothesis

## References
1000 Genomes Project Consortium. (2015). A global reference for human genetic variation. Nature, 526(7571), 68.

Suzuki, K., Hatzikotoulas, K., Southam, L., Taylor, H. J., Yin, X., Lorenz, K. M., ... & Kamanu, F. K. (2024). Genetic drivers of heterogeneity in type 2 diabetes pathophysiology. Nature, 627(8003), 347-357.