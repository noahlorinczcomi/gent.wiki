MuGenT-Pleiotropy tests the null hypothesis that the gene is not associated with the disease trait in all populations.

## Load example data
We show how to load our example data for the *PPP3CA* gene and perform a gene-based test of pleiotropy across multiple  populations for type 2 diabetes (T2D). T2D  Z-statistics are from the GWAS by Suzuki et al. (2024) and the LD matrices are population-specific and estimated using 1000 Genomes Phase 3 samples.
```
data_url="https://raw.githubusercontent.com/noahlorinczcomi/gent/main/example_data/example_MuGenT_data.Rds"
data=readRDS(url(data_url))
```

## Run analysis
```
library(gent)
t2d_z=data$t2d_z # (matrix) Z-statistics for 150 SNPs (rows) from the EUR, AFA, SAS, EAS, and HIS (columns) GWAS (allele-harmonized) for PPP3CA gene
LD_list=data$LD_list # list of population-specific LD matrices for 150 SNPs (allele-harmonized)
results=mugent_pleio(t2d_z,LD_list)

str(results)
List of 2
 $ result                        : chr "pleiotropy"
 $ adjusted_significance_quantile: num 1.48
```
This test simply compares a test statistic to a critical value and so returns only whether the null hypothesis was rejected (i.e., `$result == 'pleiotropy'`) or not rejected (i.e., `$result == 'no pleiotropy'`).

## References
1000 Genomes Project Consortium. (2015). A global reference for human genetic variation. Nature, 526(7571), 68.

Suzuki, K., Hatzikotoulas, K., Southam, L., Taylor, H. J., Yin, X., Lorenz, K. M., ... & Kamanu, F. K. (2024). Genetic drivers of heterogeneity in type 2 diabetes pathophysiology. Nature, 627(8003), 347-357.