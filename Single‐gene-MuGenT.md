MuGenT tests the null hypothesis that no SNPs in the gene-specific set for any population are associated with the disease trait. The image below shows an overview of the statistical and computational frameworks of the MuGenT method and also shows how to perform the MuGenT-PH (MuGenT population heterogeneity) test (see the **MuGenT-PH** subsection below).

![](https://github.com/noahlorinczcomi/gent/blob/main/overview_images/mugent_overview.png)

## Load example data
We show how to load our example data for the *PPP3CA* gene and perform a gene-based test of association with type 2 diabetes (T2D) integrating GWAS data from African American (AFA), East and South Asian (EAS, SAS), European (EUR), and Hispanic (HIS) populations. T2D Z-statistics are from GWAS by Suzuki et al. (2024) and the LD matrices are population-specific and estimated using 1000 Genomes Phase 3 samples.
```
data_url="https://raw.githubusercontent.com/noahlorinczcomi/gent/main/example_data/example_MuGenT_data.Rds"
data=readRDS(url(data_url))
```

## Run analysis
```
library(gent)
t2d_z=data$t2d_z # (matrix) Z-statistics for 150 SNPs (rows) from the EUR, AFA, SAS, EAS, and HIS (columns) GWAS (allele-harmonized) for PPP3CA gene
LD_list=data$LD_list # list of population-specific LD matrices for 150 SNPs (allele-harmonized)
results=mugent(t2d_z,LD_list)

str(results)
List of 5
 $ pval     : num 4.61e-47
 $ shape    : num 8.44
 $ rate     : num 1.69
 $ mu_h0    : num 5
 $ sigma2_h0: num 2.96
```

## References
1000 Genomes Project Consortium. (2015). A global reference for human genetic variation. Nature, 526(7571), 68.

Suzuki, K., Hatzikotoulas, K., Southam, L., Taylor, H. J., Yin, X., Lorenz, K. M., ... & Kamanu, F. K. (2024). Genetic drivers of heterogeneity in type 2 diabetes pathophysiology. Nature, 627(8003), 347-357.