xGenT tests the null hypothesis that no SNPs in the gene-specific set are associated with the disease trait using an xQTL-weighted statistic. The image below shows an overview of the statistical and computational frameworks of the xGenT method.

![](https://github.com/noahlorinczcomi/gent/blob/main/overview_images/xgent_overview.png)

## Load example data
We now show how to load our example data for the *RIPK2* gene and perform a gene-based association test integrating brain eQTLs with xGenT. Disease Z-statistics are from the Alzheimer's disease GWAS by Bellenguez et al. (2022); eQTL Z-statistics are from GTEx v8 (https://gtexportal.org/home/) in cerebellum, spinal cord, frontal cortex, cortex, and hippocampal tissues; the LD matrix is estimated using 1000 Genomes Phase 3 European samples.
```
data_url="https://raw.githubusercontent.com/noahlorinczcomi/gent/main/example_data/example_xGenT_data.Rds"
data=readRDS(url(data_url))
```

## Run analysis
```
library(gent)
data=readRDS('example_xGenT_data.Rds') # https://github.com/noahlorinczcomi/gent/tree/main/example_data 
ad_z=data$ad_z # (vector) Z-statistics for 58 SNPs from the AD GWAS for RIPK2 gene
eqtl_z=data$eqtl_z # (matrix) Z-statistics for same 58 SNPs (allele-harmonized) for gene expression association
LD=data$LD # (matrix) LD matrix for 58 SNPs (allele-harmonized)
results=gent(ad_z,LD,xqtl_Z=eqtl_z) # adding `xqtl_Z` weighting matrix makes it xGenT

str(results)
List of 5
 $ pval     : num 0.0948
 $ shape    : num 0.523
 $ rate     : num 0.00388
 $ mu_h0    : num 135
 $ sigma2_h0: num 34818
```