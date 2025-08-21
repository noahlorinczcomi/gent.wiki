[**TL;DR**](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-GenT#tldr)

This page provides a full example of genome-wide gene-based association testing using GenT. GenT tests the alternative hypothesis that any SNP in a gene-specific set is associated with a phenotype vs the null that no SNP is associated with the phenotype. See the single-gene GenT [page](https://github.com/noahlorinczcomi/gent/wiki/Single%E2%80%90gene-GenT) for additional test details.

# Data
## Download GWAS summary statistics
We will use Alzheimer's disease (AD) GWAS summary statistics from Kunkle et al. (2019; Stage I European). The entire example will use the same working directory.
```
wget https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST007001-GCST008000/GCST007511/Kunkle_etal_Stage1_results.txt
```
## Preparing GWAS summary statistics
The GWAS summary statistics must at least have these columns:
* **rsID** (`rsid`): Unique SNP identifier
* **chromosome** (`chr`): Chromosome
* **hg19 position** (`position`): SNP base pair position in build 37 (hg19)
* **effect allele** (`effect_allele`): Allele to which SNP associations with the GWAS phenotype correspond
* **Z-statistic** (`z`): Z-statistic of association between SNP and GWAS phenotype (estimated effect size divided by standard error)

We have stated good choices for each of these column names, but later you can specify which names you are using so these are not required.

## Pre-computed LD matrices
We need estimates of the LD between SNPs in gene-specific sets. We pre-computed LD matrices for approximately 18,000 genes using the [1000 Genomes Phase 3 reference panels](https://www.internationalgenome.org/category/phase-3/) for EUR, AFR, EAS, SAS, and AMR populations. SNPs within -/+50Kb windows around the [Ensembl](https://useast.ensembl.org/biomart/martview) hg19 gene start/end positions were assigned to gene-specific sets.

We recommend using our pre-computed LD matrices. To download ours, first download the `LD.fetch` utility:
```
wget https://raw.githubusercontent.com/noahlorinczcomi/gent/refs/heads/main/LD.fetch
chmod +x LD.fetch
```
Next, download LD matrices for `EUR`, `AFR`, `EAS`, `SAS`, `AMR`, or `ALL` populations in the `ld_matrices` directory like this:
```
./LD.fetch EUR ld_matrices
```
In your current working directory, you will then see `ld_matrices/EUR/chr1`, `ld_matrices/EUR/chr2`, ..., and `ld_matrices/EUR/chr22`.

When running `gent`, you simply have to provide the relative path to the `ld_matrices/` directory and indicate the population as `EUR`, `AFR`, `EAS`, `SAS`, or `AMR` (see the [GenT Analysis](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-GenT/_edit#gent-analysis) section).

*NOTES* 
- Running `./LD.fetch ALL ld_matrices` will download LD matrices for all genes for EUR, AFR, EAS, SAS, and AMR populations.
-  If you want to calculate and use your own LD matrices, see our [Computing your own LD](https://github.com/noahlorinczcomi/gent/wiki/Using-the-LD-Matrix#computing-your-own-ld) page.


# GenT Analysis
We can now apply gene-based association testing genome-wide.
```R
library(gent)
library(dplyr)
library(ggplot2)

# load Alzheimer's disease GWAS data
ad_gwas=data.table::fread('Kunkle_etal_Stage1_results.txt') # Alzheimer's disease GWAS

# calculate SNP Z-scores
ad_gwas=ad_gwas %>% mutate(z=Beta/SE)

# Genome-wide gene-based association testing (GenT)
ad_result=gent_genomewide(
    gwas=ad_gwas,                  # full GWAS summary statistics
    ld_population='EUR',           # population of the LD reference to use. must match your GWAS population
    ld_directory='ld_matrices',    # directory in which LD matrices were saved (second argument to LD.fetch)
    KbWindow=50,                   # Kb window size. SNPs which are within this window will be tested in gene-specific sets
    snp='MarkerName',              # column name of unique SNP identifier in ad_gwas
    chromosome='Chromosome',       # column name of chromosome in ad_gwas
    position='Position',           # column name of SNP base pair position (hg19) in ad_gwas
    effect_allele='Effect_allele', # column name of SNP effect allele in ad_gwas
    z='z',                         # Z-statistic column is not present in ad_gwas so set NULL
    verbose=TRUE)                  # TRUE indicates that progress should be printed to the console
```

The output data frame looks like this:
```
str(ad_result)
tibble [43 × 12] (S3: tbl_df/tbl/data.frame)
 $ pval        : num [1:43] 0.209 0.252 0.372 0.192 0.248 ...
 $ shape       : num [1:43] 3.7 4.21 3.27 3.61 4.2 ...
 $ rate        : num [1:43] 0.0111 0.0105 0.0101 0.0094 0.0107 ...
 $ mu_h0       : int [1:43] 333 400 323 384 393 374 351 423 456 292 ...
 $ sigma2_h0   : num [1:43] 30009 37977 31903 40872 36737 ...
 $ gene        : chr [1:43] "ACAP3" "AGRN" "ANKRD65" "ATAD3A" ...
 $ m           : int [1:43] 333 400 323 384 393 374 351 423 456 292 ...
 $ chr         : num [1:43] 1 1 1 1 1 1 1 1 1 1 ...
 $ gene_start  : num [1:43] 1227756 955503 1353800 1447531 1407143 ...
 $ window_start: num [1:43] 1177756 905503 1303800 1397531 1357143 ...
 $ gene_end    : num [1:43] 1244989 991496 1357149 1470067 1433228 ...
 $ window_end  : num [1:43] 1294989 1041496 1407149 1520067 1483228 ...
```

The results mean this:
* `pval`: P-value testing the gene-based null hypothesis
* `shape`: Shape parameter of the Gamma null distribution
* `rate`: Rate parameter of the Gamma null distribution
* `mu_h0`: Expected value of the gene-based test statistic under the null hypothesis
* `sigma2_h0`: Variance of the gene-based test statistic under the null hypothesis
* `gene`: Gene symbol
* `m`: Number of SNPs tested in gene-specific set
* `chr`: Chromosome of gene
* `gene_start`: Start position of gene (Ensembl hg19)
* `window_start`: Start position of window in which SNPs were captured for this gene (hg19)
* `gene_end`: End position of gene (Ensembl hg19)
* `window_end`: End position of window in which SNPs were captured for this gene (hg19)

# Plotting
You can create genome-wide plots of the results using built-in Manhattan (`gent_manhattan()`) and quantile-quantile (`gent_qq()`) plot functions. These return `ggplot` objects which can be further manipulated after you create them.

## Manhattan plot
```R
gent_manhattan(ad_result) + coord_cartesian(ylim=c(0,100))
```
<p align="center">
  <img src="https://github.com/noahlorinczcomi/gent/blob/main/wiki_images/gent_manhattan.png" width=50%>
</p>

## Quantile-Quantile (QQ) plot
```R
gent_qq(ad_result) + ggtitle('QQ plot of GenT (AD)')
```
<p align="center">
  <img src="https://github.com/noahlorinczcomi/gent/blob/main/wiki_images/gent_qq.png" width=50%>
</p>


# TL;DR
```
# UNIX
# download GWAS summary statistics
mkdir project_folder && cd project_folder
wget https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST007001-GCST008000/GCST007511/Kunkle_etal_Stage1_results.txt

# download pre-computed LD matrices
wget https://raw.githubusercontent.com/noahlorinczcomi/gent/refs/heads/main/LD.fetch
chmod +x LD.fetch
./LD.fetch EUR ld_matrices

# R
library(gent)
library(dplyr)
library(ggplot2)

# load Alzheimer's disease GWAS data
ad_gwas=data.table::fread('Kunkle_etal_Stage1_results.txt') # Alzheimer's disease GWAS
ad_gwas %>% mutate(z=Beta/SE)

# Genome-wide gene-based association testing (GenT)
ad_result=gent_genomewide(
    gwas=ad_gwas,                  # full GWAS summary statistics
    KbWindow=50,                   # Kb window size. SNPs which are within this window will be tested in gene-specific sets
    ld_population='EUR',           # population of the LD reference to use. must match your GWAS population
    ld_directory='ld_matrices',    # directory in which LD matrices were saved (second argument to LD.fetch)
    snp='MarkerName',              # column name of unique SNP identifier in ad_gwas
    chromosome='Chromosome',       # column name of chromosome in ad_gwas
    position='Position',           # column name of SNP base pair position (hg19) in ad_gwas
    effect_allele='Effect_allele', # column name of SNP effect allele in ad_gwas
    z=NULL,                        # Z-statistic column is not present in ad_gwas so set NULL
    beta='Beta',                   # column name of estimated effect size of SNP in ad_gwas
    se='SE',                       # column name of standard error corresponding to estimated effect size of SNP in ad_gwas
    verbose=TRUE)                  # TRUE indicates that progress should be printed to the console

# Plot summaries
gent_manhattan(ad_result) + coord_cartesian(ylim=c(0,100))
gent_qq(ad_result) + ggtitle('QQ plot of GenT (AD)')
```
