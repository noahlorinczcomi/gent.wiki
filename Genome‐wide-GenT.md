We will go through a full example of genome-wide gene-based association testing using GenT. GenT tests the alternative hypothesis that any SNP in a gene-specific set is associated with a phenotype vs the null that no SNP is associated with the phenotype.

Jump to [**TL;DR**](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-GenT#tldr)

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

We have added good choices for each of these column names, but later you can specify which names you are using so these are not required.

## Linkage disequilibrium reference
Linkage disequilibrium (LD) reference panels are used to estimate LD correlations between SNPs in gene-specific sets. We have pre-computed these correlations for each gene (-/+50Kb SNP windows around hg19 start/end) for approximately 18,000 genes using the 1000 Genomes Phase 3 reference panels for EUR, AFR, EAS, SAS, and AMR populations. They can be called like this after loading the `gent` R package: `data(hg19geneposEUR)` for EUR, `data(hg19geneposAFR)` for AFR, etc. But note you don't have to do this. The `gent` functions will do it for you perform a genome-wide analysis.

These objects are population-specific R lists and have the following structure:
```
str(hg19geneposEUR)
$chr1
 $OR4F5
 $SAMD11
 ...
$chr2
 $FAM110C
 $NAGK
 ...
...
```

# GenT Analysis
We can now apply gene-based association testing genome-wide.
```R
library(gent)
library(dplyr)
setwd('data')
ad_gwas=data.table::fread('Kunkle_etal_Stage1_results.txt') # Alzheimer's disease GWAS

# Genome-wide gene-based association testing (GenT)
ad_result=gent_genomewide(
    gwas=ad_gwas,                  # full GWAS summary statistics
    ld_population='EUR',           # population of the LD reference to use. must match your GWAS population
    ld_directory='ld_directory',   # directory in which you executed LD.fetch
    KbWindow=50,                   # Kb window size. SNPs which are within this window will be tested in gene-specific sets
    snp='MarkerName',              # column name of unique SNP identifier in ad_gwas
    chromosome='Chromosome',       # column name of chromosome in ad_gwas
    position='Position',           # column name of SNP base pair position (hg19) in ad_gwas
    effect_allele='Effect_allele', # column name of SNP effect allele in ad_gwas
    z=NULL,                        # Z-statistic column is not present in ad_gwas so set NULL
    beta='Beta',                   # column name of estimated effect size of SNP in ad_gwas
    se='SE',                       # column name of standard error corresponding to estimated effect size of SNP in ad_gwas
    verbose=TRUE)                  # TRUE indicates that progress should be printed to the console
```
The output data frame looks like this:
```
head(ad_result)
```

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
wget https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST007001-GCST008000/GCST007511/Kunkle_etal_Stage1_results.txt

# download pre-computed LD matrices
wget <LD MATRIX ONLINE LOCATION/gene_ld_matrices.tar.gz>
tar -xzf gene_ld_matrices_1kgv3.tar.gz

# R
library(gent)
library(dplyr)
ad_gwas=data.table::fread('Kunkle_etal_Stage1_results.txt') # Alzheimer's disease GWAS

# Genome-wide gene-based association testing (GenT)
ad_result=gent_genomewide(
    gwas=ad_gwas,                       # full GWAS summary statistics
    KbWindow=50,                   # Kb window size. SNPs which are within this window will be tested in gene-specific sets
    ld_population='EUR',           # population of the LD reference to use. must match your GWAS population
    snp='MarkerName',              # column name of unique SNP identifier in ad_gwas
    chromosome='Chromosome',       # column name of chromosome in ad_gwas
    position='Position',           # column name of SNP base pair position (hg19) in ad_gwas
    effect_allele='Effect_allele', # column name of SNP effect allele in ad_gwas
    z=NULL,                        # Z-statistic column is not present in ad_gwas so set NULL
    beta='Beta',                   # column name of estimated effect size of SNP in ad_gwas
    se='SE',                       # column name of standard error corresponding to estimated effect size of SNP in ad_gwas
    verbose=TRUE)                  # TRUE indicates that progress should be printed to the console


```
