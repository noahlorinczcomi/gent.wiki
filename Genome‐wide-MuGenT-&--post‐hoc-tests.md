Jump to [**TL;DR**](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-MuGenT#tldr)

On this page, we walk through an example of genome-wide gene-based association testing using MuGenT in two populations.
* **MuGenT** tests the alternative hypothesis that at least one SNP in a gene-specific set is associated with a phenotype in at least one population.
* **MuGenT-PH** tests the alternative hypothesis that at least one SNP in a gene-specific set has an effect on a phenotype which differs in magnitude in another population.
* **MuGenT-Pleio** tests the alternative hypothesis that at least one SNP in a gene-specific set is associated with a phenotype in multiple populations simultaneously.

The `mugent_genomwide()` function will automatically perform MuGenT, MuGenT-PH, and MuGenT-Pleiotropy. See the [MuGenT](https://github.com/noahlorinczcomi/gent/wiki/Single%E2%80%90gene-MuGenT), [MuGenT-PH](https://github.com/noahlorinczcomi/gent/wiki/Single%E2%80%90gene-MuGenT%E2%80%90PH), and [MuGenT-Pleio](https://github.com/noahlorinczcomi/gent/wiki/Single%E2%80%90gene-MuGenT%E2%80%90Pleiotropy) pages for single-gene analysis examples.

# Data
## Download GWAS summary statistics
We will use the hospitalized COVID vs population control GWAS performed in European (EUR) and African (AFR) populations separately. Download the data like this:
```
cd data
wget -O HOSPITALIZED_vs_POPULATION_AFR.tsv.gz https://storage.googleapis.com/covid19-hg-public/freeze_7/results/20220403/pop_spec/sumstats/COVID19_HGI_B2_ALL_afr_leave23andme_20220403.tsv.gz
wget -O HOSPITALIZED_vs_POPULATION_EUR.tsv.gz https://storage.googleapis.com/covid19-hg-public/freeze_7/results/20220403/pop_spec/sumstats/COVID19_HGI_B2_ALL_eur_leave23andme_20220403.tsv.gz
```

## Preparing GWAS summary statistics
The GWAS summary statistics from both populations must at least have these columns:
* **rsID** (`rsid`): Unique SNP identifier
* **chromosome** (`chr`): Chromosome
* **hg19 position** (`position`): SNP base pair position in build 37 (hg19)
* **effect allele** (`effect_allele`): Allele to which SNP associations with the GWAS phenotype correspond
* **Z-statistic** (`z`): Z-statistic of association between SNP and GWAS phenotype (estimated effect size divided by standard error)

We have added good choices for each of these column names, but later you can specify which names you are using so these are not required.

## Download Linkage disequilibrium references
Linkage disequilibrium (LD) reference panels are used to estimate LD correlations between SNPs in gene-specific sets. We have pre-computed these correlations for each gene (-/+50Kb SNP windows around hg19 start/end) for approximately 18,000 genes using the 1000 Genomes Phase 3 reference panels for EUR, AFR, EAS, SAS, and AMR populations. These are too large in file size to be packaged with the `gent` R package so you must download and unpack them like this:

```
cd data
mkdir ld_matrices && cd ld_matrices
wget <LD MATRIX ONLINE LOCATION.tar.gz>
tar -xzf gene_ld_matrices_1kgv3.tar.gz
```

The file structure is like this:
```
/EUR 
  |- chr1
    |- A3GALT2.Rds
    |- AADACL3.Rds
    |- ...
  |- chr2
    |- ...
  |- ...

/AFR 
  |- chr1
    |- A3GALT2.Rds
    |- AADACL3.Rds
    |- ...
  |- chr2
    |- ...
  |- ...

/...
```

These objects are population-specific R lists and have the following structure:
```
str(hg19geneposAFR)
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

# MuGenT Analysis
We can now apply gene-based association testing genome-wide. Unlike GenT, MuGenT requires specifying multiple GWAS summary statistics and multiple LD reference populations. (Note that this function can also be used for a multi-trait analysis in a single population, though we don't discuss that here).
```R
library(data.table)
library(gent)
library(dplyr)
# load full GWAS summary statistics for European (eur_gwas) and African (afr_gwas) populations
eur_gwas=fread('HOSPITALIZED_vs_POPULATION_EUR.tsv.gz') # European COVID GWAS
afr_gwas=fread('HOSPITALIZED_vs_POPULATION_AFR.tsv.gz') # African COVID GWAS

# add Z-scores
eur_gwas=eur_gwas %>% mutate(z=all_inv_var_meta_beta/all_inv_var_meta_sebeta)
afr_gwas=afr_gwas %>% mutate(z=all_inv_var_meta_beta/all_inv_var_meta_sebeta)

# Genome-wide multi-population gene-based association testing (MuGenT)
covid_result=mugent_genomewide(
    gwas_list = list(EUR=eur_gwas, AFR=afr_gwas),     # full GWAS summary statistics in each population
    ld_population_list = list(EUR='EUR', AFR='AFR'),  # populations of the LD references to use (matching GWAS order)
    ld_directory='ld_directory',                      # directory in which you executed LD.fetch
    KbWindow = 50,                                    # Kb window size of SNP-gene set assignment
    snp_list = list(EUR='rsid', AFR='rsid'),          # column names of unique SNP identifiers
    chromosome_list = list(EUR='#CHR', AFR='#CHR'),   # column names of chromosomes
    position_list = list(EUR='POS', AFR='POS'),       # column names of SNP base pair positions (hg19)
    effect_allele_list = list(EUR='ALT', AFR='ALT'),  # effect allele column names
    z_list = list(EUR='z', AFR='z'),                  # Z-statistic column is not present in either GWAS so set NULL
    verbose = TRUE)                                   # TRUE indicates progress should be printed to the console
```

This returns a list that has three entries:
1) `covid_result$MuGenT`: R `data.frame` of MuGenT testing results
2) `covid_result$MuGenT-PH`: R `data.frame` of MuGenT-PH testing results
3) `covid_result$MuGenT-Pleiotropy`: R `data.frame` of MuGenT-Pleiotropy testing results

Here is an example of what the output looks like:
```
> str(covid_result)
List of 3
 $ MuGenT           :'data.frame':	436 obs. of  8 variables:
  ..$ test     : chr [1:436] "MuGenT" "MuGenT" "MuGenT" "MuGenT" ...
  ..$ gene     : chr [1:436] "A4GALT" "ACO2" "ACR" "ADM2" ...
  ..$ chr      : num [1:436] 22 22 22 22 22 22 22 22 22 22 ...
  ..$ pval     : num [1:436] 0.0621 0.3194 0.4582 0.2383 0.0815 ...
  ..$ shape    : num [1:436] 8.71 1.65 9.47 11.08 2.98 ...
  ..$ rate     : num [1:436] 4.356 0.823 4.733 5.541 1.492 ...
  ..$ mu_h0    : num [1:436] 2 2 2 2 2 2 2 2 2 2 ...
  ..$ sigma2_h0: num [1:436] 0.459 2.429 0.423 0.361 1.34 ...
 $ MuGenT-PH        :'data.frame':	436 obs. of  8 variables:
  ..$ test     : chr [1:436] "MuGenT-PH" "MuGenT-PH" "MuGenT-PH" "MuGenT-PH" ...
  ..$ gene     : chr [1:436] "A4GALT" "ACO2" "ACR" "ADM2" ...
  ..$ chr      : num [1:436] 22 22 22 22 22 22 22 22 22 22 ...
  ..$ pval     : num [1:436] 0.432 0.942 0.534 0.624 0.553 ...
  ..$ shape    : num [1:436] 11.9 2.62 12.95 16.35 4.34 ...
  ..$ rate     : num [1:436] 0.01086 0.00681 0.04316 0.0351 0.0112 ...
  ..$ mu_h0    : int [1:436] 1096 384 300 466 388 274 592 780 266 696 ...
  ..$ sigma2_h0: num [1:436] 100920 56351 6950 13278 34655 ...
 $ MuGenT-Pleiotropy:'data.frame':	436 obs. of  5 variables:
  ..$ test                          : chr [1:436] "MuGenT-Pleiotropy" "MuGenT-Pleiotropy" "MuGenT-Pleiotropy" "MuGenT-Pleiotropy" ...
  ..$ gene                          : chr [1:436] "A4GALT" "ACO2" "ACR" "ADM2" ...
  ..$ chr                           : num [1:436] 22 22 22 22 22 22 22 22 22 22 ...
  ..$ result                        : chr [1:436] "no pleiotropy" "no pleiotropy" "no pleiotropy" "no pleiotropy" ...
  ..$ adjusted_significance_quantile: num [1:436] 14.4 13.2 13.9 14.1 13 ...
```

Please see the single gene analysis [MuGenT](https://github.com/noahlorinczcomi/gent/wiki/Single%E2%80%90gene-MuGenT), [MuGenT-PH](https://github.com/noahlorinczcomi/gent/wiki/Single%E2%80%90gene-MuGenT%E2%80%90PH), and [MuGenT-Pleiotropy](https://github.com/noahlorinczcomi/gent/wiki/Single%E2%80%90gene-MuGenT%E2%80%90Pleiotropy) pages for descriptions of the column names of each output data frame.


# TL;DR
```
# UNIX
# download GWAS summary statistics
mkdir project_folder && cd project_folder
wget https://storage.googleapis.com/covid19-hg-public/freeze_7/results/20220403/pop_spec/sumstats/COVID19_HGI_B2_ALL_afr_leave23andme_20220403.tsv.gz
wget https://storage.googleapis.com/covid19-hg-public/freeze_7/results/20220403/pop_spec/sumstats/COVID19_HGI_B2_ALL_eur_leave23andme_20220403.tsv.gz

# download pre-computed LD matrices
wget <LD MATRIX ONLINE LOCATION/gene_ld_matrices.tar.gz>
tar -xzf gene_ld_matrices_1kgv3.tar.gz

# R
library(gent)
library(dplyr)
# load full GWAS summary statistics for European (eur_gwas) and African (afr_gwas) populations
eur_gwas=data.table::fread('COVID19_HGI_B2_ALL_eur_leave23andme_20220403.tsv.gz') # European COVID GWAS
afr_gwas=data.table::fread('COVID19_HGI_B2_ALL_afr_leave23andme_20220403.tsv.gz') # African COVID GWAS
# add Z-scores
eur_gwas=eur_gwas %>% mutate(z=all_inv_var_meta_beta/all_inv_var_meta_sebeta)
afr_gwas=afr_gwas %>% mutate(z=all_inv_var_meta_beta/all_inv_var_meta_sebeta)

# Genome-wide multi-population gene-based association testing (MuGenT)
covid_result=mugent_genomewide(
    gwas_list = list(EUR=eur_gwas, AFR=afr_gwas),     # full GWAS summary statistics in each population
    ld_population_list = list(EUR='EUR', AFR='AFR'),  # populations of the LD references to use (matching GWAS order)
    KbWindow = 50,                                    # Kb window size of SNP-gene set assignment
    snp_list = list(EUR='rsid', AFR='rsid'),          # column names of unique SNP identifiers
    chromosome_list = list(EUR='#CHR', AFR='#CHR'),   # column names of chromosomes
    position_list = list(EUR='POS', AFR='POS'),       # column names of SNP base pair positions (hg19)
    effect_allele_list = list(EUR='ALT', AFR='ALT'),  # effect allele column names
    z_list = list(EUR='z', AFR='z'),                  # Z-statistic column is not present in either GWAS so set NULL
    verbose = TRUE)                                   # TRUE indicates progress should be printed to the console      
```
