[**TL;DR**](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-MuGenT#tldr)

On this page, we walk through an example of genome-wide gene-based association testing using MuGenT in two populations.
* **MuGenT** tests the alternative hypothesis that at least one SNP in a gene-specific set is associated with a phenotype in at least one population.
* **MuGenT-PH** tests the alternative hypothesis that at least one SNP in a gene-specific set has an effect on a phenotype which differs in magnitude in another population.
* **MuGenT-Pleio** tests the alternative hypothesis that at least one SNP in a gene-specific set is associated with a phenotype in multiple populations simultaneously.

The `mugent_genomwide()` function will automatically perform MuGenT, MuGenT-PH, and MuGenT-Pleiotropy. See the [MuGenT](https://github.com/noahlorinczcomi/gent/wiki/Single%E2%80%90gene-MuGenT), [MuGenT-PH](https://github.com/noahlorinczcomi/gent/wiki/Single%E2%80%90gene-MuGenT%E2%80%90PH), and [MuGenT-Pleio](https://github.com/noahlorinczcomi/gent/wiki/Single%E2%80%90gene-MuGenT%E2%80%90Pleiotropy) pages for single-gene analysis examples.

# Data
## Download GWAS summary statistics
We will use the hospitalized COVID vs population control GWAS performed in European (EUR) and African (AFR) populations separately. Download the data like this:
```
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

## Pre-computed LD matrices
We need estimates of the LD between SNPs in gene-specific sets. We pre-computed LD matrices for approximately 18,000 genes using the [1000 Genomes Phase 3 reference panels](https://www.internationalgenome.org/category/phase-3/) for EUR, AFR, EAS, SAS, and AMR populations. SNPs within -/+50Kb windows around the [Ensembl](https://useast.ensembl.org/biomart/martview) hg19 gene start/end positions were assigned to gene-specific sets.

We recommend using our pre-computed LD matrices. To download ours, first download the `fetch_ld.py` utility (requires Python 3):
```
wget https://raw.githubusercontent.com/noahlorinczcomi/gent/main/cli/src/fetch_ld.py
```
Next, download LD matrices for `EUR`, `AFR`, `EAS`, `SAS`, `AMR`, or `ALL` populations in the `ld_matrices` directory like this:
```
python3 fetch_ld.py AFR ld_matrices
python3 fetch_ld.py EUR ld_matrices
```
In your current working directory, you will then see:
```
ld_matrices/AFR/chr<1-22>
ld_matrices/EUR/chr<1-22>
```
When running `gent`, you simply have to provide the relative path to the `ld_matrices/` directory and indicate the populations as any combination of `EUR`, `AFR`, `EAS`, `SAS`, or `AMR` (see the [MuGenT Analysis](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-MuGenT-%26--post%E2%80%90hoc-tests/_edit#mugent-analysis) section).

*NOTES* 
- Running `python3 fetch_ld.py ALL ld_matrices` will download LD matrices for all genes for EUR, AFR, EAS, SAS, and AMR populations.
-  If you want to calculate and use your own LD matrices, see our [Computing your own LD](https://github.com/noahlorinczcomi/gent/wiki/Using-the-LD-Matrix#computing-your-own-ld) page.

# MuGenT Analysis
We can now apply gene-based association testing genome-wide. Unlike GenT, MuGenT requires specifying multiple GWAS summary statistics and multiple LD reference populations. (Note that this function can also be used for a multi-trait analysis in a single population, though we don't discuss that here).
```R
library(gent)
library(dplyr)
library(ggplot2)

# load full GWAS summary statistics for European (eur_gwas) and African (afr_gwas) populations
eur_gwas=data.table::fread('HOSPITALIZED_vs_POPULATION_EUR.tsv.gz') # European COVID GWAS
afr_gwas=data.table::fread('HOSPITALIZED_vs_POPULATION_AFR.tsv.gz') # African COVID GWAS

# add Z-scores
eur_gwas=eur_gwas %>% mutate(z=all_inv_var_meta_beta/all_inv_var_meta_sebeta)
afr_gwas=afr_gwas %>% mutate(z=all_inv_var_meta_beta/all_inv_var_meta_sebeta)

# Genome-wide multi-population gene-based association testing (MuGenT)
covid_result=mugent_genomewide(
    gwas_list = list(EUR=eur_gwas, AFR=afr_gwas),     # full GWAS summary statistics in each population
    ld_population_list = list(EUR='EUR', AFR='AFR'),  # populations of the LD references to use (matching GWAS order)
    ld_directory = 'ld_matrices',                     # directory in which all LD matrices were saved (second argument to fetch_ld.py)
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
```R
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

# Plotting
You can also plot summaries of the MuGenT test results like this:
```R
gent_manhattan(covid_result$MuGenT)
gent_qq(covid_result$MuGenT) + ggtitle('QQ plot of COVID-19 MuGenT (EUR and AFR)')
```

# TL;DR
```
# UNIX
# download GWAS summary statistics
mkdir project_folder && cd project_folder
wget https://storage.googleapis.com/covid19-hg-public/freeze_7/results/20220403/pop_spec/sumstats/COVID19_HGI_B2_ALL_afr_leave23andme_20220403.tsv.gz
wget https://storage.googleapis.com/covid19-hg-public/freeze_7/results/20220403/pop_spec/sumstats/COVID19_HGI_B2_ALL_eur_leave23andme_20220403.tsv.gz

# download pre-computed LD matrices
wget https://raw.githubusercontent.com/noahlorinczcomi/gent/main/cli/src/fetch_ld.py
python3 fetch_ld.py AFR ld_matrices
python3 fetch_ld.py EUR ld_matrices
```
```R
# R
library(gent)
library(dplyr)
library(ggplot2)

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
    ld_directory = 'ld_matrices',                     # directory in which all LD matrices were saved (second argument to fetch_ld.py)
    KbWindow = 50,                                    # Kb window size of SNP-gene set assignment
    snp_list = list(EUR='rsid', AFR='rsid'),          # column names of unique SNP identifiers
    chromosome_list = list(EUR='#CHR', AFR='#CHR'),   # column names of chromosomes
    position_list = list(EUR='POS', AFR='POS'),       # column names of SNP base pair positions (hg19)
    effect_allele_list = list(EUR='ALT', AFR='ALT'),  # effect allele column names
    z_list = list(EUR='z', AFR='z'),                  # Z-statistic column is not present in either GWAS so set NULL
    verbose = TRUE)                                   # TRUE indicates progress should be printed to the console 

# Plot summaries
gent_manhattan(covid_result)
gent_qq(covid_result) + ggtitle('QQ plot of COVID-19 MuGenT (EUR and AFR)')
```
