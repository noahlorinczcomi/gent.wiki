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
library(gent)
library(dplyr)
setwd('data')
eur_gwas=data.table::fread('HOSPITALIZED_vs_POPULATION_EUR.tsv.gz') # European COVID GWAS
afr_gwas=data.table::fread('HOSPITALIZED_vs_POPULATION_AFR.tsv.gz') # African COVID GWAS

# Genome-wide multi-population gene-based association testing (MuGenT)
covid_result=mugent_genomewide(
    gwas = list(EUR=eur_gwas, AFR=afr_gwas),                                  # full GWAS summary statistics in each population
    KbWindow = 50,                                                            # Kb window size of SNP-gene set assignment
    ld_population = list(EUR='EUR', AFR='AFR'),                               # population of the LD references to use (matching GWAS order)
    snp = list(EUR='rsid', AFR='rsid'),                                       # column names of unique SNP identifiers
    chromosome = list(EUR='#CHR', AFR='#CHR'),                                # column names of chromosomes
    position = list(EUR='POS', AFR='POS'),                                    # column names of SNP base pair positions (hg19)
    effect_allele = list(EUR='ALT', AFR='ALT'),                               # effect allele column names
    z = NULL,                                                                 # Z-statistic column is not present in either GWAS so set NULL
    beta = list(EUR='all_inv_var_meta_beta', AFR='all_inv_var_meta_beta'),    # column names of estimated effect SNP sizes
    se = list(EUR='all_inv_var_meta_sebeta', AFR='all_inv_var_meta_sebeta'),  # column names of standard errors
    verbose = TRUE)                                                           # TRUE indicates that progress should be printed to the console
```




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
eur_gwas=data.table::fread('COVID19_HGI_B2_ALL_eur_leave23andme_20220403.tsv.gz') # European COVID GWAS
afr_gwas=data.table::fread('COVID19_HGI_B2_ALL_afr_leave23andme_20220403.tsv.gz') # African COVID GWAS

# Genome-wide multi-population gene-based association testing (MuGenT)
covid_result=mugent_genomewide(
    gwas = list(EUR=eur_gwas, AFR=afr_gwas),                                  # full GWAS summary statistics in each population
    KbWindow = 50,                                                            # Kb window size of SNP-gene set assignment
    ld_population = list(EUR='EUR', AFR='AFR'),                               # population of the LD references to use (matching GWAS order)
    snp = list(EUR='rsid', AFR='rsid'),                                       # column names of unique SNP identifiers
    chromosome = list(EUR='#CHR', AFR='#CHR'),                                # column names of chromosomes
    position = list(EUR='POS', AFR='POS'),                                    # column names of SNP base pair positions (hg19)
    effect_allele = list(EUR='ALT', AFR='ALT'),                               # effect allele column names
    z = NULL,                                                                 # Z-statistic column is not present in either GWAS so set NULL
    beta = list(EUR='all_inv_var_meta_beta', AFR='all_inv_var_meta_beta'),    # column names of estimated effect SNP sizes
    se = list(EUR='all_inv_var_meta_sebeta', AFR='all_inv_var_meta_sebeta'),  # column names of standard errors
    verbose = TRUE)                
```
