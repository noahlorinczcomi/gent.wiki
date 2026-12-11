## Matching GWAS and LD reference dosage alleles
**All Z-statistics that you use in the `gent` R package must correspond to the same allele which allele dosages in the LD reference correspond to.** 

For example, in an LD reference set with PLINK-formatted `.bim`, `.fam`, and `.bed` files, the `A1` allele is the reference. You must therefore match your GWAS effect alleles to these reference alleles.

A pseudo example of how to do this in R is the following:
```R
library(dplyr)
bim=data.table::fread('EUR.bim') %>% select(rsid=V2, A1=V5)         # assumes standard format of .bim files
gwas=data.table::fread('data.txt.gz') %>% left_join(bim, by='rsid') # assumes gwas$rsID column exists
gwas=gwas %>% mutate(z=ifelse(effect_allele==A1, z, -z))            # assumes gwas$effect_allele column exists
```

## Downloading pre-computed LD
We pre-computed LD matrices between all SNPs within -/+50Kb of gene start and end positions. Gene start and end positions were determined using Ensembl's [Biomart tool](https://useast.ensembl.org/info/data/biomart/index.html). LD was calculated using the [1000 Genomes Phase 3 reference](https://www.internationalgenome.org/category/phase-3/) for European (EUR), African (AFR), East and South Asian (EAS and SAS), and Admixed American (AMR) populations.

You can download our pre-computed LD matrices by running the following in a UNIX environment (e.g., on an HPC) for `EUR`, `AFR`, `EAS`, `SAS`, `AMR`, or `ALL` populations. First download the script (requires Python 3), then run it like this:
```
wget https://raw.githubusercontent.com/noahlorinczcomi/gent/main/cli/src/fetch_ld.py
python3 fetch_ld.py EUR ld_matrices
python3 fetch_ld.py AFR ld_matrices
```

This will create the `ld_matrices/EUR/chr{1-22}` and `ld_matrices/AFR/chr{1-22}` directories which have this structure:
```
/EUR
 |- chr1
 |--- PNRC2.Rds
 |--- SRSF10.Rds
 |--- ...
 |- chr2
 |--- FAM110C.Rds
 |--- SH3YL1.Rds
 |--- ...
 |- ...

/AFR
 |--- chr1
 |--- PNRC2.Rds
 |--- SRSF10.Rds
 |--- ...
 |- chr2
 |--- FAM110C.Rds
 |--- SH3YL1.Rds
 |--- ...
 |- ...
```

`chr1` indicates chromosome 1, `chr2` indicates chromosome 2, and so on.

Each LD matrix (e.g., `SH3YL1.Rds`) is a `sparseMatrix` object in R.

*NOTE*: You can download LD matrices for all populations at once using `python3 fetch_ld.py ALL ld_matrices`. This will create the `ld_matrices/{EUR/AFR/EAS/SAS/AMR}/chr{1-22}` directories.

## Using pre-computed LD in the `gent` R package
We showed in the genome-wide Wiki pages for [GenT](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-GenT), [MuGenT](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-MuGenT-&--post%E2%80%90hoc-tests), and [xGenT](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-xGenT) that the genome-wide functions `gent_genomewide()`, `mugent_genomewide()`, and `xgent_genomewide()` accept the `ld_directory` argument. This is where you provide the directory in which LD matrices get stored by `fetch_ld.py`, i.e., the second argument to `fetch_ld.py`.

An here is a fuller example:
```
# HPC
wget https://raw.githubusercontent.com/noahlorinczcomi/gent/main/cli/src/fetch_ld.py
python3 fetch_ld.py EUR ld_matrices
```
```R
# R
library(gent)
library(dplyr)
ad_gwas=data.table::fread('Kunkle_etal_Stage1_results.txt') # Alzheimer's disease GWAS
ad_result=gent_genomewide(
    gwas=ad_gwas,                  # full GWAS summary statistics
    ld_population='EUR',           # population of the LD reference to use. must match your GWAS population
    ld_directory='ld_matrices',    # directory in which LD matrices were saved (second argument to fetch_ld.py)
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

## Computing your own LD
We will show you how we compute an LD matrix for a single gene using PLINK v1.9 and our HPC. Most HPCs operate similarly to how this one is shown to.

On the HPC, run (if you have to):
```
module load plink/1.90
```

Now in R on the HPC, run:
```R
# this R function using PLINK in the background
get_ld=function(rsids, ld_reference, writeable_directory=getwd()) {
  setwd(writeable_directory)
  write.table(rsids, 'temp.txt', row.names=FALSE, quote=FALSE, col.names=FALSE)
  cmd=paste0('plink --bfile ',ld_reference,' --extract temp.txt --r square --out temp')
  oo=system(cmd, intern=TRUE)
  oo=system('rm temp.txt', intern=TRUE)
  ld=as.matrix(fread('temp.ld'))
  rownames(ld)=colnames(ld)=rsids
  return(ld)
}

# load AD GWAS (has columns MarkerName, Chromosome, Position, Effect_allele, Beta, SE)
library(dplyr)
ad_gwas=data.table::fread('Kunkle_etal_Stage1_results.txt') # Alzheimer's disease GWAS

# load .bim file from LD reference
ld_reference='~/reference_panels/1kg.v3/EUR.bim'
bimfile=data.table::fread(paste0(ld_reference,'.bim')) %>% select(Chromosome=V1, MarkerName=V2, A1=V5)

# 1) subset to SYK locus (-/+50 Kb window; Ensembl, hg19)
# 2) harmonize dosage alleles in GWAS and .bim file
# 3) sort SNPs by base pair position
ad_syk=ad_gwas %>%
    filter(Chromosome==9, data.table::between(Position, 93514069, 93710831)) %>%
    # this will subset the AD GWAS to just SNPs in the LD reference, which is a necessary step.
    inner_join(bimfile %>% filter(Chromosome==9) %>% select(-Chromosome), by='MarkerName') %>%
    mutate(z=ifelse(Effect_allele==A1, Beta/SE, -Beta/SE)) %>%
    # PLINK v1.9 will return LD for SNPs in base pair position-ascending order, so be sure to sort by position first here
    arrange(Position)

# extract LD for these SNPs
syk_ld=get_ld(ad_syk$MarkerName, ld_reference)

# showing LD for the first 5 SNP pairs
syk_ld[1:5,1:5]

           rs12380216 rs34993748 rs10993665 rs10993666 rs1172936
rs12380216  1.0000000 -0.0843862  1.0000000  0.9966760 -0.362013
rs34993748 -0.0843862  1.0000000 -0.0843862 -0.0856935  0.372188
rs10993665  1.0000000 -0.0843862  1.0000000  0.9966760 -0.362013
rs10993666  0.9966760 -0.0856935  0.9966760  1.0000000 -0.359707
rs1172936  -0.3620130  0.3721880 -0.3620130 -0.3597070  1.000000
```

You can see from this code that it can be implemented within a `for()` loop in R after `ad_gwas`, `bimfile`, and `ld_reference` are defined and the GWAS (`ad_gwas`) and .bim files (`bimfile`) are allele-harmonized. We followed these steps to pre-compute LD matrices which can be downloaded using the `fetch_ld.py` utility [here](https://raw.githubusercontent.com/noahlorinczcomi/gent/main/cli/src/fetch_ld.py).

Example algorithm that computes LD matrices for a large set of genes:
1) Load GWAS summary statistics (name `gwas_data`)
2) Load .bim file from the LD reference panel (name `bimfile`)
3) Subset `gwas_data` to just SNPs in `bimfile`
4) Ensure effect alleles in `gwas_data` match dosage alleles in `bimfile`
6) Load dataset of gene positions (e.g., run `data(EnsemblHg19GenePos)` after loading the `gent` R package)
7) For each gene ...
  a) Compute LD matrix using `get_ld()` defined above
  b) Perform gene-based association testing (e.g., `gent()`)
  c) Save results
8) End

Note that looping over genes directly may not be the most computationally efficient for your analysis. You may want to loop over chromosomes first, then over genes within each chromosome. Speedups come from having to extract data from smaller chromosome-specific data sets instead of larger genome-wide data sets.