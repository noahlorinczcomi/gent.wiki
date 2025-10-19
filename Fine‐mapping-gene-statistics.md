[**TL;DR**](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-GenT%E2%80%90Finemap/_edit#tldr)

We describe how gene-based test statistics can be fine-mapped in a large locus to identify putative driver/'causal' genes. 

This can either be done [genome-wide](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-GenT%E2%80%90Finemap/_edit#finding-test-loci) or for a [set of specific genes](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-GenT%E2%80%90Finemap/_edit#using-pre-defined-loci) you want to test. In either case, it is helpful to first have performed genome-wide testing with either `gent_genomewide()`, `mugent_genomewide()`, or `xgent_genomewide()`, and so we assume here that you have done that.

This analysis uses the `gent_finemap()` function. It works by internally following these steps:
1) Input the entire set of genome-wide GenT or xGenT results
2) Define distinct loci in which a gene-level association is observed
3) Perform fine-mapping in each locus
4) Return gene-level posterior probabilities of inclusion in a credible ('statistically causal') set (PIPs)

Fine-mapping is performed using the Sum of Single Effects (SuSiE) [R package](https://github.com/stephenslab/susieR). The input correlation matrix is loaded internally after the user specifies the ancestral population in which the GWAS was performed.

## Input data
### Genome-wide gene-based test statistics
Let `gent_results` represent the genome-wide results obtained after running, for example, the genome-wide GenT analysis on the [Genome-wide GenT Wiki page](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-GenT).

Therefore, the input data should looks this:
```R
str(gent_results)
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

### Matrix of correlations between gene-based test statistics
Fine-mapping procedures perform variable selection using a matrix of covariances between observations. When observations are gene-based association test statistics from different genes, we need the matrix of covariances between those test statistics. [Lorincz-Comi et al. (2025) ](https://dx.doi.org/10.2139/ssrn.5080346)showed that the correlation between gene-based test statistics is proportional to the LD shared by SNPs in each gene-specific set. 

We provide this matrix of correlations for approximately 18,000 genes for European (EUR), African (AFR), East and South Asian (EAS and SAS), and Admixed American (AMR) populations from the [1000 Genomes Phase 3 reference panel](https://www.internationalgenome.org/category/phase-3/). SNPs within -/+50Kb windows around the [Ensembl](https://useast.ensembl.org/biomart/martview) hg19 gene start/end positions were assigned to gene-specific sets. 

This matrix was calculated using the method defined in the [GenT preprint](https://dx.doi.org/10.2139/ssrn.5080346) and [BPACT preprint](https://doi.org/10.1101/2025.03.17.25324106).

`gent_finemap()` internally loads this correlation matrix automatically, but you can also load them yourself like this:
```R
data(EURGenTStatLD) # European population
data(AFRGenTStatLD) # African population
data(EASGenTStatLD) # East Asian population
data(SASGenTStatLD) # South Asian population
data(AMRGenTStatLD) # Admixed American population
```

## Performing Fine-mapping
Fine-mapping is only performed in certain loci. You can either [(a)](https://github.com/noahlorinczcomi/gent/wiki/Fine%E2%80%90mapping-gene-statistics/_edit#using-pre-defined-loci) define the genes which you want to index these loci, or [(b)](https://github.com/noahlorinczcomi/gent/wiki/Fine%E2%80%90mapping-gene-statistics/_edit#finding-test-loci) define loci in a data-driven way.

### Using pre-defined loci
Here is an example showing how you can perform fine-mapping around the *CR1* and *MYCL* genes:
```R
finemapping_results=gent_finemap(
    gent_results=gent_results,      # output of gent_genomewide(), mugent_genomewide()$MuGenT, or xgent_genomewide()
    ld_population='EUR',            # LD population, one of 'EUR', 'AFR', 'EAS', 'SAS', or 'AMR
    gwas_n=50000,                   # GWAS sample size
    index_genes=c('CR1','MYCL'),    # genes defining loci in which gene-level fine-mapping will be performed
    window_kb_width=2000,           # size of locus windows (kilobases) in which gene-level fine-mapping will be performed
    verbose=TRUE)                   # if TRUE, messages will be printed to the console
```

### Finding test loci from the data
Here is an example showing how you can perform fine-mapping by first identifying significant loci from the data:
```R
finemapping_results=gent_finemap(
    gent_results=gent_results,      # output of gent_genomewide(), mugent_genomewide()$MuGenT, or xgent_genomewide()
    ld_population='EUR',            # LD population, one of 'EUR', 'AFR', 'EAS', 'SAS', or 'AMR
    gwas_n=50000,                   # GWAS sample size
    index_genes=NULL,               # if NULL, will find loci automatically for fine-mapping
    clump_p=0.05/12727,             # clumping P-value threshold for significance. Only loci with P<this threshold may be fine-mapped
    clump_r2=0.01,                  # genes whose squared correlation is below this threshold are considered statistically independent
    window_kb_width=2000,           # size of locus windows (kilobases) in which gene-level fine-mapping will be performed
    verbose=TRUE)                   # if TRUE, messages will be printed to the console
```

These loci are centered around the gene with the smallest gene-based association test P-value. These genes are identified using the internal 'gene_clump()' function, which is analogous to the PLINK `--clump` procedure (see [PLINK clumping](https://zzz.bwh.harvard.edu/plink/clump.shtml)).

## Output
The output looks like this:
```R
str(finemapping_results)
tibble [49 × 9] (S3: tbl_df/tbl/data.frame)
 $ gene            : chr [1:49] "C1orf116" "C4BPA" "C4BPB" "CD34" ...
 $ locus_index_gene: chr [1:49] "CR1" "CR1" "CR1" "CR1" ...
 $ chr             : num [1:49] 1 1 1 1 1 1 1 1 1 1 ...
 $ gene_start      : num [1:49] 2.07e+08 2.07e+08 2.07e+08 2.08e+08 2.08e+08 ...
 $ finemapping_pip : num [1:49] 2.44e-05 1.40e-05 1.52e-05 3.58e-05 1.00 ...
 $ finemapping_CS  : int [1:49] NA NA NA NA 5 NA 1 5 4 NA ...
```
The meaning of the output is this
* `gene`: Gene symbol
* `locus_index_gene`: This gene is at the center of the fine-mapped locus and was either the most significant gene or was set by you
* `chr`: Chromosome location
* `gene_start`: Start position of gene using Ensembl hg19
* `finemapping_pip`: SuSiE posterior inclusion probability (PIP)
* `finemapping_CS`: SuSiE credible set (NA if not in any credible set; set numbering is arbitrary)

## TL;DR
```R
# assumes gent_results is the output of gent_genomewide(), mugent_genomewide(), or xgent_genomewide()
finemapping_results=gent_finemap(
    gent_results=gent_results,      # output of gent_genomewide(), mugent_genomewide()$MuGenT, or xgent_genomewide()
    ld_population='EUR',            # LD population, one of 'EUR', 'AFR', 'EAS', 'SAS', or 'AMR
    gwas_n=50000,                   # GWAS sample size
    index_genes=NULL,               # if NULL, will find loci automatically for fine-mapping
    clump_p=0.05/12727,             # clumping P-value threshold for significance. Only loci with P<this threshold may be fine-mapped
    clump_r2=0.01,                  # genes whose squared correlation is below this threshold are considered statistically independent
    window_kb_width=2000,           # size of locus windows (kilobases) in which gene-level fine-mapping will be performed
    verbose=TRUE)                   # if TRUE, messages will be printed to the console
```


