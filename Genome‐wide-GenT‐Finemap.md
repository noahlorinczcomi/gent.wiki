We describe how gene-based test statistics can be fine-mapped in a large locus to identify putative driver/'causal' genes. 

This analysis uses the `gent_finemap_genomewide()` function. It works by internally following these steps:
1) Input the entire set of genome-wide GenT or xGenT results
2) Define distinct loci in which a gene-level association is observed
3) Perform fine-mapping in each locus
4) Return gene-level posterior probabilities of inclusion in a credible ('statistically causal') set (PIPs)

Fine-mapping is performed using the Sum of Single Effects (SuSiE) [R package](https://github.com/stephenslab/susieR). The input correlation matrix is loaded internally after the user specifies the ancestral population in which the GWAS was performed.

Let `gent_results` represent the genome-wide results obtained after running, for example, the genome-wide GenT analysis on the [Genome-wide GenT Wiki page](https://github.com/noahlorinczcomi/gent/wiki/Genome%E2%80%90wide-GenT).

Therefore, the input data should looks this:
```

```

