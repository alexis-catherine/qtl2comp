# Marker-gene screen

Cell-type proportions estimated by deconvolution are read off each
type’s marker genes. A strong eQTL of a marker gene can then look like a
composition QTL at the same place. In the CC DO project, three loci came
from this (Acta2, Magi2 and Gsn). Acta2 is a smooth-muscle marker on
chromosome 19 with a trans eQTL on chromosome 2. A screen that checks
only cis eQTL would have missed it.

``` r

library(qtl2comp)
```

## Marker genes

Start from the gene-by-type signature behind the deconvolution, such as
the mean normalised expression of each gene in each cell type of the
single-cell reference.
[`find_marker_genes()`](https://alexisgarretson.com/qtl2comp/reference/find_marker_genes.md)
keeps the genes most specific to each type. A gene must be at least
twice as high in the type as the mean of the others (`min_lfc = 1`), so
genes expressed alike everywhere, such as Actb here, are never markers,
and a type can get fewer than `n_top` genes.

``` r

signature <- rbind(
  Myh6   = c(CM = 60, Fib = 0.2, Endo = 0.3, Mural = 0.4),
  Tnnt2  = c(35, 0.5, 0.4, 1.0),
  Col1a1 = c(1.0, 90, 0.8, 6),
  Dcn    = c(0.5, 40, 0.3, 2),
  Pecam1 = c(0.4, 0.3, 45, 0.6),
  Cdh5   = c(0.2, 0.2, 30, 0.3),
  Acta2  = c(3, 5, 1, 120),
  Myh11  = c(0.3, 0.4, 0.2, 50),
  Actb   = c(30, 30, 30, 30))
markers <- find_marker_genes(signature, n_top = 2)
markers
#> $CM
#> [1] "Myh6"  "Tnnt2"
#> 
#> $Fib
#> [1] "Dcn"    "Col1a1"
#> 
#> $Endo
#> [1] "Cdh5"   "Pecam1"
#> 
#> $Mural
#> [1] "Myh11" "Acta2"
```

Here two markers per type keep the example small; the default is 100. A
deconvolution method may use far more genes than that (BayesPrism can
use the whole reference), and a gene outside the top 100 with a strong
eQTL can still move an estimated proportion. For a wider screen, keep
every gene above a minimum specificity with `n_top = Inf` and a higher
`min_lfc`:

``` r

find_marker_genes(signature, n_top = Inf, min_lfc = 2)
#> $CM
#> [1] "Myh6"  "Tnnt2"
#> 
#> $Fib
#> [1] "Dcn"    "Col1a1"
#> 
#> $Endo
#> [1] "Cdh5"   "Pecam1"
#> 
#> $Mural
#> [1] "Myh11" "Acta2"
```

## Expression QTL of the markers

Scan the expression of the marker genes with qtl2 and keep the peaks
above a LOD threshold suited to the population. The CC DO project used 8
in DO and CC and 6 in BXD.

``` r

genes <- unique(unlist(markers))
eqtl_scan <- qtl2::scan1(genoprobs, expr[, genes], kinship)
eqtl <- qtl2::find_peaks(eqtl_scan, map, threshold = 6)
names(eqtl)[names(eqtl) == "lodcolumn"] <- "gene"
```

Here are made-up peaks with the same columns.

``` r

eqtl <- data.frame(gene = c("Acta2", "Myh6", "Pecam1"),
                   chr = c("2", "14", "11"),
                   pos = c(113.6, 55.1, 105.8),
                   lod = c(9.1, 12.3, 7.4))
gene_pos <- data.frame(gene = c("Acta2", "Myh6", "Pecam1"),
                       chr = c("19", "14", "11"),
                       pos = c(34.2, 55.0, 106.3))
```

## Screen

Give the composition QTL peaks, for example from
[`qtl2::find_peaks()`](https://rdrr.io/pkg/qtl2/man/find_peaks.html) on
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
output. Only `chr` and `pos` are used. The `lod` column that
`find_peaks()` adds holds `-log10 p` for
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
output, whereas the eQTL peaks below are true LOD scores from
[`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html), so the two
thresholds are on different scales. An eQTL within `window` of a peak
flags it. Flags are cis when the gene lies near its own eQTL, and trans
otherwise.

``` r

peaks <- data.frame(chr = c("2", "11", "7"), pos = c(114.0, 70.2, 30.5),
                    lod = c(7.2, 6.1, 5.8))
screen_marker_eqtl(peaks, eqtl, markers, gene_pos)
#>   chr   pos lod n_marker_eqtl_cis n_marker_eqtl_trans marker_eqtl_cis
#> 1   2 114.0 7.2                 0                   1                
#> 2  11  70.2 6.1                 0                   0                
#> 3   7  30.5 5.8                 0                   0                
#>        marker_eqtl_trans flagged
#> 1 Acta2 (Mural; LOD 9.1)    TRUE
#> 2                          FALSE
#> 3                          FALSE
```

The chromosome 2 peak is flagged by a trans eQTL of Acta2. Before
calling it a composition QTL, deconvolve again without the flagged
markers and check that the peak stays.
