# Screen composition QTL for marker-gene eQTL

Flags each composition QTL peak at which a marker gene of one of the
cell types in the composition has an eQTL nearby. A flag means the peak
could come from the marker gene's expression rather than from cell-type
composition. Flags are split into cis (the gene lies within `cis_window`
of its own eQTL) and trans; trans flags matter as much, since a marker
gene anywhere in the genome can carry the signal.

## Usage

``` r
screen_marker_eqtl(
  peaks,
  eqtl,
  markers,
  gene_pos = NULL,
  types = names(markers),
  window = 5,
  cis_window = 10,
  min_lod = 0
)
```

## Arguments

- peaks:

  Composition QTL peaks: a data frame with columns `chr` and `pos`, such
  as
  [`qtl2::find_peaks()`](https://rdrr.io/pkg/qtl2/man/find_peaks.html)
  on
  [`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
  output.

- eqtl:

  Expression QTL peaks: a data frame with columns `gene`, `chr`, `pos`
  and `lod`. The output of
  [`qtl2::find_peaks()`](https://rdrr.io/pkg/qtl2/man/find_peaks.html)
  works after renaming `lodcolumn` to `gene`.

- markers:

  Marker genes by cell type, from
  [`find_marker_genes()`](https://alexisgarretson.com/qtl2comp/reference/find_marker_genes.md).

- gene_pos:

  Gene positions: a data frame with columns `gene`, `chr` and `pos`, in
  the same units as the map. Optional; without it, flags are not split
  into cis and trans.

- types:

  Cell types whose markers to screen. Defaults to all types in
  `markers`; for a scan of a subcomposition, give its parts.

- window:

  Distance from the composition QTL within which an eQTL counts, in map
  units (Mb or cM).

- cis_window:

  Distance between a gene and its eQTL within which the eQTL counts as
  cis.

- min_lod:

  Minimum eQTL LOD.

## Value

`peaks` with columns `n_marker_eqtl_cis`, `n_marker_eqtl_trans`,
`marker_eqtl_cis`, `marker_eqtl_trans` (genes, their cell type and eQTL
LOD, such as `"Acta2 (Mural; LOD 9.1)"`) and `flagged`.

## Details

The eQTL peaks are usually from
[`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html) on the
expression of the marker genes and
[`qtl2::find_peaks()`](https://rdrr.io/pkg/qtl2/man/find_peaks.html),
with a LOD threshold suited to the population (the CC DO project used 8
in DO and CC and 6 in BXD).

## See also

Other marker screen:
[`find_marker_genes()`](https://alexisgarretson.com/qtl2comp/reference/find_marker_genes.md)

## Examples

``` r
peaks <- data.frame(chr = c("2", "11"), pos = c(114, 70))
eqtl <- data.frame(gene = c("Acta2", "Myh6", "Pecam1"),
                   chr = c("2", "14", "11"), pos = c(113.5, 55, 90),
                   lod = c(9.1, 12, 7))
gene_pos <- data.frame(gene = c("Acta2", "Myh6", "Pecam1"),
                       chr = c("19", "14", "11"), pos = c(34, 55, 106))
markers <- list(CM = "Myh6", Mural = "Acta2", Endo = "Pecam1")
screen_marker_eqtl(peaks, eqtl, markers, gene_pos)
#>   chr pos n_marker_eqtl_cis n_marker_eqtl_trans marker_eqtl_cis
#> 1   2 114                 0                   1                
#> 2  11  70                 0                   0                
#>        marker_eqtl_trans flagged
#> 1 Acta2 (Mural; LOD 9.1)    TRUE
#> 2                          FALSE
```
