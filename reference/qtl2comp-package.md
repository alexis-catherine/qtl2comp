# qtl2comp: QTL mapping of compositional traits with qtl2

Genome scans for compositional traits in multi-parent and recombinant
inbred mouse populations. Transforms, zero replacement and log-ratio
summaries come from the compcore package, which qtl2comp shares with
compQG.

## Details

The main functions:
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
runs the joint scan of all ilr coordinates and
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)
its permutation thresholds;
[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md)
and
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md)
scan single log-ratios;
[`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md)
gives founder effects as centred log-ratio effects;
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md)
and
[`summary.comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/summary.comp_vc.md)
give heritabilities;
[`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md)
gives each strain's response to a treatment;
[`find_marker_genes()`](https://alexisgarretson.com/qtl2comp/reference/find_marker_genes.md)
and
[`screen_marker_eqtl()`](https://alexisgarretson.com/qtl2comp/reference/screen_marker_eqtl.md)
check peaks in deconvolved compositions;
[`sim_comp_cross()`](https://alexisgarretson.com/qtl2comp/reference/sim_comp_cross.md)
simulates data.

Scans report `-log10 p`, not LOD, so use permutation thresholds rather
than LOD thresholds from single-trait qtl2 scans.

## Articles

- [`vignette("qtl2comp")`](https://alexisgarretson.com/qtl2comp/articles/qtl2comp.md):
  get started.

- [`vignette("joint-scans")`](https://alexisgarretson.com/qtl2comp/articles/joint-scans.md),
  [`vignette("strain-panels")`](https://alexisgarretson.com/qtl2comp/articles/strain-panels.md),
  [`vignette("gene-by-environment")`](https://alexisgarretson.com/qtl2comp/articles/gene-by-environment.md)
  and
  [`vignette("marker-screen")`](https://alexisgarretson.com/qtl2comp/articles/marker-screen.md):
  mapping.

- [`vignette("heritability")`](https://alexisgarretson.com/qtl2comp/articles/heritability.md):
  variance components.

## See also

Useful links:

- <https://alexisgarretson.com/qtl2comp/>

- <https://github.com/alexis-catherine/qtl2comp>

- Report bugs at <https://github.com/alexis-catherine/qtl2comp/issues>

## Author

**Maintainer**: Alexis Garretson <alexis.garretson@genetics.utah.edu>
([ORCID](https://orcid.org/0000-0002-7260-0131))

Authors:

- Alexis Garretson <alexis.garretson@genetics.utah.edu>
  ([ORCID](https://orcid.org/0000-0002-7260-0131))

- Aaron Quinlan ([ORCID](https://orcid.org/0000-0003-1756-0859))
  \[contributor\]
