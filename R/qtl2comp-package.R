#' qtl2comp: QTL mapping of compositional traits with qtl2
#'
#' Genome scans for compositional traits in multi-parent and recombinant
#' inbred mouse populations. Transforms, zero replacement and log-ratio
#' summaries come from the compcore package, which qtl2comp shares with
#' compQG.
#'
#' The main functions: [scan1comp()] runs the joint scan of all ilr
#' coordinates and [scan1comp_perm()] its permutation thresholds;
#' [scan1comp_lr()] and [scan1comp_lr_perm()] scan single log-ratios;
#' [scan1comp_coef()] gives founder effects as centred log-ratio effects;
#' [est_comp_vc()] and [summary.comp_vc()] give heritabilities;
#' [comp_strain_response()] gives each strain's response to a treatment;
#' [find_marker_genes()] and [screen_marker_eqtl()] check peaks in
#' deconvolved compositions; [sim_comp_cross()] simulates data.
#'
#' Scans report `-log10 p`, not LOD, so use permutation thresholds rather
#' than LOD thresholds from single-trait qtl2 scans.
#'
#' @section Articles:
#' * `vignette("qtl2comp")`: get started.
#' * `vignette("joint-scans")`, `vignette("strain-panels")`,
#'   `vignette("gene-by-environment")` and `vignette("marker-screen")`:
#'   mapping.
#' * `vignette("heritability")`: variance components.
#'
#' @keywords internal
"_PACKAGE"
