# Marker-gene eQTL screen for compositions estimated by deconvolution.
#
# A deconvolved proportion is read off its cell type's marker genes, so a
# strong eQTL of a marker gene can look like a composition QTL at the same
# place, wherever the marker gene itself sits. The CC DO project found
# three such false loci (Acta2, Magi2, Gsn), one of them a trans eQTL.

#' Marker genes of each cell type
#'
#' Picks the genes most specific to each cell type from a gene-by-type
#' signature, such as the mean expression of each gene in each cell type of
#' a single-cell reference used for deconvolution. A gene's specificity for
#' type `t` is `log2((x_t + pseudo) / (mean of the other types + pseudo))`,
#' among genes with `x_t` above `min_expr` and specificity of at least
#' `min_lfc`. Genes expressed alike in every type, such as housekeeping
#' genes, are never markers, so a type can get fewer than `n_top` genes.
#'
#' The top 100 genes per type are a convenient screen, but a deconvolution
#' method does not read only those: BayesPrism, for example, can use every
#' gene in its reference, so a gene outside the top 100 with a strong eQTL
#' can still move an estimated proportion. For a wider screen, use
#' `n_top = Inf`, which keeps every gene that passes `min_expr` and
#' `min_lfc`, and raise `min_lfc` (to 2, say) to set the minimum
#' specificity a gene needs to count.
#'
#' @param signature Numeric matrix with genes as rows (named) and cell types
#'   as columns (named), on a normalised scale such as counts per 10,000.
#' @param n_top Number of marker genes to keep per cell type; `Inf` keeps
#'   every gene that passes `min_expr` and `min_lfc`.
#' @param min_expr Minimum expression in the cell type itself.
#' @param pseudo Pseudocount added before taking the ratio.
#' @param min_lfc Minimum specificity (log2 fold change over the mean of
#'   the other types). The default, 1, keeps genes at least twice as high
#'   in the type as elsewhere.
#' @return A named list with one character vector of genes per cell type,
#'   most specific first.
#' @family marker screen
#' @export
#' @examples
#' signature <- rbind(Myh6 = c(CM = 50, Fib = 0.1, Endo = 0.2),
#'                    Col1a1 = c(1, 80, 0.5),
#'                    Pecam1 = c(0.3, 0.2, 40),
#'                    Actb = c(30, 30, 30))
#' find_marker_genes(signature, n_top = 2)
find_marker_genes <- function(signature, n_top = 100, min_expr = 0.5,
                              pseudo = 0.01, min_lfc = 1) {
  signature <- check_signature(signature)
  types <- colnames(signature)
  out <- list()
  for (type in types) {
    own <- signature[, type]
    others <- rowMeans(signature[, types != type, drop = FALSE])
    lfc <- log2((own + pseudo) / (others + pseudo))
    lfc <- lfc[own > min_expr & lfc >= min_lfc]
    out[[type]] <- utils::head(names(sort(lfc, decreasing = TRUE)), n_top)
  }
  out
}

#' Screen composition QTL for marker-gene eQTL
#'
#' Flags each composition QTL peak at which a marker gene of one of the
#' cell types in the composition has an eQTL nearby. A flag means the peak
#' could come from the marker gene's expression rather than from cell-type
#' composition. Flags are split into cis (the gene lies within
#' `cis_window` of its own eQTL) and trans; trans flags matter as much,
#' since a marker gene anywhere in the genome can carry the signal.
#'
#' The eQTL peaks are usually from [qtl2::scan1()] on the expression of the
#' marker genes and [qtl2::find_peaks()], with a LOD threshold suited to the
#' population (the CC DO project used 8 in DO and CC and 6 in BXD).
#'
#' @param peaks Composition QTL peaks: a data frame with columns `chr` and
#'   `pos`, such as [qtl2::find_peaks()] on [scan1comp()] output.
#' @param eqtl Expression QTL peaks: a data frame with columns `gene`,
#'   `chr`, `pos` and `lod`. The output of [qtl2::find_peaks()] works after
#'   renaming `lodcolumn` to `gene`.
#' @param markers Marker genes by cell type, from [find_marker_genes()].
#' @param gene_pos Gene positions: a data frame with columns `gene`, `chr`
#'   and `pos`, in the same units as the map. Optional; without it, flags
#'   are not split into cis and trans.
#' @param types Cell types whose markers to screen. Defaults to all types
#'   in `markers`; for a scan of a subcomposition, give its parts.
#' @param window Distance from the composition QTL within which an eQTL
#'   counts, in map units (Mb or cM).
#' @param cis_window Distance between a gene and its eQTL within which the
#'   eQTL counts as cis.
#' @param min_lod Minimum eQTL LOD.
#' @return `peaks` with columns `n_marker_eqtl_cis`, `n_marker_eqtl_trans`,
#'   `marker_eqtl_cis`, `marker_eqtl_trans` (genes, their cell type and
#'   eQTL LOD, such as `"Acta2 (Mural; LOD 9.1)"`) and `flagged`.
#' @family marker screen
#' @export
#' @examples
#' peaks <- data.frame(chr = c("2", "11"), pos = c(114, 70))
#' eqtl <- data.frame(gene = c("Acta2", "Myh6", "Pecam1"),
#'                    chr = c("2", "14", "11"), pos = c(113.5, 55, 90),
#'                    lod = c(9.1, 12, 7))
#' gene_pos <- data.frame(gene = c("Acta2", "Myh6", "Pecam1"),
#'                        chr = c("19", "14", "11"), pos = c(34, 55, 106))
#' markers <- list(CM = "Myh6", Mural = "Acta2", Endo = "Pecam1")
#' screen_marker_eqtl(peaks, eqtl, markers, gene_pos)
screen_marker_eqtl <- function(peaks, eqtl, markers, gene_pos = NULL,
                               types = names(markers), window = 5,
                               cis_window = 10, min_lod = 0) {
  peaks <- check_table(peaks, c("chr", "pos"), "peaks")
  eqtl <- check_table(eqtl, c("gene", "chr", "pos", "lod"), "eqtl")
  if (!is.list(markers) || is.null(names(markers))) {
    stop("`markers` must be a named list of genes by cell type, as from ",
         "find_marker_genes().", call. = FALSE)
  }
  unknown <- setdiff(types, names(markers))
  if (length(unknown)) {
    stop("No markers for cell type(s) ", paste(unknown, collapse = ", "),
         ".", call. = FALSE)
  }
  if (!is.null(gene_pos)) {
    gene_pos <- check_table(gene_pos, c("gene", "chr", "pos"), "gene_pos")
  }

  marker_type <- marker_lookup(markers[types])
  eqtl <- eqtl[eqtl$lod >= min_lod & eqtl$gene %in% names(marker_type), ,
               drop = FALSE]
  eqtl$type <- unname(marker_type[eqtl$gene])
  eqtl$kind <- eqtl_kind(eqtl, gene_pos, cis_window)

  n_peaks <- nrow(peaks)
  cis_label <- trans_label <- character(n_peaks)
  n_cis <- n_trans <- integer(n_peaks)
  for (i in seq_len(n_peaks)) {
    near <- eqtl[as.character(eqtl$chr) == as.character(peaks$chr[i]) &
                   abs(eqtl$pos - peaks$pos[i]) <= window, , drop = FALSE]
    near <- near[order(-near$lod), , drop = FALSE]
    labels <- sprintf("%s (%s; LOD %.1f)", near$gene, near$type, near$lod)
    is_cis <- near$kind == "cis"
    n_cis[i] <- sum(is_cis)
    n_trans[i] <- sum(!is_cis)
    cis_label[i] <- paste(labels[is_cis], collapse = ", ")
    trans_label[i] <- paste(labels[!is_cis], collapse = ", ")
  }
  peaks$n_marker_eqtl_cis <- n_cis
  peaks$n_marker_eqtl_trans <- n_trans
  peaks$marker_eqtl_cis <- cis_label
  peaks$marker_eqtl_trans <- trans_label
  peaks$flagged <- n_cis + n_trans > 0
  peaks
}

# ---- internal helpers

check_signature <- function(signature) {
  if (is.data.frame(signature)) signature <- as.matrix(signature)
  if (!is.matrix(signature) || !is.numeric(signature) ||
      is.null(rownames(signature)) || is.null(colnames(signature)) ||
      ncol(signature) < 2) {
    stop("`signature` must be a numeric matrix with genes as named rows and ",
         "at least two cell types as named columns.", call. = FALSE)
  }
  if (anyDuplicated(rownames(signature))) {
    stop("`signature` has duplicated gene names.", call. = FALSE)
  }
  signature
}

check_table <- function(x, columns, arg) {
  if (!is.data.frame(x)) {
    stop("`", arg, "` must be a data frame.", call. = FALSE)
  }
  missing <- setdiff(columns, names(x))
  if (length(missing)) {
    stop("`", arg, "` needs column(s) ", paste(missing, collapse = ", "),
         ".", call. = FALSE)
  }
  x$chr <- as.character(x$chr)
  x
}

# Named vector giving each marker gene's cell type. A gene that marks more
# than one type gets them joined with "/".
marker_lookup <- function(markers) {
  out <- character(0)
  for (type in names(markers)) {
    for (gene in markers[[type]]) {
      out[gene] <- if (is.na(out[gene])) type else
        paste(out[gene], type, sep = "/")
    }
  }
  out
}

# "cis" when the gene sits within cis_window of its eQTL, "trans" when it
# sits elsewhere, and "trans" also when its position is unknown, the more
# cautious reading.
eqtl_kind <- function(eqtl, gene_pos, cis_window) {
  if (is.null(gene_pos) || !nrow(eqtl)) return(rep("trans", nrow(eqtl)))
  idx <- match(eqtl$gene, gene_pos$gene)
  same_chr <- !is.na(idx) & gene_pos$chr[idx] == eqtl$chr
  close <- same_chr & abs(gene_pos$pos[idx] - eqtl$pos) <= cis_window
  ifelse(close %in% TRUE, "cis", "trans")
}
