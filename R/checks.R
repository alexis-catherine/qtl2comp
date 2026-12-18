# Input checks. Every exported function passes its inputs through these
# before doing any work. Each returns the cleaned input.

# Genotype probabilities as from qtl2::calc_genoprob() or
# qtl2::genoprob_to_alleleprob(): a list of individuals x genotypes x
# markers arrays, one per chromosome.
check_genoprobs <- function(genoprobs) {
  if (!is.list(genoprobs) || !length(genoprobs) ||
      !all(vapply(genoprobs, function(a) is.array(a) && length(dim(a)) == 3,
                  logical(1)))) {
    stop("`genoprobs` must be genotype probabilities from ",
         "qtl2::calc_genoprob(): a list of 3-dimensional arrays.",
         call. = FALSE)
  }
  if (is.null(names(genoprobs))) {
    stop("`genoprobs` must have chromosome names.", call. = FALSE)
  }
  for (chr in names(genoprobs)) {
    if (is.null(rownames(genoprobs[[chr]]))) {
      stop("`genoprobs` for chromosome ", chr, " has no individual ids.",
           call. = FALSE)
    }
    if (anyDuplicated(rownames(genoprobs[[chr]]))) {
      stop("`genoprobs` for chromosome ", chr, " has duplicated individual ",
           "ids.", call. = FALSE)
    }
    if (any(!is.finite(genoprobs[[chr]]))) {
      stop("`genoprobs` for chromosome ", chr, " contains missing or ",
           "infinite values.", call. = FALSE)
    }
  }
  genoprobs
}

# TRUE for each chromosome qtl2 marks as X.
x_chromosomes <- function(genoprobs) {
  is_x <- attr(genoprobs, "is_x_chr")
  out <- stats::setNames(rep(FALSE, length(genoprobs)), names(genoprobs))
  if (!is.null(is_x)) out[] <- is_x[names(genoprobs)] %in% TRUE
  out
}

# Kinship: one matrix, or a list of LOCO matrices named by chromosome as
# from qtl2::calc_kinship(probs, "loco"). Returns a list with one matrix
# per chromosome of `chrs`.
check_kinship <- function(kinship, chrs) {
  if (is.matrix(kinship)) {
    out <- rep(list(kinship), length(chrs))
    names(out) <- chrs
    return(out)
  }
  if (!is.list(kinship) || is.null(names(kinship))) {
    stop("`kinship` must be a matrix or a list of LOCO matrices named by ",
         "chromosome, as from qtl2::calc_kinship().", call. = FALSE)
  }
  missing <- setdiff(chrs, names(kinship))
  if (length(missing)) {
    stop("`kinship` has no matrix for chromosome(s) ",
         paste(utils::head(missing, 5), collapse = ", "),
         if (length(missing) > 5) ", ...", ".", call. = FALSE)
  }
  kinship[chrs]
}

# Covariates as a numeric matrix with individual ids as row names.
check_covar <- function(addcovar, arg = "addcovar") {
  if (is.null(addcovar)) return(NULL)
  if (is.data.frame(addcovar)) {
    if (!all(vapply(addcovar, is.numeric, logical(1)))) {
      stop("`", arg, "` must be numeric; build factors into columns with ",
           "model.matrix() first.", call. = FALSE)
    }
    addcovar <- as.matrix(addcovar)
  }
  if (!is.matrix(addcovar) || !is.numeric(addcovar) ||
      is.null(rownames(addcovar))) {
    stop("`", arg, "` must be a numeric matrix with individual ids as row ",
         "names.", call. = FALSE)
  }
  addcovar
}

# Individuals present in every input, in the order of `pheno`, with a
# message when some are dropped. `id_sets` is a list of id vectors, such as
# the row names of the genotype probabilities and of each kinship matrix.
check_ids <- function(pheno, id_sets, addcovar = NULL) {
  ids <- rownames(pheno)
  if (is.null(ids)) {
    stop("`pheno` must have individual ids as row names.", call. = FALSE)
  }
  dup <- unique(ids[duplicated(ids)])
  if (!is.null(addcovar)) {
    dup <- c(dup, unique(rownames(addcovar)[duplicated(rownames(addcovar))]))
  }
  if (length(dup)) {
    stop("Duplicated individual ids in `pheno` or `addcovar`: ",
         paste(utils::head(unique(dup), 5), collapse = ", "),
         if (length(unique(dup)) > 5) ", ...", ".", call. = FALSE)
  }
  keep <- ids
  for (x in id_sets) keep <- intersect(keep, x)
  if (!is.null(addcovar)) {
    complete <- rownames(addcovar)[stats::complete.cases(addcovar)]
    keep <- intersect(keep, complete)
  }
  if (length(keep) < 3) {
    stop("Fewer than 3 individuals are in `pheno`, `genoprobs`, `kinship` ",
         "and `addcovar`; check that their ids match.", call. = FALSE)
  }
  if (length(keep) < length(ids)) {
    message("Using ", length(keep), " of ", length(ids), " individuals in ",
            "`pheno`; the rest lack genotypes, kinship or covariates.")
  }
  keep
}

# Phenotype as a numeric matrix of parts with ids as row names. Zeros are
# an error here rather than replaced silently, as in compcore. Closure,
# negative values and the other composition checks are left to
# compcore::comp_ilr().
check_pheno <- function(pheno) {
  if (is.data.frame(pheno)) {
    ids <- rownames(pheno)
    pheno <- as.matrix(pheno)
    rownames(pheno) <- ids
  }
  if (!is.matrix(pheno) || !is.numeric(pheno) || ncol(pheno) < 2) {
    stop("`pheno` must be a numeric matrix with one column per part.",
         call. = FALSE)
  }
  if (anyNA(pheno)) {
    stop("`pheno` contains missing values; drop those individuals first.",
         call. = FALSE)
  }
  if (any(!is.finite(pheno))) {
    stop("`pheno` contains infinite values.", call. = FALSE)
  }
  if (is.null(colnames(pheno))) {
    colnames(pheno) <- paste0("p", seq_len(ncol(pheno)))
  }
  if (any(pheno == 0)) {
    zero_cols <- colSums(pheno == 0)
    where <- paste0(colnames(pheno)[zero_cols > 0], " (",
                    zero_cols[zero_cols > 0], ")")
    if (length(where) > 5) where <- c(where[1:5], "...")
    stop("`pheno` contains ", sum(zero_cols), " zero(s): ",
         paste(where, collapse = ", "), ". Replace them before ",
         "scanning, for example with\n  pheno <- ",
         "compcore::comp_replace_zeros(pheno, delta = 1e-3)", call. = FALSE)
  }
  pheno
}

# One chromosome of `genoprobs`, keeping its attributes. qtl2's `[` method
# reads x[chr] as individuals, so subset the list directly.
chr_subset <- function(genoprobs, chr) {
  out <- unclass(genoprobs)[chr]
  for (a in setdiff(names(attributes(genoprobs)), "names")) {
    attr(out, a) <- attr(genoprobs, a)
  }
  if (!is.null(attr(out, "is_x_chr"))) {
    attr(out, "is_x_chr") <- attr(genoprobs, "is_x_chr")[chr]
  }
  out
}
