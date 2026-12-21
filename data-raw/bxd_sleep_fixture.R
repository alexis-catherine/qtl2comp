# Build tests/testthat/fixtures/bxd_sleep.rds, the BXD regression fixture.
#
# Usage: Rscript data-raw/bxd_sleep_fixture.R <BXD.geno> <sleep_comp.csv>
#
# Inputs
#   BXD.geno: GeneNetwork BXD genotypes (2021 release), from
#     https://genenetwork.org/api/v_pre1/genotypes/BXD.geno
#   sleep_comp.csv: minutes of wake, NREM and REM sleep per strain from
#     Diessler et al. (2018, Sci Adv 4:eaar8130), baseline ("bsl") and
#     recovery after sleep deprivation ("rec"), for three windows. Strain
#     labels were matched to the GeneNetwork deposit, because the strain
#     header of the authors' General_Information.xlsx is offset from its
#     data columns; the 33 lines that could be verified are kept.
#
# The fixture holds the baseline 12 h dark-period composition, BXD allele
# probabilities for those 33 lines and their LOCO kinship matrices. To keep
# it small, runs of markers with the same allele probabilities in all 33
# lines are reduced to their first marker; the dropped markers would give
# the same test statistic. Kinship is computed on the full marker grid
# first, because thinning changes the marker weights it averages over.

suppressPackageStartupMessages(library(qtl2))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
geno_file <- args[1]
sleep_file <- args[2]

sleep <- utils::read.csv(sleep_file)
base <- sleep[sleep$window == "dark12" & sleep$phase == "bsl", ]
pheno <- as.matrix(base[, c("Wake", "NREM", "REM")])
rownames(pheno) <- base$strain
pheno <- pheno[order(as.numeric(gsub("[^0-9]", "", rownames(pheno))),
                     rownames(pheno)), ]
strains <- rownames(pheno)

lines <- readLines(geno_file)
lines <- lines[!grepl("^[#@]", lines) & nzchar(lines)]
g <- utils::read.table(text = lines, header = TRUE, sep = "\t",
                       stringsAsFactors = FALSE, check.names = FALSE)
g <- g[g$Chr %in% c(1:19, "X"), ]
stopifnot(all(strains %in% names(g)))

G <- as.matrix(g[, strains])
G[!G %in% c("B", "D")] <- NA

read_bxd <- function(g, G) {
  dir <- tempfile()
  dir.create(dir)
  utils::write.csv(cbind(marker = g$Locus, G), file.path(dir, "geno.csv"),
                   row.names = FALSE, quote = FALSE)
  utils::write.csv(data.frame(marker = g$Locus, chr = g$Chr, pos = g$cM),
                   file.path(dir, "gmap.csv"), row.names = FALSE,
                   quote = FALSE)
  utils::write.csv(data.frame(marker = g$Locus, chr = g$Chr, pos = g$Mb),
                   file.path(dir, "pmap.csv"), row.names = FALSE,
                   quote = FALSE)
  utils::write.csv(data.frame(id = colnames(G), sex = "male"),
                   file.path(dir, "covar.csv"), row.names = FALSE,
                   quote = FALSE)
  utils::write.csv(data.frame(id = colnames(G), cross_direction = 0),
                   file.path(dir, "crossinfo.csv"), row.names = FALSE,
                   quote = FALSE)
  write_control_file(file.path(dir, "bxd.yaml"), crosstype = "risib",
                     geno_file = "geno.csv", gmap_file = "gmap.csv",
                     pmap_file = "pmap.csv", covar_file = "covar.csv",
                     crossinfo_file = "crossinfo.csv",
                     geno_transposed = TRUE, alleles = c("B", "D"),
                     geno_codes = c(B = 1L, D = 2L), sex_covar = "sex",
                     xchr = "X", sex_codes = c(male = "Male"),
                     overwrite = TRUE)
  cross <- read_cross2(file.path(dir, "bxd.yaml"), quiet = TRUE)
  drop_nullmarkers(cross)
}

cross <- read_bxd(g, G)
apr <- genoprob_to_alleleprob(calc_genoprob(cross, error_prob = 0.002))
kinship <- calc_kinship(apr, "loco")

# Rounding keeps the file small; probabilities are almost all 0 or 1. Then
# keep the first marker of each run with identical probabilities in all 33
# lines, and drop markers where the lines do not differ at all.
pmap <- cross$pmap
for (chr in names(apr)) {
  p <- round(apr[[chr]], 4)
  d <- p[, "D", ]
  changed <- c(TRUE, colSums(abs(d[, -1, drop = FALSE] -
                                   d[, -ncol(d), drop = FALSE])) > 0)
  varies <- apply(d, 2, function(x) diff(range(x)) > 0)
  keep <- changed & varies
  apr[[chr]] <- p[, , keep, drop = FALSE]
  pmap[[chr]] <- pmap[[chr]][keep]
}

fixture <- list(
  pheno = pheno,
  genoprobs = apr,
  kinship = lapply(kinship, round, 6),
  pmap = pmap,
  source = paste("Diessler et al. 2018, baseline 12 h dark period;",
                 "GeneNetwork BXD.geno (2021)")
)
saveRDS(fixture, "tests/testthat/fixtures/bxd_sleep.rds", compress = "xz")
cat("markers:", sum(lengths(pmap)), "\n")
cat("bytes:", file.size("tests/testthat/fixtures/bxd_sleep.rds"), "\n")
