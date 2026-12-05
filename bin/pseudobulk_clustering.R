#!/usr/bin/env Rscript

library(argparse)
library(sclanternR)

parser <- ArgumentParser(description = "Run sclanternR::fitPseudobulkClustering")
parser$add_argument(
    "--in_tsv",
    required = TRUE,
    default = NULL,
    type = "character",
    help="tsv of allele read counts"
)
parser$add_argument(
    "--out_tsv",
    required = TRUE,
    default = NULL,
    type = "character",
    help="Path to save clustering to"
)
parser$add_argument(
    "--min_cells",
    required = FALSE,
    default = 30,
    type = "integer",
    help="Minimum cells per cluster"
)
parser$add_argument(
    "--n_clusters",
    required = FALSE,
    default = 8,
    type = "integer",
    help="Number of clusters"
)
parser$add_argument(
    "--n_loci",
    required = FALSE,
    default = 30,
    type = "integer",
    help="Number of loci to use"
)
parser$add_argument(
    "--reestimate_fmm",
    required = FALSE,
    default = 5,
    type = "integer",
    help="Number of times to refit the FMM"
)
parser$add_argument(
    "--filter_all_transitions",
    action = "store_true",
    help="Whether to filter all transition mutations, in addition to T>C and A>G mutations"
)
parser$add_argument("--seed", type = "integer", default = 1,
                    help = "Random seed for reproducible clustering")
args <- parser$parse_args()

for (arg in c("min_cells", "n_clusters", "n_loci")) {
    if (is.na(args[[arg]]) || args[[arg]] < 1L) stop(arg, " must be positive")
}
if (is.na(args$reestimate_fmm) || args$reestimate_fmm < 0L)
    stop("reestimate_fmm must be nonnegative")

set.seed(args$seed)

dt_counts_long <- data.table::fread(args$in_tsv)

# prevent cell names from being prepended by sample
stopifnot(length(unique(dt_counts_long$sample)) == 1)
dt_counts_long$sample <- NULL

cac <- CellAlleleCounts_from_dataframe(dt_counts_long)
cac

cac <- collapse_rna_editing(cac, all_transitions = args$filter_all_transitions)
cac

assignments <- data.frame(cell = colnames(cac),
                          cluster = rep(NA_integer_, ncol(cac)))

# should we remove the empty cells?
#cell_numi <- colSums(cac)
#cac <- cac[, cell_numi > 0]

if (ncol(cac) > 0L && length(cac) > 0L) {
    result <- fitPseudobulkClustering(
        cac,
        min_cells = args$min_cells,
        n_clusters = min(args$n_clusters, ncol(cac)),
        n_loci = args$n_loci,
        reestimate_fmm = args$reestimate_fmm
    )

    clusters <- result$clusters
    assignments$cluster[match(names(clusters), assignments$cell)] <- unname(clusters)
} else {
    message(sprintf("%d cells and %d loci; assigning all cells to same pseudobulk",
                    ncol(cac), length(cac)))
    assignments$cluster[match(colnames(cac), assignments$cell)] <- 1L
}

message(sprintf("Assigned %d of %d cells to %d pseudobulks",
    sum(!is.na(assignments$cluster)), nrow(assignments),
    length(unique(na.omit(assignments$cluster)))))

write.table(assignments, args$out_tsv, sep = "\t", na = "",
            quote = FALSE, row.names = FALSE)
