# Call the upstream detector on a genes-by-cells, median-library-scaled matrix.
args <- commandArgs(trailingOnly=TRUE)
work <- args[[2]]
options(Seurat.object.assay.version="v3")  # upstream reads Assay@meta.features
suppressPackageStartupMessages(library(GapClust))
x <- as(Matrix::readMM(file.path(work, "gap-input.mtx")), "CsparseMatrix")
totals <- Matrix::colSums(x)
stopifnot(all(is.finite(totals)), all(totals > 0))
x <- x %*% Matrix::Diagonal(x=median(totals)/totals)
dimnames(x) <- list(paste0("G", seq_len(nrow(x))), paste0("C", seq_len(ncol(x))))
set.seed(as.integer(args[[4]]))
fit <- GapClust::GapClust(x, k=as.integer(args[[3]]))
rows <- data.frame(group=character(), anchor=integer(), member=integer(), skewness=numeric())
if (is.list(fit)) {
  for (group in names(fit$rare_cell_indices)) {
    j <- as.integer(group)
    members <- fit$rare_cell_indices[[group]]
    rows <- rbind(rows, data.frame(group=group, anchor=which.max(fit$rare_score[, j]),
                                   member=members, skewness=fit$skewness[j]))
  }
} else if (!identical(fit, NA)) {
  stop("Unexpected GapClust return value")
}
write.table(rows, file.path(work, "gap-groups.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
packages <- c("GapClust", "Seurat", "SeuratObject", "rflann", "irlba")
write.table(data.frame(package=packages, version=vapply(packages, function(p)
  as.character(packageVersion(p)), "")), file.path(work, "gap-versions.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE)
