# Faithful re-run of Song et al. 2025 dosage analysis for selected genes:
# original scMAGeCK source (ext/scmageck_src) + drc LL.4 (v3.0-1).
# Input: <dir>/_ctrl.h5 and <dir>/<gene>.h5 from tools/song_extract.py
#   (norm = Replogle normalised, raw = UMI counts, cells, label, genes)
# usage: Rscript song_ref.R <dir> <out.tsv> GENE1,GENE2,...
suppressMessages({
  library(Seurat); library(drc); library(hdf5r); library(Matrix)
})
args <- commandArgs(TRUE)
dir <- args[1]; out <- args[2]; genes <- strsplit(args[3], ",")[[1]]
src <- Sys.getenv("SCMAGECK_SRC", "ext/scmageck_src")
for (f in list.files(path.expand(src), pattern = "\\.R$", full.names = TRUE)) {
  if (!grepl("RcppExports", f)) source(f)
}
ctrl_lab <- "non-targeting"
options(Seurat.object.assay.version = "v3")  # code written for v3 assays
rd <- function(path) {
  h <- H5File$new(path, "r")
  # h5py row-major cells x genes -> hdf5r reads genes x cells
  r <- list(norm = h[["norm"]]$read(), raw = h[["raw"]]$read(), cells = h[["cells"]]$read(),
            label = h[["label"]]$read(), genes = h[["genes"]]$read())
  h$close_all(); r
}
C <- rd(file.path(dir, "_ctrl.h5"))
res <- list()
for (g in genes) {
  t0 <- Sys.time()
  P <- rd(file.path(dir, paste0(g, ".h5")))
  norm <- cbind(P$norm, C$norm); raw <- cbind(P$raw, C$raw)
  cells <- c(P$cells, C$cells); lab <- c(P$label, C$label); gn <- C$genes
  gn <- make.unique(gn)
  dimnames(norm) <- list(gn, cells); dimnames(raw) <- list(gn, cells)
  obj <- CreateSeuratObject(counts = as(raw, "dgCMatrix"), min.cells = 0, min.features = 0)
  obj <- SetAssayData(obj, layer = "data", new.data = norm)
  bc <- data.frame(cell = cells, barcode = lab, gene = lab, umi_count = 1, stringsAsFactors = FALSE)
  r <- tryCatch({
    ps <- scmageck_eff_estimate(obj, bc, g, ctrl_lab, scale_factor = 3)
    eff <- ps$eff_matrix
    effv <- if (is.null(dim(eff))) eff else eff[, g]
    pc <- cells[lab == g]
    psv <- effv[pc]
    e <- norm[g, pc]
    ctrlc <- cells[lab == ctrl_lab]
    mn <- min(norm[g, ])
    x <- (e - mn) / (median(norm[g, ctrlc]) - mn)
    br <- unique(quantile(x, probs = seq(0, 1, 0.1)))
    grp <- cut(x, br, include.lowest = TRUE)
    bx <- tapply(x, grp, mean); by <- tapply(psv, grp, mean)
    fit <- drm(by ~ bx, fct = LL.4())
    cf <- coef(fit)
    h0 <- predict(fit, data.frame(bx = 0)); h1 <- predict(fit, data.frame(bx = 1))
    write.table(data.frame(gene = g, cell = pc, x = x, ps = psv),
                file.path(dir, paste0(g, ".cells.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    data.frame(gene = g, n_cells = length(pc), n_target = length(ps$target_gene_search_result[[g]]$target_gene_list),
               n_bins = length(bx), b = cf[1], c = cf[2], d = cf[3], ed50 = cf[4],
               hill0 = h0, hill1 = h1, delta = h0 - h1,
               class = ifelse(h0 - h1 < 0.2, NA, ifelse(cf[4] <= 0.5, "buffered", "sensitive")),
               secs = as.numeric(Sys.time() - t0, units = "secs"), error = NA)
  }, error = function(err) data.frame(gene = g, n_cells = sum(lab == g), n_target = NA, n_bins = NA,
                                      b = NA, c = NA, d = NA, ed50 = NA, hill0 = NA, hill1 = NA, delta = NA,
                                      class = NA, secs = as.numeric(Sys.time() - t0, units = "secs"),
                                      error = conditionMessage(err)))
  res[[g]] <- r
  message(g, " done ", round(r$secs, 1), "s ", r$class, " ", r$error)
  write.table(do.call(rbind, res), out, sep = "\t", quote = FALSE, row.names = FALSE)
}
