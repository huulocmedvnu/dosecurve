# Original Mixscale (Jiang et al. 2025, R package v0.3.0) on exported cells.
# usage: Rscript rev_mix_ref.R <in.h5> <out.tsv>
suppressMessages({library(Seurat); library(Mixscale); library(hdf5r); library(Matrix)})
a <- commandArgs(TRUE)
h <- H5File$new(a[1], "r")
x <- h[["data"]]$read(); i <- h[["indices"]]$read(); p <- h[["indptr"]]$read()
gn <- make.unique(h[["genes"]]$read()); lab <- h[["label"]]$read(); row <- h[["row"]]$read(); h$close_all()
cells <- paste0("c", row)
M <- sparseMatrix(i = i + 1, p = p, x = x, dims = c(length(gn), length(lab)), dimnames = list(gn, cells))
o <- CreateSeuratObject(M, min.cells = 0, min.features = 0)
o$gene <- lab
o <- NormalizeData(o, verbose = FALSE)
o <- FindVariableFeatures(o, verbose = FALSE)
o <- ScaleData(o, verbose = FALSE)
o <- RunPCA(o, npcs = 40, verbose = FALSE)
o <- CalcPerturbSig(o, assay = "RNA", slot = "data", gd.class = "gene", nt.cell.class = "NT",
                    reduction = "pca", ndims = 40, num.neighbors = 20, new.assay.name = "PRTB")
o <- ScaleData(o, assay = "PRTB", do.scale = FALSE, do.center = TRUE, verbose = FALSE)
o <- RunMixscale(o, assay = "PRTB", slot = "scale.data", labels = "gene", nt.class.name = "NT",
                 min.de.genes = 5, logfc.threshold = 0.2, de.assay = "RNA", max.de.genes = 100,
                 new.class.name = "mixscale_score", fine.mode = FALSE, verbose = FALSE)
d <- data.frame(row = row, gene = lab, score = o$mixscale_score)
write.table(d, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
cat("done", nrow(d), "\n")
