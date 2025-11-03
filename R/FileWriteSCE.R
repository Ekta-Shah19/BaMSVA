#' @title Function to write individual elements of SCE object to file
#'
#' @description This function receives a complete SCE object, i.e.
#' with expression matrix, reduced dimensions, cell types, etc. It
#' write individual elements to a file.
#'
#'
#' @param sce A single-cell experiment(SCE) object
#' @param path Output directory
#' @param n_hvg Number of highly variable genes to extract
#' @param MC Metacell indicator
#'
#' @return A processed SCE object
#'
#' @export
FileWriteSCE <- function(sce, path, n_hvg, MC = FALSE) {
  if (!dir.exists(path)) {
    dir.create(path)
  }
  fname <- sprintf("%s/Counts.txt", path)
  if (!file.exists(fname)) {
    fwrite(as.data.frame(counts(sce)), file = fname, sep = "\t", row.names = FALSE, col.names = FALSE)
  }

  fname <- sprintf("%s/LogCounts.txt", path)
  if (!file.exists(fname)) {
    fwrite(as.data.frame(logcounts(sce)), file = fname, sep = "\t", row.names = FALSE, col.names = FALSE)
  }

  fname <- sprintf("%s/CellIds.txt", path)
  if (!file.exists(fname)) {
    write.table(sce$cellid, file = fname, sep = "\t", row.names = F, col.names = F)
  }

  fname <- sprintf("%s/Genes.txt", path)
  if (!file.exists(fname)) {
    write.table(rownames(sce), file = fname, sep = "\t", row.names = F, col.names = F)
  }

  fname <- sprintf("%s/Celltype.txt", path)
  if (!file.exists(fname)) {
    write.table(sce$celltype, file = fname, sep = "\t", row.names = F, col.names = F)
  }

  hvg_indicator <- rowData(sce)[, 2]

  fname <- sprintf("%s/HVG_%d.txt", path, n_hvg)
  write.table(rownames(sce)[hvg_indicator], file = fname, sep = "\t", row.names = F, col.names = F)

  subset_count <- counts(sce)[hvg_indicator, ]
  fname <- sprintf("%s/HVG_Counts.txt", path)
  fwrite(as.data.frame(subset_count), file = fname, sep = "\t", row.names = FALSE, col.names = T)

  subset_logcount <- logcounts(sce)[hvg_indicator, ]
  fname <- sprintf("%s/HVG_LogCounts.txt", path)
  fwrite(as.data.frame(subset_logcount), file = fname, sep = "\t", row.names = FALSE, col.names = T)

  #fname <- sprintf("%s/HVG_UMAP.jpeg", path)
  #jpeg(fname, width = 900, height = 700)
  #print(plotReducedDim(sce, dimred = "UMAP", colour_by = "celltype", point_size = 2.5, point_alpha = 0.8, theme_size = 12))
  #dev.off()

  fname <- sprintf("%s/HVG_PCA.txt", path)
  write.table(reducedDim(sce, "PCA"),
    file = fname, sep = "\t",
    row.names = FALSE,
    col.names = FALSE
  )

  fname <- sprintf("%s/HVG_UMAP.txt", path)
  write.table(reducedDim(sce, "UMAP"),
    file = fname, sep = "\t",
    row.names = FALSE,
    col.names = FALSE
  )


  # UMAP Results directly from data, instead of on PCA
  #if (!MC) {
  #  umap_comps <- umap(reducedDim(sce, "PCA"))
  #} else {
  #  tr_expr <- t(subset_logcount)
  #  umap_comps <- umap(tr_expr)
  #}
  #pcs <- umap_comps$layout
  #colnames(pcs) <- cbind("PC1", "PC2")

  #fname <- sprintf("%s/HVG_UMAP1.jpeg", path)
  #plot(pcs, sce$celltype, fname, "Unadjusted")

  #fname <- sprintf("%s/HVG_UMAP1.txt", path)
  #write.table(pcs, file = fname, sep = "\t", row.names = FALSE, col.names = TRUE)
}
