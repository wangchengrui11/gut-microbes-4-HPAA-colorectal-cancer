options(stringsAsFactors = FALSE, scipen = 999, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args) >= 1) normalizePath(args[[1]], mustWork = TRUE) else getwd()
need_pkg <- c("data.table", "ComplexHeatmap", "circlize", "grid", "ragg")
missing_pkg <- need_pkg[!vapply(need_pkg, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkg)) {
  stop("Missing required R packages: ", paste(missing_pkg, collapse = ", "))
}
pal <- c(
  control = "#3F3F46",
  crc = "#C54845",
  blue = "#3B6FB6",
  teal = "#2A9D8F",
  neutral_mid = "#7A7A7A"
)
step_dir <- file.path(project_dir, "results_formal_20260628", "06_bulk_transcriptomics")
fig_dir <- file.path(step_dir, "figures")
src_dir <- file.path(step_dir, "source_data")
matrix_path <- file.path(src_dir, "F06_04_merged_heatmap_matrix_source_data.csv")
annotation_path <- file.path(src_dir, "F06_04_merged_heatmap_annotation_source_data.csv")
if (!file.exists(matrix_path)) stop("Missing heatmap matrix source data: ", matrix_path)
if (!file.exists(annotation_path)) stop("Missing heatmap annotation source data: ", annotation_path)
mat_dt <- data.table::fread(matrix_path, check.names = FALSE)
meta <- data.table::fread(annotation_path, check.names = FALSE)
if (!nrow(mat_dt)) stop("Heatmap matrix is empty: ", matrix_path)
if (!all(c("group", "dataset") %in% names(meta))) {
  stop("Annotation source data must contain group and dataset columns.")
}
hm <- as.matrix(mat_dt[, -1, with = FALSE])
rownames(hm) <- mat_dt[[1]]
storage.mode(hm) <- "numeric"
if (ncol(hm) != nrow(meta)) {
  stop("Matrix column count (", ncol(hm), ") does not match annotation rows (", nrow(meta), ").")
}
block_levels <- c(
  "Control / TCGA_COAD", "Control / GSE39582", "Control / GSE41258",
  "CRC / TCGA_COAD", "CRC / GSE39582", "CRC / GSE41258"
)
column_block <- paste(as.character(meta$group), as.character(meta$dataset), sep = " / ")
block_levels <- block_levels[block_levels %in% column_block]
column_split <- factor(column_block, levels = block_levels)
meta[, heatmap_column_block := as.character(column_split)]
meta[, heatmap_column_block_order := match(heatmap_column_block, block_levels)]
data.table::fwrite(meta, annotation_path)
ha <- ComplexHeatmap::HeatmapAnnotation(
  Group = meta$group,
  Dataset = meta$dataset,
  col = list(
    Group = c(Control = pal[["control"]], CRC = pal[["crc"]]),
    Dataset = c(TCGA_COAD = pal[["crc"]], GSE39582 = pal[["blue"]], GSE41258 = pal[["teal"]])
  ),
  annotation_name_gp = grid::gpar(fontsize = 6.2, fontface = "bold"),
  annotation_legend_param = list(
    Group = list(title_gp = grid::gpar(fontsize = 6.2, fontface = "bold"), labels_gp = grid::gpar(fontsize = 5.8)),
    Dataset = list(title_gp = grid::gpar(fontsize = 6.2, fontface = "bold"), labels_gp = grid::gpar(fontsize = 5.8))
  )
)
ht <- ComplexHeatmap::Heatmap(
  hm,
  name = "Z-score",
  col = circlize::colorRamp2(c(-2.5, 0, 2.5), c(pal[["blue"]], "white", pal[["crc"]])),
  top_annotation = ha,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  column_split = column_split,
  cluster_column_slices = FALSE,
  column_gap = grid::unit(1.2, "mm"),
  show_column_dend = TRUE,
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 6.0),
  column_title = rep("", length(block_levels)),
  column_title_gp = grid::gpar(fontsize = 6.0),
  heatmap_legend_param = list(
    title_gp = grid::gpar(fontsize = 6.2, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 5.8)
  ),
  border = TRUE,
  show_parent_dend_line = FALSE
)
save_draw_pdf_png <- function(draw_fun, stem, width_mm = 183, height_mm = 150, dpi = 600) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = width_in, height = height_in, family = "Arial")
  draw_fun()
  invisible(grDevices::dev.off())
  ragg::agg_png(paste0(stem, ".png"), width = width_in, height = height_in, units = "in", res = dpi, background = "white")
  draw_fun()
  invisible(grDevices::dev.off())
}
stem <- file.path(fig_dir, "F06_04_merged_top40_DEG_heatmap")
save_draw_pdf_png(
  function() ComplexHeatmap::draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right"),
  stem,
  183,
  150
)
message("Refreshed grouped F06_04 heatmap: ", stem)
