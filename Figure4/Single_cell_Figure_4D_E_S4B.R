# Fig. 4D-E and Fig. S4B. Only the GSE132465 arm of the original study.
# Rscript --vanilla Single_cell_Figure_4D_E_S4B.R GEO_DIRECTORY
# Outputs and caches can contain cell-level records. Keep them local.
# The archived Seurat filter is retained for the UMAP and violin plots.
# Specimen QC (Table S6) and paired expression are calculated from the
# published processed GEO matrix using Extract_GSE132465.py.
options(stringsAsFactors = FALSE, scipen = 999, warn = 1, timeout = 7200)
args <- commandArgs(trailingOnly = TRUE)
arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
base <- if(length(arg)) dirname(normalizePath(sub("^--file=","",arg[1]))) else getwd()
out <- file.path(base,"output")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(!length(args)) stop("Supply the directory containing both GSE132465 .txt.gz files.")
data_dir <- normalizePath(args[1],mustWork=TRUE)
step09_dir <- file.path(out,"single_cell")
cache_dir <- file.path(step09_dir,"cache")
dir.create(step09_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
for (folder in c("figures","tables","source_data")) dir.create(file.path(step09_dir,folder),showWarnings=FALSE)
required <- c("data.table","ggplot2","ggrepel","ragg","scales","Matrix","Seurat","future","rhdf5")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required R packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(Matrix)
  library(Seurat)
})
set.seed(20260628)
future::plan("sequential")
options(future.globals.maxSize = 12 * 1024^3)
pal <- c(
  control = "#4D4D4D",
  crc = "#C54845",
  blue = "#3B6FB6",
  teal = "#2A9D8F",
  green = "#2E9E44",
  orange = "#E28E2C",
  violet = "#8B6FB5",
  gold = "#C89B3C",
  neutral_dark = "#2B2B2B",
  neutral_mid = "#7A7A7A",
  neutral_light = "#D9D9DE",
  neutral_pale = "#F4F4F7",
  soft_red = "#F1C2C0",
  soft_blue = "#C8D7F0",
  soft_teal = "#C9E8E2",
  hypoxia = "#8C4B7D"
)
theme_pub <- function(base_size = 7, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.30, colour = "black"),
      axis.text = element_text(size = base_size - 0.45, colour = "black"),
      axis.title = element_text(size = base_size),
      legend.title = element_text(size = base_size - 0.2),
      legend.text = element_text(size = base_size - 0.6),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size - 0.1, face = "bold"),
      plot.title = element_text(size = base_size + 0.9, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.15, colour = "#4D4D4D", hjust = 0),
      plot.caption = element_text(size = base_size - 1.0, colour = "#666666", hjust = 0),
      plot.margin = margin(4, 5, 4, 5),
      legend.key.height = unit(3.5, "mm"),
      legend.key.width = unit(3.5, "mm"),
      panel.grid = element_blank()
    )
}
theme_set(theme_pub())
`%||%` <- function(x, y) if (is.null(x)) y else x
write_dt <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  fwrite(as.data.table(x), path)
}
save_plot_pdf_png <- function(plot, stem, width_mm = 183, height_mm = 120, dpi = 600) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  if (inherits(plot, "ggplot")) {
    plot <- plot +
      labs(title = NULL, subtitle = NULL, caption = NULL) +
      theme(
        plot.title = element_blank(),
        plot.subtitle = element_blank(),
        plot.caption = element_blank()
      )
  }
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = width_in, height = height_in, family = "Arial")
  print(plot)
  invisible(dev.off())
  ragg::agg_png(paste0(stem, ".png"), width = width_in, height = height_in, units = "in", res = dpi, background = "white")
  print(plot)
  invisible(dev.off())
}
p_to_stars <- function(p) {
  out <- rep("", length(p))
  out[is.na(p)] <- ""
  out[!is.na(p) & p <= 0.05] <- "*"
  out[!is.na(p) & p <= 0.01] <- "**"
  out[!is.na(p) & p <= 0.001] <- "***"
  out[!is.na(p) & p <= 1e-4] <- "****"
  out
}
normalize_group <- function(x) {
  lx <- tolower(trimws(as.character(x)))
  out <- rep("Other", length(lx))
  out[grepl("normal|healthy|control", lx)] <- "Control"
  out[grepl("tumor|tumour|crc|carcinoma|cancer", lx)] <- "CRC"
  out
}
clean_cell_type <- function(x) {
  x <- as.character(x)
  x[is.na(x) | trimws(x) == ""] <- "Unknown"
  x
}
celltype_palette <- function(types) {
  named <- c(
    "Epithelial cells" = pal[["crc"]],
    "Epithelial" = pal[["crc"]],
    "T cells" = pal[["orange"]],
    "T_NK" = pal[["orange"]],
    "B cells" = pal[["violet"]],
    "B_Plasma" = pal[["violet"]],
    "Myeloids" = pal[["green"]],
    "Myeloid" = pal[["green"]],
    "Stromal cells" = pal[["teal"]],
    "Fibroblast" = pal[["teal"]],
    "Endothelial" = pal[["blue"]],
    "Mast cells" = pal[["gold"]],
    "Mast" = pal[["gold"]],
    "Unknown" = pal[["neutral_mid"]],
    "Unassigned" = pal[["neutral_mid"]]
  )
  cols <- named[types]
  fallback <- grDevices::hcl.colors(length(types), "Dynamic")
  cols[is.na(cols)] <- fallback[is.na(cols)]
  stats::setNames(cols, types)
}
ensure_pdf_png_pair <- function(stem) {
  if (!file.exists(paste0(stem, ".pdf"))) stop("Missing PDF output: ", stem)
  if (!file.exists(paste0(stem, ".png"))) stop("Missing PNG output: ", stem)
}
load_sparse_triplet_h5 <- function(h5_file, genes_file, barcodes_file) {
  shape <- as.integer(rhdf5::h5read(h5_file, "shape"))
  rows <- as.integer(rhdf5::h5read(h5_file, "row")) + 1L
  cols <- as.integer(rhdf5::h5read(h5_file, "col")) + 1L
  vals <- as.numeric(rhdf5::h5read(h5_file, "val"))
  mat <- Matrix::sparseMatrix(
    i = rows,
    j = cols,
    x = vals,
    dims = shape,
    giveCsparse = TRUE
  )
  rownames(mat) <- readLines(genes_file, warn = FALSE, encoding = "UTF-8")
  colnames(mat) <- readLines(barcodes_file, warn = FALSE, encoding = "UTF-8")
  mat
}
resolve_python_cmd <- function() {
  env_py <- Sys.getenv("CRC_FORMAL_PYTHON", unset = "")
  if (nzchar(env_py)) return(env_py)
  py <- Sys.which("python")
  if (nzchar(py)) return(py)
  py3 <- Sys.which("python3")
  if (nzchar(py3)) return(py3)
  stop("No usable Python interpreter found. Set CRC_FORMAL_PYTHON or install python3.")
}
assert_python_modules <- function(py_cmd, modules = c("numpy", "h5py")) {
  check_code <- paste0("import ", paste(modules, collapse = ", "), "; print('PY_DEPS_OK')")
  out <- tryCatch(
    system2(py_cmd, c("-c", shQuote(check_code)), stdout = TRUE, stderr = TRUE),
    error = function(e) structure(conditionMessage(e), status = 1L)
  )
  status <- attr(out, "status")
  if (!is.null(status) && isTRUE(status != 0L)) {
    stop(
      "Python dependency check failed for ", py_cmd, ". Required modules: ",
      paste(modules, collapse = ", "), ". Output:\n", paste(out, collapse = "\n")
    )
  }
  invisible(TRUE)
}
build_gse132465_sparse_cache <- function(force = FALSE) {
  cache_file <- file.path(cache_dir, "gse132465_counts_sparse.rds")
  if (!force && file.exists(cache_file)) return(readRDS(cache_file))
  umi_file <- file.path(data_dir, "GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz")
  ann_file <- file.path(data_dir, "GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz")
  if (!file.exists(umi_file) || !file.exists(ann_file)) stop("Missing GSE132465 UMI or annotation file.")
  ann <- as.data.table(read.delim(gzfile(ann_file), check.names=FALSE))
  setnames(ann, names(ann)[1], "cell_id")
  ann[, group := normalize_group(Class)]
  ann <- ann[group %in% c("Control", "CRC")]
  keep_file <- file.path(cache_dir, "gse132465_keep_cells.txt")
  h5_file <- file.path(cache_dir, "gse132465_counts_sparse_triplet.h5")
  genes_file <- file.path(cache_dir, "gse132465_genes.txt")
  barcodes_file <- file.path(cache_dir, "gse132465_barcodes.txt")
  stopifnot(nrow(ann)>0L, !anyDuplicated(ann$cell_id))
  writeLines(ann$cell_id, keep_file, useBytes = TRUE)
  if (force || !all(file.exists(c(h5_file, genes_file, barcodes_file)))) {
    py_cmd <- resolve_python_cmd()
    assert_python_modules(py_cmd)
    message("Building sparse cache for GSE132465 raw UMI matrix via Python stream: ", py_cmd)
    py_code <- paste(
      "import gzip, h5py, numpy as np",
      "import sys",
      "umi, keep_file, h5_file, genes_file, barcodes_file = sys.argv[1:]",
      "with open(keep_file, 'r', encoding='utf-8') as fh:",
      "    keep = [x.strip() for x in fh if x.strip()]",
      "keep_pos = {c: i for i, c in enumerate(keep)}",
      "with gzip.open(umi, 'rt', encoding='utf-8') as fh:",
      "    header = fh.readline().rstrip('\\n').split('\\t')",
      "    cells = header[1:]",
      "    selected = [(i, keep_pos[c]) for i, c in enumerate(cells) if c in keep_pos]",
      "    if len(selected) != len(keep) or len(cells) != len(set(cells)):",
      "        raise RuntimeError('Missing or duplicated cell IDs in matrix.')",
      "    selected.sort(key=lambda x: x[1])",
      "    src_idx = np.fromiter((x[0] for x in selected), dtype=np.int64)",
      "    keep_cells = [cells[i] for i, _ in selected]",
      "    use_all = src_idx.size == len(cells) and np.array_equal(src_idx, np.arange(len(cells), dtype=np.int64))",
      "    genes = []",
      "    chunk_target = 5000000",
      "    row_chunks = []",
      "    col_chunks = []",
      "    val_chunks = []",
      "    buffered = 0",
      "    written = 0",
      "    def flush(h5_handle):",
      "        global buffered, written",
      "        if not row_chunks:",
      "            return written",
      "        rows = np.concatenate(row_chunks)",
      "        cols = np.concatenate(col_chunks)",
      "        vals = np.concatenate(val_chunks)",
      "        n_new = rows.size",
      "        for key, arr in [('row', rows), ('col', cols), ('val', vals)]:",
      "            ds = h5_handle[key]",
      "            ds.resize((written + n_new,))",
      "            ds[written:written + n_new] = arr",
      "        row_chunks.clear()",
      "        col_chunks.clear()",
      "        val_chunks.clear()",
      "        return written + n_new",
      "    with h5py.File(h5_file, 'w') as h5:",
      "        h5.create_dataset('row', shape=(0,), maxshape=(None,), chunks=(1048576,), dtype='i4')",
      "        h5.create_dataset('col', shape=(0,), maxshape=(None,), chunks=(1048576,), dtype='i4')",
      "        h5.create_dataset('val', shape=(0,), maxshape=(None,), chunks=(1048576,), dtype='f4')",
      "        row_id = 0",
      "        for line in fh:",
      "            tab = line.find('\\t')",
      "            genes.append(line[:tab])",
      "            arr = np.fromstring(line[tab + 1:], sep='\\t', dtype=np.float32)",
      "            if arr.size != len(cells):",
      "                raise RuntimeError(f'Row length mismatch at row {row_id}: expected {len(cells)}, got {arr.size}')",
      "            sub = arr if use_all else arr[src_idx]",
      "            nz = np.flatnonzero(sub)",
      "            if nz.size:",
      "                row_chunks.append(np.full(nz.size, row_id, dtype=np.int32))",
      "                col_chunks.append(nz.astype(np.int32, copy=False))",
      "                val_chunks.append(sub[nz].astype(np.float32, copy=False))",
      "                buffered += int(nz.size)",
      "                if buffered >= chunk_target:",
      "                    written = flush(h5)",
      "                    buffered = 0",
      "            row_id += 1",
      "        written = flush(h5)",
      "        h5.create_dataset('shape', data=np.array([len(genes), len(keep_cells)], dtype=np.int64))",
      "with open(genes_file, 'w', encoding='utf-8') as fh: fh.write('\\n'.join(genes))",
      "with open(barcodes_file, 'w', encoding='utf-8') as fh: fh.write('\\n'.join(keep_cells))",
      sep = "\n"
    )
    py_script <- file.path(cache_dir, "build_gse132465_sparse_cache.py")
    writeLines(py_code, py_script, useBytes = TRUE)
    status <- tryCatch(
      system2(py_cmd, shQuote(c(py_script,umi_file,keep_file,h5_file,genes_file,barcodes_file)), stdout = TRUE, stderr = TRUE),
      error = function(e) structure(conditionMessage(e), status = 1L)
    )
    cat(paste(status, collapse = "\n"), sep = "\n")
    exit_status <- attr(status, "status")
    if (!is.null(exit_status) && isTRUE(exit_status != 0L)) {
      stop("Python sparse-cache conversion failed for GSE132465. Output:\n", paste(status, collapse = "\n"))
    }
    if (!all(file.exists(c(h5_file, genes_file, barcodes_file)))) {
      stop("Python sparse-cache conversion failed for GSE132465")
    }
  }
  keep_cells <- readLines(barcodes_file, warn = FALSE, encoding = "UTF-8")
  ann <- ann[match(keep_cells, cell_id)]
  mat <- load_sparse_triplet_h5(h5_file, genes_file, barcodes_file)
  obj <- list(mat = mat, meta = ann)
  saveRDS(obj, cache_file, compress = FALSE)
  obj
}
build_gse132465_object <- function(force = FALSE) {
  cache_file <- file.path(cache_dir, "gse132465_seurat_crc_normal.rds")
  if (!force && file.exists(cache_file)) return(readRDS(cache_file))
  raw_cache <- build_gse132465_sparse_cache(force = force)
  counts <- raw_cache$mat
  meta <- copy(raw_cache$meta)
  meta_df <- as.data.frame(meta[, .(Patient, Class, Sample, Cell_type, Cell_subtype, group)], row.names = meta$cell_id)
  obj <- CreateSeuratObject(counts = counts, meta.data = meta_df, min.cells = 3, min.features = 100)
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj <- subset(obj, subset = nFeature_RNA >= 100 & nFeature_RNA <= 8000 & percent.mt <= 25)
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 30, verbose = FALSE)
  obj <- RunUMAP(obj, dims = 1:20, n.neighbors = 20, min.dist = 0.3, verbose = FALSE)
  saveRDS(obj, cache_file, compress = FALSE)
  obj
}
embedding_dt <- function(obj, reduction = "umap") {
  red <- if (reduction %in% names(obj@reductions)) reduction else names(obj@reductions)[1]
  emb <- as.data.table(Embeddings(obj, reduction = red), keep.rownames = "cell_id")
  setnames(emb, setdiff(names(emb), "cell_id")[1:2], c("UMAP_1", "UMAP_2"))
  meta <- as.data.table(obj@meta.data, keep.rownames = "cell_id")
  merge(emb, meta, by = "cell_id")
}
build_feature_source <- function(obj, genes, group_col, celltype_col) {
  emb <- embedding_dt(obj)
  fetch <- FetchData(obj, vars = genes)
  dt <- as.data.table(fetch, keep.rownames = "cell_id")
  dt <- merge(emb[, .(cell_id, UMAP_1, UMAP_2, group = get(group_col), cell_type = get(celltype_col))], dt, by = "cell_id")
  melt(dt, id.vars = c("cell_id", "UMAP_1", "UMAP_2", "group", "cell_type"), measure.vars = genes, variable.name = "gene", value.name = "expression")
}
build_dotplot_source <- function(expr_long, celltype_var = "cell_type", group_var = "group") {
  expr_long[, .(
    mean_expression = mean(expression, na.rm = TRUE),
    pct_positive = mean(expression > 0, na.rm = TRUE),
    n_cells = .N
  ), by = c(group_var, celltype_var, "gene")]
}
build_violin_stats <- function(expr_long, group_levels = c("Control", "CRC"), celltype_var = "cell_type") {
  use <- expr_long[get("group") %in% group_levels]
  out <- use[, {
    p <- tryCatch(wilcox.test(expression ~ group)$p.value, error = function(e) NA_real_)
    data.table(
      n_control = sum(group == group_levels[1]),
      n_crc = sum(group == group_levels[2]),
      mean_control = mean(expression[group == group_levels[1]], na.rm = TRUE),
      mean_crc = mean(expression[group == group_levels[2]], na.rm = TRUE),
      pvalue = p
    )
  }, by = c(celltype_var, "gene")]
  out[, padj := p.adjust(pvalue, method = "BH")]
  out[, stars := p_to_stars(padj)]
  out
}
draw_gse132465 <- function(genes) {
  message("Plotting GSE132465")
  fig_dir <- file.path(step09_dir, "figures")
  tab_dir <- file.path(step09_dir, "tables")
  src_dir <- file.path(step09_dir, "source_data")
  obj <- build_gse132465_object(force=identical(Sys.getenv("CRC_REBUILD_CACHE"),"1"))
  meta_dt <- embedding_dt(obj)
  meta_dt[, group := factor(group, levels = c("Control", "CRC"))]
  meta_dt[, cell_type := clean_cell_type(Cell_type)]
  write_dt(meta_dt[,.(cells=.N),by=.(group,cell_type)],file.path(tab_dir,"GSE132465_group_counts.csv"))
  feature_genes <- intersect(genes, rownames(obj))
  expr_long <- build_feature_source(obj, feature_genes, "group", "Cell_type")
  dot_dt <- build_dotplot_source(expr_long)
  vln_stats <- build_violin_stats(expr_long)
  write_dt(dot_dt, file.path(src_dir, "Figure_S4B_summary.csv"))
  write_dt(vln_stats, file.path(src_dir, "Figure_S4B_statistics.csv"))
  meta_src <- copy(meta_dt)
  meta_src[, cell_type := factor(cell_type, levels = names(sort(table(cell_type), decreasing = TRUE)))]
  write_dt(meta_src[, .(UMAP_1, UMAP_2, group, cell_type)],
           file.path(src_dir, "Figure_4D_E_UMAP.csv"))
  p1 <- ggplot(meta_src, aes(UMAP_1, UMAP_2, colour = group)) +
    geom_point(size = 0.18, alpha = 0.70) +
    scale_colour_manual(values = c(Control = pal[["control"]], CRC = pal[["crc"]])) +
    labs(title = "GSE132465 normal versus CRC single-cell landscape", subtitle = "Author-annotated CRC and normal mucosa cells", x = "UMAP 1", y = "UMAP 2", colour = NULL) +
    theme(legend.position = "top")
  save_plot_pdf_png(p1, file.path(fig_dir, "Figure_4E_tissue"), 135, 115)
  ensure_pdf_png_pair(file.path(fig_dir, "Figure_4E_tissue"))
  type_levels <- names(sort(table(meta_src$cell_type), decreasing = TRUE))
  type_cols <- celltype_palette(type_levels)
  p2 <- ggplot(meta_src, aes(UMAP_1, UMAP_2, colour = cell_type)) +
    geom_point(size = 0.18, alpha = 0.72) +
    scale_colour_manual(values = type_cols) +
    labs(title = "GSE132465 cell-type annotation", subtitle = "Author annotation used for formal CRC-normal single-cell analysis", x = "UMAP 1", y = "UMAP 2", colour = NULL) +
    theme(legend.position = "right")
  save_plot_pdf_png(p2, file.path(fig_dir, "Figure_4D_lineage"), 165, 125)
  ensure_pdf_png_pair(file.path(fig_dir, "Figure_4D_lineage"))
  dot_plot_dt <- dot_dt[group %in% c("Control", "CRC")]
  top_types <- dot_plot_dt[, .(signal = sum(mean_expression * pct_positive, na.rm = TRUE)), by = cell_type][order(-signal)][seq_len(min(10, .N)), cell_type]
  dot_plot_dt <- dot_plot_dt[cell_type %in% top_types]
  dot_plot_dt[, cell_type := factor(cell_type, levels = rev(top_types))]
  vln_dt <- expr_long[group %in% c("Control", "CRC") & cell_type %in% top_types]
  vln_stats <- merge(vln_stats, vln_dt[, .(y_pos = max(expression, na.rm = TRUE) * 1.05), by = .(cell_type, gene)], by = c("cell_type", "gene"), all.x = TRUE)
  p6 <- ggplot(vln_dt, aes(group, expression, fill = group)) +
    geom_violin(scale = "width", width = 0.76, alpha = 0.72, colour = NA) +
    geom_boxplot(width = 0.18, outlier.shape = NA, linewidth = 0.22) +
    geom_text(data = as.data.frame(vln_stats), aes(x = 1.5, y = y_pos, label = stars), inherit.aes = FALSE, size = 2.4, fontface = "bold") +
    facet_grid(cell_type ~ gene, scales = "free_y") +
    scale_fill_manual(values = c(Control = pal[["control"]], CRC = pal[["crc"]])) +
    labs(title = "GSE132465 expression by lineage", subtitle = "Stars denote BH-adjusted P values", x = NULL, y = "Normalized expression") +
    theme(legend.position = "none")
  save_plot_pdf_png(p6, file.path(fig_dir, "Figure_S4B_violin"), 183, 185)
  ensure_pdf_png_pair(file.path(fig_dir, "Figure_S4B_violin"))
  invisible(NULL)
}
draw_gse132465(c("GCG", "NR3C2", "COL11A1", "ADH1B", "TPH1"))
