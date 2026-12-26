# Bulk transcriptomes and individual expression plots. Requires the external step 06 loader.
options(stringsAsFactors = FALSE, scipen = 999, warn = 1, timeout = 3600)
args <- commandArgs(trailingOnly = TRUE)
project_dir_arg <- if (length(args) >= 1) normalizePath(args[[1]], mustWork = TRUE) else getwd()
mode_arg <- "06"
base_script <- file.path(project_dir_arg, "scripts", "run_crc_formal_steps_06_08.R")
if (!file.exists(base_script)) stop("Missing base script: ", base_script)
base_lines <- readLines(base_script, warn = FALSE)
entry <- grep("^tcga <- load_tcga_expression\\(\\)", base_lines)[1]
if (is.na(entry)) stop("Could not locate base-script execution entry.")
prefix <- paste(base_lines[seq_len(entry - 1)], collapse = "\n")
eval(parse(text = prefix), envir = .GlobalEnv)
run_mode <- mode_arg
date_tag_env <- Sys.getenv("CRC_DATE_TAG", unset = "")
if (nzchar(date_tag_env)) date_tag <- date_tag_env
strip_plot_titles <- function(plot) {
  p <- plot + ggplot2::labs(title = NULL, subtitle = NULL, caption = NULL)
    p + ggplot2::theme(
      plot.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),
      plot.caption = ggplot2::element_blank()
    )
}
save_plot_pdf_png <- function(plot, stem, width_mm = 183, height_mm = 120, dpi = 600) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  plot <- strip_plot_titles(plot)
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = width_in, height = height_in, family = "Arial")
  print(plot)
  invisible(dev.off())
  ragg::agg_png(paste0(stem, ".png"), width = width_in, height = height_in, units = "in", res = dpi, background = "white")
  print(plot)
  invisible(dev.off())
}
if (!requireNamespace("sva", quietly = TRUE)) {
  message("Package sva is not installed; batch correction will use limma::removeBatchEffect.")
}
row_zscore <- function(mat) {
  z <- t(scale(t(mat)))
  z[!is.finite(z)] <- 0
  z
}
row_vars <- function(mat) {
  rowMeans((mat - rowMeans(mat, na.rm = TRUE))^2, na.rm = TRUE)
}
prepare_merged_transcriptome <- function(tcga, gse39582, gse41258) {
  objs <- list(TCGA_COAD = tcga, GSE39582 = gse39582, GSE41258 = gse41258)
  common_genes <- Reduce(intersect, lapply(objs, function(x) rownames(x$mat)))
  common_genes <- sort(unique(common_genes[is_gene_symbol_like(common_genes)]))
  if (length(common_genes) < 5000) {
    stop("Too few common genes for merged transcriptome: ", length(common_genes))
  }
  mats_raw <- list()
  mats_z <- list()
  metas <- list()
  for (nm in names(objs)) {
    obj <- objs[[nm]]
    meta <- copy(obj$meta[group %in% c("Control", "CRC")])
    mat <- obj$mat[common_genes, meta$sample_id, drop = FALSE]
    meta <- meta[match(colnames(mat), sample_id)]
    meta[, dataset := nm]
    meta[, platform := obj$platform]
    meta[, merged_sample_id := paste(dataset, sample_id, sep = "__")]
    colnames(mat) <- meta$merged_sample_id
    mats_raw[[nm]] <- mat
    mats_z[[nm]] <- row_zscore(mat)
    metas[[nm]] <- meta[, .(merged_sample_id, sample_id, dataset, platform, group)]
  }
  raw_mat <- do.call(cbind, mats_raw)
  z_mat <- do.call(cbind, mats_z)
  meta <- rbindlist(metas, fill = TRUE)
  meta[, group := factor(group, levels = c("Control", "CRC"))]
  meta[, dataset := factor(dataset, levels = names(objs))]
  meta <- meta[match(colnames(z_mat), merged_sample_id)]
  design_batch <- model.matrix(~ group, data = meta)
  batch_corrected <- if (requireNamespace("sva", quietly = TRUE)) {
    tryCatch(
      sva::ComBat(
        dat = raw_mat,
        batch = meta$dataset,
        mod = design_batch,
        par.prior = TRUE,
        prior.plots = FALSE
      ),
      error = function(e) {
        message("ComBat failed; using limma::removeBatchEffect: ", conditionMessage(e))
        limma::removeBatchEffect(raw_mat, batch = meta$dataset, design = design_batch)
      }
    )
  } else {
    limma::removeBatchEffect(raw_mat, batch = meta$dataset, design = design_batch)
  }
  batch_corrected <- as.matrix(batch_corrected)
  rownames(batch_corrected) <- rownames(raw_mat)
  colnames(batch_corrected) <- colnames(raw_mat)
  list(
    common_genes = common_genes,
    raw_mat = raw_mat,
    z_mat = z_mat,
    batch_corrected_mat = batch_corrected,
    meta = meta
  )
}
pca_table <- function(mat, meta, stage) {
  vars <- row_vars(mat)
  genes <- rownames(mat)[order(vars, decreasing = TRUE)]
  genes <- genes[seq_len(min(5000, length(genes)))]
  pc <- prcomp(t(mat[genes, , drop = FALSE]), center = TRUE, scale. = FALSE)
  var_exp <- (pc$sdev^2) / sum(pc$sdev^2)
  dt <- as.data.table(pc$x[, seq_len(min(5, ncol(pc$x))), drop = FALSE], keep.rownames = "merged_sample_id")
  dt <- merge(dt, meta, by = "merged_sample_id", all.x = TRUE)
  dt[, pca_stage := stage]
  attr(dt, "pc1_var") <- var_exp[1]
  attr(dt, "pc2_var") <- var_exp[2]
  dt
}
plot_merged_pca <- function(pca_dt, title = NULL) {
  pc1 <- attr(pca_dt, "pc1_var")
  pc2 <- attr(pca_dt, "pc2_var")
  ggplot(pca_dt, aes(PC1, PC2, colour = dataset, shape = group)) +
    stat_ellipse(aes(group = interaction(dataset, group)), linewidth = 0.25, alpha = 0.35, show.legend = FALSE) +
    geom_point(size = 1.35, alpha = 0.82, stroke = 0.18) +
    scale_colour_manual(values = c(TCGA_COAD = pal[["crc"]], GSE39582 = pal[["blue"]], GSE41258 = pal[["teal"]])) +
    scale_shape_manual(values = c(Control = 21, CRC = 16)) +
    labs(
      x = paste0("PC1 (", sprintf("%.1f", pc1 * 100), "%)"),
      y = paste0("PC2 (", sprintf("%.1f", pc2 * 100), "%)"),
      colour = "Dataset",
      shape = "Group"
    ) +
    theme(legend.position = "right")
}
run_merged_limma_de <- function(merged) {
  meta <- copy(merged$meta)
  meta[, group := factor(group, levels = c("Control", "CRC"))]
  meta[, dataset := factor(dataset)]
  design <- model.matrix(~ dataset + group, data = meta)
  expr <- merged$raw_mat[, meta$merged_sample_id, drop = FALSE]
  fit <- limma::lmFit(expr, design)
  fit <- limma::eBayes(fit)
  de <- as.data.table(limma::topTable(fit, coef = "groupCRC", number = Inf, sort.by = "P"), keep.rownames = "gene")
  de[, comparison := "Merged_CRC_vs_Control"]
  de[, effect_type := "merged_log_expression_effect_adjusted_for_dataset"]
  de[, direction := fifelse(logFC > 0, "Up in CRC", "Up in Control")]
  setcolorder(de, c("gene", "comparison", "effect_type", "direction", setdiff(names(de), c("gene", "comparison", "effect_type", "direction"))))
  de
}
select_merged_deg_rule <- function(de, target_genes, min_overlap = 10L) {
  rules <- data.table(
    rule_id = c("primary", "relaxed_fdr10_logfc035", "relaxed_fdr10_logfc025", "relaxed_fdr20_logfc025", "relaxed_fdr25_logfc020"),
    fdr = c(0.05, 0.10, 0.10, 0.20, 0.25),
    effect = c(0.50, 0.35, 0.25, 0.25, 0.20),
    rule = c(
      "BH FDR<0.05 and |log2 fold change|>=0.50",
      "BH FDR<0.10 and |log2 fold change|>=0.35",
      "BH FDR<0.10 and |log2 fold change|>=0.25",
      "BH FDR<0.20 and |log2 fold change|>=0.25",
      "BH FDR<0.25 and |log2 fold change|>=0.20"
    )
  )
  de_rank <- copy(de)[order(adj.P.Val, -abs(logFC))]
  rules[, `:=`(n_deg = 0L, n_target_overlap = 0L, selected = FALSE)]
  for (i in seq_len(nrow(rules))) {
    genes <- de[adj.P.Val < rules$fdr[i] & abs(logFC) >= rules$effect[i], gene]
    rules$n_deg[i] <- length(unique(genes))
    rules$n_target_overlap[i] <- length(intersect(unique(genes), target_genes))
  }
  idx <- which(rules$n_target_overlap >= min_overlap)[1]
  if (is.na(idx)) idx <- which.max(rules$n_target_overlap)
  rules$selected[idx] <- TRUE
  chosen <- rules[idx]
  genes <- de[adj.P.Val < chosen$fdr & abs(logFC) >= chosen$effect, gene]
  list(rules = rules, chosen = chosen, deg_genes = unique(genes))
}
make_merged_volcano_data <- function(de, chosen_rule, label_genes = character(), y_cap = 50) {
  d <- copy(de)
  d[, sig := fifelse(adj.P.Val < chosen_rule$fdr & logFC >= chosen_rule$effect, "Up in CRC",
    fifelse(adj.P.Val < chosen_rule$fdr & logFC <= -chosen_rule$effect, "Down in CRC", "NS"))]
  d[, sig := factor(sig, levels = c("Down in CRC", "NS", "Up in CRC"))]
  d[, neg_log10_fdr_raw := -log10(pmax(adj.P.Val, .Machine$double.xmin))]
  d[, neg_log10_fdr_plot := pmin(neg_log10_fdr_raw, y_cap)]
  d[, capped_y := neg_log10_fdr_raw > y_cap]
  d[, label_group := fifelse(gene %in% label_genes, "labelled", "unlabelled")]
  d[]
}
plot_merged_volcano <- function(volcano_dt, chosen_rule, y_cap = 50) {
  d <- copy(volcano_dt)
  if (!all(c("sig", "neg_log10_fdr_raw", "neg_log10_fdr_plot", "capped_y", "label_group") %in% names(d))) {
    d <- make_merged_volcano_data(d, chosen_rule, y_cap = y_cap)
  }
  lab <- d[label_group == "labelled"][order(-abs(logFC), adj.P.Val)][seq_len(min(10, .N))]
  p <- ggplot(d, aes(logFC, neg_log10_fdr_plot)) +
    geom_point(data = d[sig == "NS" & capped_y == FALSE], aes(colour = sig), size = 0.38, alpha = 0.30) +
    geom_point(data = d[sig != "NS" & capped_y == FALSE], aes(colour = sig), size = 0.56, alpha = 0.60) +
    geom_point(data = d[capped_y == TRUE], aes(colour = sig), shape = 17, size = 0.74, alpha = 0.70) +
    ggrepel::geom_text_repel(
      data = lab,
      aes(label = gene),
      size = 2.15,
      min.segment.length = 0,
      box.padding = 0.24,
      point.padding = 0.12,
      segment.size = 0.15,
      segment.alpha = 0.72,
      show.legend = FALSE,
      max.overlaps = Inf
    ) +
    scale_colour_manual(values = c("Down in CRC" = pal[["blue"]], "NS" = pal[["neutral_light"]], "Up in CRC" = pal[["crc"]])) +
    scale_y_continuous(limits = c(0, y_cap + 2), breaks = seq(0, y_cap, 20), expand = expansion(mult = c(0.01, 0.03))) +
    labs(
      x = "Log2 fold change (CRC vs control)",
      y = paste0("-log10 FDR (capped at ", y_cap, ")"),
      colour = NULL
    ) +
    theme(
      legend.position = "top",
      plot.title = element_blank(),
      plot.subtitle = element_blank()
    )
  p <- p +
    geom_vline(xintercept = c(-chosen_rule$effect, chosen_rule$effect), linewidth = 0.24, linetype = 2, colour = pal[["neutral_mid"]]) +
    geom_hline(yintercept = -log10(chosen_rule$fdr), linewidth = 0.24, linetype = 2, colour = pal[["neutral_mid"]])
  p
}
build_merged_heatmap <- function(mat, meta, de, chosen_rule, top_n = 40) {
  ranked <- copy(de)[order(adj.P.Val, -abs(logFC))]
  sig <- de[adj.P.Val < chosen_rule$fdr & abs(logFC) >= chosen_rule$effect][order(adj.P.Val, -abs(logFC))]
  if (!nrow(sig)) sig <- ranked
  up <- sig[logFC > 0][seq_len(min(ceiling(top_n / 2), .N))]
  down <- sig[logFC < 0][seq_len(min(floor(top_n / 2), .N))]
  genes <- unique(c(up$gene, down$gene))
  if (length(genes) < top_n) genes <- unique(c(genes, ranked$gene))[seq_len(min(top_n, nrow(ranked)))]
  genes <- intersect(genes, rownames(mat))
  hm <- row_zscore(mat[genes, meta$merged_sample_id, drop = FALSE])
  row_summary <- de[match(genes, gene), .(gene, log2_fold_change = logFC, FDR = adj.P.Val, direction)]
  source_matrix <- as.data.table(hm, keep.rownames = "gene")
  source_annotation <- copy(meta)
  block_levels <- c(
    "Control / TCGA_COAD", "Control / GSE39582", "Control / GSE41258",
    "CRC / TCGA_COAD", "CRC / GSE39582", "CRC / GSE41258"
  )
  column_block <- paste(as.character(meta$group), as.character(meta$dataset), sep = " / ")
  block_levels <- block_levels[block_levels %in% column_block]
  column_split <- factor(column_block, levels = block_levels)
  source_annotation[, heatmap_column_block := as.character(column_split)]
  source_annotation[, heatmap_column_block_order := match(heatmap_column_block, block_levels)]
  ha <- ComplexHeatmap::HeatmapAnnotation(
    Group = meta$group,
    Dataset = meta$dataset,
    col = list(
      Group = c(Control = pal[["control"]], CRC = pal[["crc"]]),
      Dataset = c(TCGA_COAD = pal[["crc"]], GSE39582 = pal[["blue"]], GSE41258 = pal[["teal"]])
    ),
    annotation_name_gp = grid::gpar(fontsize = 6.2, fontface = "bold")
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
    show_column_names = FALSE,
    show_row_names = TRUE,
    row_names_gp = grid::gpar(fontsize = 6.0),
    column_title = rep("", length(block_levels)),
    column_title_gp = grid::gpar(fontsize = 8.0, fontface = "bold"),
    heatmap_legend_param = list(title_gp = grid::gpar(fontsize = 6.2, fontface = "bold"), labels_gp = grid::gpar(fontsize = 5.8)),
    border = TRUE
  )
  list(
    draw_fun = function() ComplexHeatmap::draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right"),
    source_matrix = source_matrix,
    source_annotation = source_annotation,
    row_summary = row_summary
  )
}
run_step06_merged <- function(tcga, gse39582, gse41258, targets) {
  message("Running formal step06 merged transcriptome")
  fig_dir <- file.path(step06_dir, "figures")
  tab_dir <- file.path(step06_dir, "tables")
  src_dir <- file.path(step06_dir, "source_data")
  merged <- prepare_merged_transcriptome(tcga, gse39582, gse41258)
  de <- run_merged_limma_de(merged)
  target_genes <- unique(targets$genes)
  rule <- select_merged_deg_rule(de, target_genes, min_overlap = 10L)
  deg_dt <- de[gene %in% rule$deg_genes][order(adj.P.Val, -abs(logFC))]
  overlap_dt <- merge(deg_dt[gene %in% target_genes], targets$summary, by.x = "gene", by.y = "gene_symbol", all.x = TRUE)
  overlap_dt <- overlap_dt[order(-support_score, adj.P.Val, -abs(logFC))]
  id_qc <- data.table(
    table = c("merged_common_gene_matrix", "merged_DEG_table", "metabolite_target_related_crc_genes"),
    n = c(length(merged$common_genes), nrow(de), nrow(overlap_dt)),
    probe_like_n = c(sum(is_affy_probe_id(merged$common_genes)), sum(is_affy_probe_id(de$gene)), sum(is_affy_probe_id(overlap_dt$gene))),
    ensembl_like_n = c(sum(grepl("^ENSG", merged$common_genes)), sum(grepl("^ENSG", de$gene)), sum(grepl("^ENSG", overlap_dt$gene))),
    empty_gene_n = c(sum(is.na(merged$common_genes) | merged$common_genes == ""), sum(is.na(de$gene) | de$gene == ""), sum(is.na(overlap_dt$gene) | overlap_dt$gene == ""))
  )
  dims <- rbindlist(list(
    data.table(matrix = "raw_common_gene_log_expression", genes = nrow(merged$raw_mat), samples = ncol(merged$raw_mat)),
    data.table(matrix = "within_dataset_zscore", genes = nrow(merged$z_mat), samples = ncol(merged$z_mat)),
    data.table(matrix = "batch_corrected_log_expression", genes = nrow(merged$batch_corrected_mat), samples = ncol(merged$batch_corrected_mat))
  ))
  counts <- merged$meta[, .N, by = .(dataset, group)][order(dataset, group)]
  setnames(counts, "N", "n")
  write_dt(merged$meta, file.path(tab_dir, paste0("merged_transcriptome_sample_metadata_", date_tag, ".csv")))
  write_dt(dims, file.path(tab_dir, paste0("merged_transcriptome_matrix_dimensions_", date_tag, ".csv")))
  write_dt(counts, file.path(tab_dir, paste0("merged_transcriptome_group_counts_", date_tag, ".csv")))
  write_dt(id_qc, file.path(tab_dir, paste0("merged_transcriptome_id_qc_", date_tag, ".csv")))
  write_dt(de, file.path(tab_dir, paste0("merged_CRC_vs_Control_DEGs_", date_tag, ".csv")))
  write_dt(rule$rules, file.path(tab_dir, paste0("merged_DEG_threshold_selection_", date_tag, ".csv")))
  write_dt(deg_dt, file.path(tab_dir, paste0("merged_selected_CRC_DEGs_", date_tag, ".csv")))
  write_dt(overlap_dt, file.path(tab_dir, paste0("metabolite_target_related_crc_genes_", date_tag, ".csv")))
  pca_pre <- pca_table(merged$raw_mat, merged$meta, "pre_batch")
  pca_post <- pca_table(merged$batch_corrected_mat, merged$meta, "post_batch")
  write_dt(pca_pre, file.path(src_dir, "F06_01_merged_pre_batch_PCA_source_data.csv"))
  write_dt(pca_post, file.path(src_dir, "F06_02_merged_post_batch_PCA_source_data.csv"))
  save_plot_pdf_png(plot_merged_pca(pca_pre), file.path(fig_dir, "F06_01_merged_pre_batch_PCA"), 150, 115)
  save_plot_pdf_png(plot_merged_pca(pca_post), file.path(fig_dir, "F06_02_merged_post_batch_PCA"), 150, 115)
  hub_genes_for_volcano <- character()
  top_target_genes <- overlap_dt[order(-support_score, adj.P.Val, -abs(logFC))][seq_len(min(7, .N)), gene]
  volcano_label_genes <- unique(c(hub_genes_for_volcano, top_target_genes))
  volcano_dt <- make_merged_volcano_data(de, rule$chosen, label_genes = volcano_label_genes)
  write_dt(volcano_dt, file.path(src_dir, "F06_03_merged_volcano_source_data.csv"))
  save_plot_pdf_png(plot_merged_volcano(volcano_dt, rule$chosen), file.path(fig_dir, "F06_03_merged_CRC_vs_Control_volcano"), 183, 120)
  hm <- build_merged_heatmap(merged$batch_corrected_mat, merged$meta, de, rule$chosen, top_n = 40)
  write_dt(hm$source_matrix, file.path(src_dir, "F06_04_merged_heatmap_matrix_source_data.csv"))
  write_dt(hm$source_annotation, file.path(src_dir, "F06_04_merged_heatmap_annotation_source_data.csv"))
  write_dt(hm$row_summary, file.path(src_dir, "F06_04_merged_heatmap_gene_summary_source_data.csv"))
  save_draw_pdf_png(hm$draw_fun, file.path(fig_dir, "F06_04_merged_top40_DEG_heatmap"), 183, 150)
  list(merged = merged, de = de, deg_dt = deg_dt, rule = rule, overlap_dt = overlap_dt, targets = targets)
}
tcga <- load_tcga_expression()
gse39582 <- load_gse39582_expression()
gse41258 <- load_gse41258_expression()
targets <- load_target_summary()
  step06_res <- run_step06_merged(tcga, gse39582, gse41258, targets)
  message("Formal merged step06 completed")
  message("Step06 merged DEGs: ", nrow(step06_res$deg_dt))
  message("Step06 metabolite-related CRC genes: ", nrow(step06_res$overlap_dt))
