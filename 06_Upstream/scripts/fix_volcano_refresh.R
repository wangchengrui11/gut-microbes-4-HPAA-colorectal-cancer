options(stringsAsFactors = FALSE, scipen = 999, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args) >= 1) normalizePath(args[[1]], winslash = "/", mustWork = TRUE) else normalizePath(getwd(), winslash = "/", mustWork = TRUE)
required <- c("data.table", "ggplot2", "ggrepel", "ragg")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
library(data.table)
library(ggplot2)
base_dir <- file.path(project_dir, "results_formal_20260628")
step_dir <- file.path(base_dir, "06_bulk_transcriptomics")
fig_dir <- file.path(step_dir, "figures")
src_dir <- file.path(step_dir, "source_data")
tab_dir <- file.path(step_dir, "tables")
pal <- c(
  crc = "#C54845",
  blue = "#3B6FB6",
  neutral_dark = "#2B2B2B",
  neutral_mid = "#7A7A7A",
  neutral_light = "#D9D9DE"
)
theme_set(
  theme_classic(base_size = 7, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.30, colour = "black"),
      axis.text = element_text(size = 6.55, colour = "black"),
      axis.title = element_text(size = 7),
      legend.title = element_blank(),
      legend.text = element_text(size = 6.4),
      legend.position = "top",
      legend.key.height = unit(3.5, "mm"),
      legend.key.width = unit(3.5, "mm"),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.margin = margin(4, 5, 4, 5),
      panel.grid = element_blank()
    )
)
save_plot_pdf_png <- function(plot, stem, width_mm = 183, height_mm = 120, dpi = 600) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = width_in, height = height_in, family = "Arial")
  print(plot)
  invisible(dev.off())
  ragg::agg_png(paste0(stem, ".png"), width = width_in, height = height_in, units = "in", res = dpi, background = "white")
  print(plot)
  invisible(dev.off())
}
de_path <- file.path(tab_dir, "merged_CRC_vs_Control_DEGs_20260628.csv")
rule_path <- file.path(tab_dir, "merged_DEG_threshold_selection_20260628.csv")
overlap_path <- file.path(tab_dir, "metabolite_target_related_crc_genes_20260628.csv")
hub_path <- file.path(base_dir, "08_machine_learning_hub_genes", "tables", "step08_final_hub_genes_20260628.csv")
de <- fread(de_path)
rule <- fread(rule_path)[selected == TRUE][1]
overlap <- fread(overlap_path)
hub_genes <- if (file.exists(hub_path)) fread(hub_path)$gene else character()
if (!nrow(rule)) stop("No selected DEG threshold rule in: ", rule_path)
if (!is.na(rule$max_rank)) {
  selected <- de[order(adj.P.Val, -abs(logFC))][seq_len(min(rule$max_rank, .N)), gene]
  de[, sig := fifelse(gene %in% selected & logFC > 0, "Up in CRC",
    fifelse(gene %in% selected & logFC < 0, "Down in CRC", "NS"))]
} else {
  de[, sig := fifelse(adj.P.Val < rule$fdr & logFC >= rule$effect, "Up in CRC",
    fifelse(adj.P.Val < rule$fdr & logFC <= -rule$effect, "Down in CRC", "NS"))]
}
y_cap <- 50
de[, sig := factor(sig, levels = c("Down in CRC", "NS", "Up in CRC"))]
de[, neg_log10_fdr_raw := -log10(pmax(adj.P.Val, .Machine$double.xmin))]
de[, neg_log10_fdr_plot := pmin(neg_log10_fdr_raw, y_cap)]
de[, capped_y := neg_log10_fdr_raw > y_cap]
top_target_genes <- overlap[order(-support_score, adj.P.Val, -abs(logFC))][seq_len(min(7, .N)), gene]
label_genes <- unique(c(hub_genes, top_target_genes))
de[, label_group := fifelse(gene %in% label_genes, "labelled", "unlabelled")]
lab <- de[label_group == "labelled"][order(-abs(logFC), adj.P.Val)][seq_len(min(10, .N))]
source_cols <- c(
  "gene", "comparison", "effect_type", "direction", "logFC", "AveExpr", "t",
  "P.Value", "adj.P.Val", "B", "sig", "neg_log10_fdr_raw",
  "neg_log10_fdr_plot", "capped_y", "label_group"
)
fwrite(de[, ..source_cols], file.path(src_dir, "F06_03_merged_volcano_source_data.csv"))
p <- ggplot(de, aes(logFC, neg_log10_fdr_plot)) +
  geom_point(data = de[sig == "NS" & capped_y == FALSE], aes(colour = sig), size = 0.36, alpha = 0.30) +
  geom_point(data = de[sig != "NS" & capped_y == FALSE], aes(colour = sig), size = 0.54, alpha = 0.58) +
  geom_point(data = de[capped_y == TRUE], aes(colour = sig), shape = 17, size = 0.78, alpha = 0.72) +
  ggrepel::geom_text_repel(
    data = lab,
    aes(label = gene),
    size = 2.15,
    min.segment.length = 0,
    box.padding = 0.24,
    point.padding = 0.12,
    segment.size = 0.15,
    segment.alpha = 0.72,
    colour = pal[["neutral_dark"]],
    show.legend = FALSE,
    max.overlaps = Inf
  ) +
  scale_colour_manual(values = c("Down in CRC" = pal[["blue"]], "NS" = pal[["neutral_light"]], "Up in CRC" = pal[["crc"]])) +
  scale_y_continuous(limits = c(0, y_cap + 2), breaks = seq(0, y_cap, 20), expand = expansion(mult = c(0.01, 0.03))) +
  labs(
    x = "Standardized effect (CRC vs control)",
    y = paste0("-log10 FDR (capped at ", y_cap, ")"),
    colour = NULL
  )
if (!is.na(rule$effect)) {
  p <- p +
    geom_vline(xintercept = c(-rule$effect, rule$effect), linewidth = 0.24, linetype = 2, colour = pal[["neutral_mid"]]) +
    geom_hline(yintercept = -log10(rule$fdr), linewidth = 0.24, linetype = 2, colour = pal[["neutral_mid"]])
}
save_plot_pdf_png(p, file.path(fig_dir, "F06_03_merged_CRC_vs_Control_volcano"), 183, 120)
qc <- data.table(
  figure = "F06_03_merged_CRC_vs_Control_volcano",
  n_genes = nrow(de),
  n_up = de[sig == "Up in CRC", .N],
  n_down = de[sig == "Down in CRC", .N],
  n_ns = de[sig == "NS", .N],
  y_cap = y_cap,
  n_capped = de[capped_y == TRUE, .N],
  n_labels = nrow(lab),
  labels = paste(lab$gene, collapse = ";")
)
fwrite(qc, file.path(src_dir, "F06_03_merged_volcano_display_qc_20260628.csv"))
message("Refreshed F06_03 volcano without title/subtitle; source data keeps raw and capped y values.")
