# Run from the repository root with an external project directory:
# Rscript --vanilla Figure1/main_integrated_multiomics.R PROJECT 01
# Rscript --vanilla Figure1/main_integrated_multiomics.R PROJECT 03
# 01 expects PROJECT/0.data/01_metagenomics/<cohort>/ with
# <cohort>_relative_abundance.csv and <cohort>_colData.csv for both
# YuJ_2015 and ZellerG_2014. 03 expects the MTBLS8090 sample sheet and
# both v2 MAFs under PROJECT/0.data/02_metabolomics/MetaboLights/MTBLS8090/.
# Output is written under PROJECT/results_formal_20260628/.
# The Draw_Figure scripts can be run independently using the included CSVs.
# Fig. 1A,B,E,F and S1B (01) or Fig. 2A-D (03). External data required.
options(stringsAsFactors = FALSE, scipen = 999, warn = 1, timeout = 7200)
args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args) >= 1) normalizePath(args[[1]], mustWork = TRUE) else getwd()
run_mode <- if (length(args) >= 2) args[[2]] else stop("Choose 01 or 03")
data_dir <- file.path(project_dir, "0.data")
formal_dir <- file.path(project_dir, "results_formal_20260628")
date_tag <- format(Sys.Date(), "%Y%m%d")
step_dirs <- c("01"="01_microbiome","03"="03_crc_metabolomics")
if (!run_mode %in% names(step_dirs)) stop("Choose 01 or 03")
for (d in file.path(formal_dir, step_dirs[run_mode])) {
  dir.create(file.path(d, "figures"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(d, "tables"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(d, "source_data"), recursive = TRUE, showWarnings = FALSE)
}
required <- c("data.table","ggplot2","ragg")
if (run_mode == "01") required <- c(required,"vegan","SummarizedExperiment","lefser")
if (run_mode == "03") required <- c(required,"ropls")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required R packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
set.seed(20260628)
pal <- c(
  control = "#3F3F46",
  crc = "#C54845",
  blue = "#3B6FB6",
  neutral_mid = "#7A7A7A",
  neutral_light = "#D9D9DE"
)
microbe_group_cols <- c(Control = "#4E7591", CRC = "#C96D5B")
microbe_group_fills <- c(Control = "#BFD2DF", CRC = "#E7B2A3")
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
      plot.subtitle = element_text(size = base_size - 0.1, colour = "#4D4D4D", hjust = 0),
      plot.caption = element_text(size = base_size - 1.0, colour = "#666666", hjust = 0),
      plot.margin = margin(4, 5, 4, 5),
      legend.key.height = unit(3.5, "mm"),
      legend.key.width = unit(3.5, "mm"),
      panel.grid = element_blank()
    )
}
theme_set(theme_pub())
`%||%` <- function(x, y) if (is.null(x)) y else x
step_path <- function(step, subdir, filename = NULL) {
  p <- file.path(formal_dir, step_dirs[[step]], subdir)
  if (is.null(filename)) p else file.path(p, filename)
}
write_dt <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  fwrite(as.data.table(x), path)
}
save_plot_pdf_png <- function(plot, stem, width_mm = 183, height_mm = 120, dpi = 600) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = w, height = h, family = "Arial")
  print(plot)
  invisible(dev.off())
  ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "in", res = dpi, background = "white")
  print(plot)
  invisible(dev.off())
}
empty_plot <- function(label, title = NULL) {
  ggplot() +
    annotate("label", x = 0, y = 0, label = label, size = 2.4, label.size = 0.25, fill = "white") +
    labs(title = title %||% NULL) +
    theme_void(base_family = "Arial")
}
p_to_stars <- function(p) {
  out <- rep("ns", length(p))
  out[is.na(p)] <- ""
  out[!is.na(p) & p <= 0.05] <- "*"
  out[!is.na(p) & p <= 0.01] <- "**"
  out[!is.na(p) & p <= 0.001] <- "***"
  out[!is.na(p) & p <= 1e-4] <- "****"
  out
}
clean_taxon <- function(x) {
  y <- as.character(x)
  y <- sub(".*\\|", "", y)
  y <- sub("^[a-z]__", "", y)
  y <- gsub("_", " ", y)
  y[y == "" | is.na(y)] <- as.character(x)[y == "" | is.na(y)]
  y
}
impute_row_median <- function(mat) {
  mat <- as.matrix(mat)
  for (i in seq_len(nrow(mat))) {
    miss <- !is.finite(mat[i, ])
    if (any(miss)) {
      med <- suppressWarnings(median(mat[i, ], na.rm = TRUE))
      if (!is.finite(med)) med <- 0
      mat[i, miss] <- med
    }
  }
  mat
}
collapse_duplicate_rows <- function(mat) {
  rn <- rownames(mat)
  keep <- !is.na(rn) & rn != ""
  mat <- mat[keep, , drop = FALSE]
  rn <- rownames(mat)
  if (!anyDuplicated(rn)) return(mat)
  idx <- split(seq_len(nrow(mat)), rn)
  out <- t(vapply(idx, function(ii) colMeans(mat[ii, , drop = FALSE], na.rm = TRUE), numeric(ncol(mat))))
  colnames(out) <- colnames(mat)
  out[!is.finite(out)] <- NA_real_
  out
}
plot_alpha_box <- function(alpha_dt, title) {
  d <- copy(alpha_dt)
  d[, group := factor(group, levels = c("Control", "CRC"))]
  long <- melt(
    d,
    id.vars = intersect(c("sample_id", "group", "dataset"), names(d)),
    measure.vars = c("shannon", "simpson"),
    variable.name = "metric",
    value.name = "value"
  )
  long[, metric := factor(metric, levels = c("shannon", "simpson"), labels = c("Shannon", "Simpson"))]
  tests <- long[, {
    p <- tryCatch(wilcox.test(value ~ group)$p.value, error = function(e) NA_real_)
    ymax <- suppressWarnings(max(value, na.rm = TRUE))
    ymin <- suppressWarnings(min(value, na.rm = TRUE))
    pad <- if (is.finite(ymax - ymin) && (ymax - ymin) > 0) (ymax - ymin) * 0.08 else abs(ymax) * 0.08 + 0.02
    data.table(p_value = p, p_label = p_to_stars(p), y = ymax + pad)
  }, by = .(dataset, metric)]
  write_dt(tests, step_path("01", "source_data", paste0("F01_01_alpha_diversity_statistics_", date_tag, ".csv")))
  ggplot(long, aes(group, value, fill = group)) +
    geom_violin(aes(colour = group), width = 0.82, alpha = 0.68, linewidth = 0.18, trim = FALSE) +
    geom_boxplot(aes(colour = group), width = 0.16, outlier.shape = NA, linewidth = 0.34, alpha = 0.94) +
    geom_point(aes(colour = group), position = position_jitter(width = 0.075, height = 0), size = 0.48, alpha = 0.50, stroke = 0) +
    facet_grid(metric ~ dataset, scales = "free_y") +
    scale_fill_manual(values = microbe_group_fills) +
    scale_colour_manual(values = microbe_group_cols) +
    labs(title = title, x = NULL, y = "Alpha diversity index", fill = NULL, colour = NULL) +
    theme(
      legend.position = "top",
      strip.text = element_text(size = 6.8, face = "bold"),
      panel.spacing = unit(7, "mm")
    )
}
plot_pcoa <- function(pcoa_dt, title) {
  d <- copy(pcoa_dt)
  if (!"axis1" %in% names(d)) {
    setnames(d, intersect(c("PCoA1", "Axis.1", "MDS1"), names(d))[1], "axis1", skip_absent = TRUE)
    setnames(d, intersect(c("PCoA2", "Axis.2", "MDS2"), names(d))[1], "axis2", skip_absent = TRUE)
  }
  if (!all(c("axis1", "axis2") %in% names(d))) {
    num_cols <- names(d)[vapply(d, is.numeric, logical(1))]
    setnames(d, num_cols[1:2], c("axis1", "axis2"), skip_absent = TRUE)
  }
  if (!"group" %in% names(d)) d[, group := "Unknown"]
  write_dt(d, step_path("01", "source_data", paste0("F01_02_beta_diversity_source_data_", date_tag, ".csv")))
  d[, dataset_label := as.character(dataset)]
  if (all(c("axis1_var", "axis2_var") %in% names(d))) {
    var_labs <- unique(d[is.finite(axis1_var) & is.finite(axis2_var),
      .(dataset, dataset_label = paste0(dataset, "\nPCoA1 ", sprintf("%.1f", 100 * axis1_var), "%, PCoA2 ", sprintf("%.1f", 100 * axis2_var), "%"))
    ])
    d[var_labs, dataset_label := i.dataset_label, on = "dataset"]
  }
  ggplot(d, aes(axis1, axis2, colour = group, fill = group)) +
    stat_ellipse(geom = "polygon", alpha = 0.09, colour = NA, linewidth = 0.2, show.legend = FALSE) +
    geom_point(size = 1.15, alpha = 0.86, stroke = 0.1) +
    facet_wrap(~ dataset_label, scales = "free", nrow = 1) +
    scale_colour_manual(values = c(Control = pal[["control"]], CRC = pal[["crc"]]), na.value = pal[["neutral_mid"]]) +
    scale_fill_manual(values = c(Control = pal[["control"]], CRC = pal[["crc"]]), na.value = pal[["neutral_mid"]], guide = "none") +
    labs(title = title, x = "Bray-Curtis PCoA 1", y = "Bray-Curtis PCoA 2", colour = NULL) +
    theme(legend.position = "top")
}
read_microbiome_dataset <- function(cohort) {
  abundance_file <- file.path(data_dir, "01_metagenomics", cohort, paste0(cohort, "_relative_abundance.csv"))
  meta_file <- file.path(data_dir, "01_metagenomics", cohort, paste0(cohort, "_colData.csv"))
  if (!file.exists(abundance_file) || !file.exists(meta_file)) stop("Missing microbiome input for ", cohort)
  raw <- fread(abundance_file, check.names = FALSE)
  feature_col <- names(raw)[1]
  mat <- as.matrix(raw[, -1, with = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- clean_taxon(raw[[feature_col]])
  mat <- collapse_duplicate_rows(mat)
  meta <- fread(meta_file)
  if (!"sample_id" %in% names(meta)) {
    first <- names(meta)[1]
    setnames(meta, first, "sample_id")
  }
  if (!"group" %in% names(meta)) {
    cond_col <- intersect(c("study_condition", "disease", "condition"), names(meta))[1]
    meta[, group := fifelse(grepl("CRC|carcinoma|cancer", get(cond_col), ignore.case = TRUE), "CRC",
                     fifelse(grepl("control|healthy|normal", get(cond_col), ignore.case = TRUE), "Control", "Other"))]
  }
  keep <- intersect(colnames(mat), meta[group %in% c("Control", "CRC"), sample_id])
  mat <- mat[, keep, drop = FALSE]
  meta <- meta[match(keep, sample_id)]
  meta[, dataset := cohort]
  cs <- colSums(mat, na.rm = TRUE)
  mat <- sweep(mat, 2, ifelse(cs > 0, cs, 1), "/")
  list(mat = mat, meta = meta)
}
make_alpha <- function(mat, meta) {
  data.table(
    sample_id = colnames(mat),
    shannon = apply(mat, 2, function(x) {
      x <- x[is.finite(x) & x > 0]
      total <- sum(x, na.rm = TRUE)
      if (!is.finite(total) || total <= 0) return(NA_real_)
      p <- x / total
      -sum(p * log(p), na.rm = TRUE)
    }),
    simpson = apply(mat, 2, function(x) {
      p <- x[x > 0]
      total <- sum(p, na.rm = TRUE)
      if (!is.finite(total) || total <= 0) return(NA_real_)
      p <- p / total
      1 - sum(p^2, na.rm = TRUE)
    }),
    richness = colSums(mat > 0, na.rm = TRUE)
  )[meta[, .(sample_id, group, dataset)], on = "sample_id"]
}
make_pcoa <- function(mat, meta) {
  d <- t(mat)
  d[!is.finite(d)] <- 0
  bc <- vegan::vegdist(d, method = "bray")
  fit <- stats::cmdscale(bc, k = 2, eig = TRUE, add = TRUE)
  out <- data.table(sample_id = rownames(fit$points), axis1 = fit$points[, 1], axis2 = fit$points[, 2])
  out <- merge(out, meta[, .(sample_id, group, dataset)], by = "sample_id", all.x = TRUE)
  eig <- fit$eig[fit$eig > 0]
  out[, axis1_var := if (length(eig) >= 1) eig[1] / sum(eig) else NA_real_]
  out[, axis2_var := if (length(eig) >= 2) eig[2] / sum(eig) else NA_real_]
  out[, distance := "Bray-Curtis"]
  out[, ordination := "PCoA_cmdscale_add"]
  out
}
filter_lefse_matrix <- function(mat, meta, min_present_fraction = 0.05, min_mean_rel_abundance = 1e-6, top_n = 300) {
  relab <- as.matrix(mat)
  relab[!is.finite(relab)] <- 0
  keep <- rowMeans(relab > 0, na.rm = TRUE) >= min_present_fraction &
    rowMeans(relab, na.rm = TRUE) >= min_mean_rel_abundance
  relab <- relab[keep, , drop = FALSE]
  group <- factor(meta$group, levels = c("Control", "CRC"))
  keep_var <- apply(relab, 1, function(v) {
    all(vapply(split(v * 1e6, group), function(z) {
      s <- stats::sd(z, na.rm = TRUE)
      length(z) >= 3 && is.finite(s) && s > 1e-4
    }, logical(1)))
  })
  relab <- relab[keep_var, , drop = FALSE]
  if (nrow(relab) > top_n) {
    ord <- order(rowMeans(relab, na.rm = TRUE), decreasing = TRUE)
    relab <- relab[ord[seq_len(top_n)], , drop = FALSE]
  }
  relab * 1e6
}
run_microbiome_lefse <- function(mat, meta, lda_threshold = 2, kruskal_threshold = 0.05) {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE) || !requireNamespace("lefser", quietly = TRUE)) {
    stop("True LEfSe/LDA requires SummarizedExperiment and lefser.")
  }
  cpm <- filter_lefse_matrix(mat, meta)
  if (!nrow(cpm)) {
    return(data.table(
      dataset = unique(meta$dataset),
      feature = character(),
      lda_score = numeric(),
      abs_lda_score = numeric(),
      enriched_group = character(),
      method = character(),
      lda_threshold = numeric(),
      kruskal_threshold = numeric(),
      input_features = integer(),
      input_samples = integer()
    ))
  }
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(cpm = cpm),
    colData = data.frame(
      CLASS = factor(meta$group, levels = c("Control", "CRC")),
      row.names = meta$sample_id
    )
  )
  ans <- lefser::lefser(
    se,
    classCol = "CLASS",
    lda.threshold = lda_threshold,
    kruskal.threshold = kruskal_threshold,
    assay = "cpm",
    checkAbundances = FALSE
  )
  d <- as.data.table(ans)
  if (!nrow(d)) {
    return(data.table(
      dataset = unique(meta$dataset),
      feature = character(),
      lda_score = numeric(),
      abs_lda_score = numeric(),
      enriched_group = character(),
      method = character(),
      lda_threshold = numeric(),
      kruskal_threshold = numeric(),
      input_features = integer(),
      input_samples = integer()
    ))
  }
  setnames(d, c("features", "scores"), c("feature", "lda_score"), skip_absent = TRUE)
  d[, dataset := unique(meta$dataset)]
  d[, abs_lda_score := abs(lda_score)]
  d[, enriched_group := fifelse(lda_score > 0, "CRC", "Control")]
  d[, method := "lefser::lefser"]
  d[, lda_threshold := lda_threshold]
  d[, kruskal_threshold := kruskal_threshold]
  d[, input_features := nrow(cpm)]
  d[, input_samples := ncol(cpm)]
  d[order(dataset, -abs_lda_score)]
}
plot_microbiome_lefse <- function(lefse_all, title = "LEfSe LDA discriminatory taxa") {
  d <- copy(lefse_all)
  if (!nrow(d)) return(empty_plot("No taxa passed LEfSe LDA threshold", title))
  d <- d[order(dataset, -abs_lda_score)]
  d <- d[, head(.SD, 16), by = dataset]
  d[, signed_lda := fifelse(enriched_group == "CRC", abs_lda_score, -abs_lda_score)]
  d[, feature_label := factor(feature, levels = rev(unique(feature)))]
  ggplot(d, aes(signed_lda, feature_label, fill = enriched_group)) +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = pal[["neutral_mid"]]) +
    geom_col(width = 0.68, colour = "black", linewidth = 0.16) +
    facet_wrap(~ dataset, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = c(Control = pal[["blue"]], CRC = pal[["crc"]])) +
    labs(title = title, x = "Signed LDA score (Control < 0, CRC > 0)", y = NULL, fill = NULL) +
    theme(legend.position = "top")
}
run_step01 <- function() {
  message("Running formal step 01")
  z <- read_microbiome_dataset("ZellerG_2014")
  y <- read_microbiome_dataset("YuJ_2015")
  alpha <- rbind(make_alpha(z$mat, z$meta), make_alpha(y$mat, y$meta), fill = TRUE)
  pcoa <- rbind(make_pcoa(z$mat, z$meta), make_pcoa(y$mat, y$meta), fill = TRUE)
  lefse_z <- run_microbiome_lefse(z$mat, z$meta)
  lefse_y <- run_microbiome_lefse(y$mat, y$meta)
  lefse <- rbind(lefse_z, lefse_y, fill = TRUE)
  meta <- rbind(z$meta[, .(sample_id, group, dataset)], y$meta[, .(sample_id, group, dataset)], fill = TRUE)
  write_dt(meta, step_path("01", "tables", paste0("step01_microbiome_sample_metadata_", date_tag, ".csv")))
  write_dt(alpha, step_path("01", "source_data", "F01_01_alpha_diversity_source_data.csv"))
  write_dt(pcoa, step_path("01", "source_data", "F01_02_beta_diversity_source_data.csv"))
  write_dt(lefse, step_path("01", "tables", paste0("step01_LEfSe_LDA_taxa_", date_tag, ".csv")))
  write_dt(lefse, step_path("01", "source_data", "F01_05_LEfSe_LDA_source_data.csv"))
  p1 <- plot_alpha_box(alpha, "CRC microbiome alpha diversity")
  save_plot_pdf_png(p1, step_path("01", "figures", "F01_01_alpha_diversity"), 150, 120)
  p2 <- plot_pcoa(pcoa, "CRC microbiome Bray-Curtis beta diversity")
  save_plot_pdf_png(p2, step_path("01", "figures", "F01_02_beta_diversity"), 160, 90)
  p5 <- plot_microbiome_lefse(lefse)
  save_plot_pdf_png(p5, step_path("01", "figures", "F01_05_LEfSe_LDA_taxa"), 170, 120)
}
read_mtbls_matrix <- function(assay = c("hilic", "reverse")) {
  assay <- match.arg(assay)
  maf <- file.path(data_dir, "02_metabolomics", "MetaboLights", "MTBLS8090",
                   if (assay == "hilic") "m_MTBLS8090_LC-MS_alternating_hilic_metabolite_profiling_v2_maf.tsv" else "m_MTBLS8090_LC-MS_alternating_reverse-phase_metabolite_profiling_v2_maf.tsv")
  sample_file <- file.path(data_dir, "02_metabolomics", "MetaboLights", "MTBLS8090", "s_MTBLS8090.txt")
  m <- fread(maf)
  meta <- fread(sample_file)
  setnames(meta, "Sample Name", "sample_id")
  setnames(meta, "Factor Value[Disease]", "disease")
  meta[, group := fifelse(grepl("carcinoma|cancer|CRC", disease, ignore.case = TRUE), "CRC", "Control")]
  sample_cols <- intersect(names(m), meta$sample_id)
  mat <- as.matrix(m[, ..sample_cols])
  storage.mode(mat) <- "numeric"
  feature <- m$metabolite_identification
  feature[is.na(feature) | feature == ""] <- m$database_identifier[is.na(feature) | feature == ""]
  rownames(mat) <- make.unique(feature)
  mat <- log2(mat + 1)
  mat <- impute_row_median(mat)
  meta <- meta[match(colnames(mat), sample_id)]
  meta[, dataset := if (assay == "hilic") "MTBLS8090_HILIC" else "MTBLS8090_reverse_phase"]
  list(mat = mat, meta = meta)
}
plot_pca_scores <- function(mat, meta, title) {
  mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"
  finite_keep <- rowSums(is.finite(mat)) >= max(3, ceiling(ncol(mat) * 0.7))
  mat <- mat[finite_keep, , drop = FALSE]
  mat <- impute_row_median(mat)
  vars <- apply(mat, 1, var, na.rm = TRUE)
  vars[!is.finite(vars)] <- 0
  mat <- mat[vars > 0, , drop = FALSE]
  vars <- vars[vars > 0]
  if (nrow(mat) < 2 || ncol(mat) < 3) {
    dt <- data.table(sample_id = meta$sample_id, PC1 = NA_real_, PC2 = NA_real_, group = meta$group, dataset = meta$dataset)
    return(list(plot = empty_plot("Insufficient non-constant features for PCA", title), data = dt))
  }
  keep <- order(vars, decreasing = TRUE)[seq_len(min(600, length(vars)))]
  pc <- prcomp(t(mat[keep, , drop = FALSE]), center = TRUE, scale. = FALSE)
  dt <- data.table(sample_id = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2])
  dt <- merge(dt, meta[, .(sample_id, group, dataset)], by = "sample_id", all.x = TRUE)
  dt[, PC1_var := summary(pc)$importance[2, 1]]
  dt[, PC2_var := summary(pc)$importance[2, 2]]
  ellipse_dt <- dt[, if (.N >= 4 && stats::sd(PC1, na.rm = TRUE) > 0 && stats::sd(PC2, na.rm = TRUE) > 0) .SD else .SD[0], by = group]
  p <- ggplot(dt, aes(PC1, PC2, colour = group, fill = group)) +
    stat_ellipse(data = ellipse_dt, geom = "polygon", alpha = 0.09, colour = NA, linewidth = 0.2, show.legend = FALSE) +
    geom_point(size = 1.35, alpha = 0.85) +
    scale_colour_manual(values = c(Control = pal[["control"]], CRC = pal[["crc"]])) +
    scale_fill_manual(values = c(Control = pal[["control"]], CRC = pal[["crc"]])) +
    labs(title = title, x = sprintf("PC1 (%.1f%%)", 100 * unique(dt$PC1_var)), y = sprintf("PC2 (%.1f%%)", 100 * unique(dt$PC2_var)), colour = NULL) +
    theme(legend.position = "top")
  list(plot = p, data = dt)
}
fit_oplsda_scores <- function(mat, meta, dataset) {
  mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"
  finite_keep <- rowSums(is.finite(mat)) >= max(3, ceiling(ncol(mat) * 0.7))
  mat <- mat[finite_keep, , drop = FALSE]
  mat <- impute_row_median(mat)
  vars <- apply(mat, 1, var, na.rm = TRUE)
  vars[!is.finite(vars)] <- 0
  mat <- mat[vars > 0, , drop = FALSE]
  if (nrow(mat) < 2 || ncol(mat) < 6) {
    stop("Insufficient non-constant features/samples for OPLS-DA in ", dataset)
  }
  x <- t(mat)
  y <- factor(meta$group, levels = c("Control", "CRC"))
  keep <- is.finite(rowSums(x)) & !is.na(y)
  x <- x[keep, , drop = FALSE]
  y <- droplevels(y[keep])
  meta <- meta[keep]
  if (nlevels(y) != 2 || min(table(y)) < 3) {
    stop("OPLS-DA requires two groups with at least three samples each in ", dataset)
  }
  opls_fun <- get("opls", asNamespace("ropls"))
  mod <- opls_fun(x, y, predI = 1, orthoI = NA, permI = 0, fig.pdfC = "none")
  score <- as.data.table(ropls::getScoreMN(mod), keep.rownames = "sample_id")
  oscore <- as.data.table(slot(mod, "orthoScoreMN"), keep.rownames = "sample_id")
  if (!"p1" %in% names(score)) setnames(score, names(score)[vapply(score, is.numeric, logical(1))][1], "p1", skip_absent = TRUE)
  if (ncol(oscore) < 2 || !any(vapply(oscore[, -1, with = FALSE], function(v) sd(v, na.rm = TRUE) > 0, logical(1)))) {
    stop("ropls did not return a non-zero orthogonal score for ", dataset)
  }
  if (!"o1" %in% names(oscore)) setnames(oscore, names(oscore)[vapply(oscore, is.numeric, logical(1))][1], "o1", skip_absent = TRUE)
  score <- merge(score[, .(sample_id, p1)], oscore[, .(sample_id, o1)], by = "sample_id", all.x = TRUE, sort = FALSE)
  score <- merge(score, meta[, .(sample_id, group, dataset)], by = "sample_id", all.x = TRUE, sort = FALSE)
  score[, model := "ropls::opls"]
  summary <- as.data.table(ropls::getSummaryDF(mod), keep.rownames = "component")
  summary[, dataset := dataset]
  summary[, model := "ropls::opls"]
  summary[, n_samples := nrow(x)]
  summary[, n_features := ncol(x)]
  summary[, n_control := sum(y == "Control")]
  summary[, n_crc := sum(y == "CRC")]
  summary[, pred_components := summary[["pre"]][1]]
  summary[, ortho_components := summary[["ort"]][1]]
  list(scores = score, summary = summary, model = mod)
}
plot_opls <- function(scores, title) {
  d <- copy(scores)
  if (!"p1" %in% names(d)) setnames(d, names(d)[vapply(d, is.numeric, logical(1))][1], "p1", skip_absent = TRUE)
  if (!"o1" %in% names(d) || stats::sd(d$o1, na.rm = TRUE) == 0) {
    return(empty_plot("No non-zero orthogonal component available", title))
  }
  if (!"group" %in% names(d)) d[, group := "Unknown"]
  d[, group := factor(group, levels = c("Control", "CRC"))]
  ellipse_dt <- d[, if (.N >= 4 && stats::sd(p1, na.rm = TRUE) > 0 && stats::sd(o1, na.rm = TRUE) > 0) .SD else .SD[0], by = group]
  r2x <- unique(d[["R2X(cum)"]])
  r2y <- unique(d[["R2Y(cum)"]])
  q2 <- unique(d[["Q2(cum)"]])
  subtitle <- if (length(r2x) && is.finite(r2x[1])) {
    sprintf("R2X=%.2f, R2Y=%.2f, Q2=%.2f", r2x[1], r2y[1], q2[1])
  } else {
    NULL
  }
  ggplot(d, aes(p1, o1, colour = group)) +
    stat_ellipse(data = ellipse_dt, aes(fill = group), geom = "polygon", alpha = 0.10, colour = NA, linewidth = 0.2, show.legend = FALSE) +
    geom_hline(yintercept = 0, linewidth = 0.22, colour = pal[["neutral_light"]]) +
    geom_vline(xintercept = 0, linewidth = 0.22, colour = pal[["neutral_light"]]) +
    geom_point(size = 1.55, alpha = 0.88) +
    scale_colour_manual(values = c(Control = pal[["control"]], CRC = pal[["crc"]])) +
    scale_fill_manual(values = c(Control = pal[["control"]], CRC = pal[["crc"]])) +
    labs(title = title, subtitle = subtitle, x = "Predictive score (p1)", y = "Orthogonal score (o1)", colour = NULL) +
    theme(legend.position = "top")
}
run_step03 <- function() {
  message("Running formal step 03")
  hilic <- read_mtbls_matrix("hilic")
  revp <- read_mtbls_matrix("reverse")
  write_dt(hilic$meta[, .(sample_id, group, dataset)], step_path("03", "tables", paste0("MTBLS8090_HILIC_sample_metadata_", date_tag, ".csv")))
  write_dt(revp$meta[, .(sample_id, group, dataset)], step_path("03", "tables", paste0("MTBLS8090_reverse_phase_sample_metadata_", date_tag, ".csv")))
  pc_h <- plot_pca_scores(hilic$mat, hilic$meta, "MTBLS8090 HILIC PCA")
  write_dt(pc_h$data, step_path("03", "source_data", "F03_01_MTBLS8090_HILIC_PCA_source_data.csv"))
  save_plot_pdf_png(pc_h$plot, step_path("03", "figures", "F03_01_MTBLS8090_HILIC_PCA"), 105, 92)
  opls_h <- fit_oplsda_scores(hilic$mat, hilic$meta, "MTBLS8090_HILIC")
  opls_h_scores <- merge(opls_h$scores, opls_h$summary[, .(dataset, `R2X(cum)`, `R2Y(cum)`, `Q2(cum)`, RMSEE, pred_components, ortho_components, n_samples, n_features)], by = "dataset", all.x = TRUE)
  write_dt(opls_h_scores, step_path("03", "source_data", "F03_02_MTBLS8090_HILIC_OPLSDA_source_data.csv"))
  write_dt(opls_h$summary, step_path("03", "tables", paste0("MTBLS8090_HILIC_OPLSDA_model_summary_", date_tag, ".csv")))
  write_dt(opls_h$summary, step_path("03", "source_data", "F03_02_MTBLS8090_HILIC_OPLSDA_model_summary_source_data.csv"))
  save_plot_pdf_png(plot_opls(opls_h_scores, "MTBLS8090 HILIC OPLS-DA"), step_path("03", "figures", "F03_02_MTBLS8090_HILIC_OPLSDA"), 112, 96)
  pc_r <- plot_pca_scores(revp$mat, revp$meta, "MTBLS8090 reverse-phase PCA")
  write_dt(pc_r$data, step_path("03", "source_data", "F03_04_MTBLS8090_reverse_phase_PCA_source_data.csv"))
  save_plot_pdf_png(pc_r$plot, step_path("03", "figures", "F03_04_MTBLS8090_reverse_phase_PCA"), 105, 92)
  opls_r <- fit_oplsda_scores(revp$mat, revp$meta, "MTBLS8090_reverse_phase")
  opls_r_scores <- merge(opls_r$scores, opls_r$summary[, .(dataset, `R2X(cum)`, `R2Y(cum)`, `Q2(cum)`, RMSEE, pred_components, ortho_components, n_samples, n_features)], by = "dataset", all.x = TRUE)
  write_dt(opls_r_scores, step_path("03", "source_data", "F03_05_MTBLS8090_reverse_phase_OPLSDA_source_data.csv"))
  write_dt(opls_r$summary, step_path("03", "tables", paste0("MTBLS8090_reverse_phase_OPLSDA_model_summary_", date_tag, ".csv")))
  write_dt(opls_r$summary, step_path("03", "source_data", "F03_05_MTBLS8090_reverse_phase_OPLSDA_model_summary_source_data.csv"))
  save_plot_pdf_png(plot_opls(opls_r_scores, "MTBLS8090 reverse-phase OPLS-DA"), step_path("03", "figures", "F03_05_MTBLS8090_reverse_phase_OPLSDA"), 112, 96)
}
if (run_mode == "01") {
  run_step01()
} else if (run_mode == "03") {
  run_step03()
}
