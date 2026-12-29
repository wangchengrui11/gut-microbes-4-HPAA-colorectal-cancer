# Fig. 4A-B and Fig. S3A-B. Rscript --vanilla Bulk_Figure_4A_B_S3A_B.R INPUT_DIRECTORY
# The original step 06 loader was unavailable. The prepared-matrix reader
# is adapted from crc_read() in the supplied CRC_reproduce.R.
# INPUT_DIRECTORY/{TCGA_COAD,GSE39582,GSE41258}_{log2.rds,samples.csv}
# Supply unique gene symbols x sample IDs and sample_id,group,include.
# No raw-data normalisation, probe remapping or post hoc DEG threshold selection.
options(stringsAsFactors=FALSE, scipen=999, warn=1)
args <- commandArgs(trailingOnly=TRUE)
arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
base <- if(length(arg)) dirname(normalizePath(sub("^--file=","",arg[1]))) else getwd()
out <- file.path(base,"output")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(!length(args)) stop("Supply the directory containing the six prepared input files.")
p <- list(input=normalizePath(args[1],mustWork=TRUE))
step06_dir <- file.path(out,"bulk")
required <- c("data.table","ggplot2","limma","ComplexHeatmap","circlize","ggrepel","ragg")
missing_packages <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing_packages)) stop("Missing packages: ",paste(missing_packages,collapse=", "))
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
set.seed(20260628L)
pal <- c(control="#3F3F46",crc="#C54845",blue="#3B6FB6",teal="#2A9D8F",
         neutral_mid="#7A7A7A",neutral_light="#D9D9DE")
theme_set(theme_classic(base_size=7, base_family="Arial"))
write_dt <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  fwrite(as.data.table(x),path)
}
save_draw_pdf_png <- function(draw,stem,width_mm,height_mm) {
  grDevices::cairo_pdf(paste0(stem,".pdf"),width=width_mm/25.4,height=height_mm/25.4)
  tryCatch(draw(),finally=grDevices::dev.off())
  ragg::agg_png(paste0(stem,".png"),width=width_mm,height=height_mm,units="mm",res=600)
  tryCatch(draw(),finally=grDevices::dev.off())
}
crc_read <- function(id,p,groups=c("Control","CRC")) {
  files <- file.path(p$input,c(paste0(id,"_log2.rds"),paste0(id,"_samples.csv")))
  if(!all(file.exists(files))) stop("Missing inputs: ",paste(files[!file.exists(files)],collapse="; "))
  x <- readRDS(files[1]); m <- read.csv(files[2],colClasses=c(sample_id="character"),check.names=FALSE,stringsAsFactors=FALSE)
  if(!is.matrix(x)||!is.numeric(x)||is.null(rownames(x))||is.null(colnames(x)))
    stop(id,": RDS must be a numeric genes x samples log2-expression matrix.")
  if(anyDuplicated(rownames(x))||anyDuplicated(colnames(x))||any(!is.finite(x)))
    stop(id,": duplicate names or non-finite expression values.")
  if(!all(c("sample_id","group","include") %in% names(m)))
    stop(id,": metadata requires sample_id, group, include.")
  if(anyDuplicated(m$sample_id)||anyNA(m$sample_id)||any(!nzchar(m$sample_id)))
    stop(id,": sample IDs must be unique and nonempty.")
  if(anyNA(m$include)||!all(m$include %in% c(TRUE,FALSE,0,1))) stop("include must be TRUE/FALSE.")
  m <- m[as.logical(m$include),,drop=FALSE]
  if(anyNA(m$group)||any(!nzchar(m$group))) stop("Included samples have missing group labels.")
  m <- m[m$group %in% groups,,drop=FALSE]
  if(!all(m$sample_id %in% colnames(x))) stop(id,": metadata samples absent from matrix.")
  if(anyNA(rownames(x)) || any(!nzchar(rownames(x)))) stop(id,": empty gene identifiers.")
  m$group <- factor(m$group,levels=groups)
  if(any(table(m$group)<2)) stop(id,": at least two samples per group required.")
  m$dataset <- id; x <- x[,m$sample_id,drop=FALSE]
  list(mat=x,meta=data.table::as.data.table(m),platform=c(TCGA_COAD="RNA-seq",GSE39582="GPL570",GSE41258="GPL96")[[id]])
}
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
  if(any(grepl("^ENSG[0-9]|^[0-9]+(_[asx])?_at$",common_genes)))
    stop("Map identifiers to unique gene symbols before merging.")
  common_genes <- sort(common_genes)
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
  correction <- "limma::removeBatchEffect"
  batch_corrected <- if (requireNamespace("sva", quietly = TRUE)) {
    correction <- "sva::ComBat"
    tryCatch(
      sva::ComBat(
        dat = raw_mat,
        batch = meta$dataset,
        mod = design_batch,
        par.prior = TRUE,
        prior.plots = FALSE
      ),
      error = function(e) {
        correction <<- "limma::removeBatchEffect"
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
    correction = correction,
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
  stopifnot(identical(colnames(expr),meta$merged_sample_id),qr(design)$rank==ncol(design))
  fit <- limma::lmFit(expr, design)
  fit <- limma::eBayes(fit)
  de <- as.data.table(limma::topTable(fit, coef = "groupCRC", number = Inf, sort.by = "P"), keep.rownames = "gene")
  de[, comparison := "Merged_CRC_vs_Control"]
  de[, effect_type := "merged_log_expression_effect_adjusted_for_dataset"]
  de[, direction := fifelse(logFC > 0, "Up in CRC", "Up in Control")]
  setcolorder(de, c("gene", "comparison", "effect_type", "direction", setdiff(names(de), c("gene", "comparison", "effect_type", "direction"))))
  de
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
  sig <- de[adj.P.Val < chosen_rule$fdr & abs(logFC) >= chosen_rule$effect][order(adj.P.Val, -abs(logFC))]
  if (nrow(sig)<top_n) stop("Fewer than 40 significant genes. Check inputs before drawing the heatmap.")
  up <- sig[logFC > 0][seq_len(min(ceiling(top_n / 2), .N))]
  down <- sig[logFC < 0][seq_len(min(floor(top_n / 2), .N))]
  genes <- unique(c(up$gene, down$gene))
  if (length(genes) < top_n) genes <- head(unique(c(genes, sig$gene)),top_n)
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

run_bulk <- function() {
  ids <- c("TCGA_COAD","GSE39582","GSE41258")
  cohorts <- lapply(ids,crc_read,p=p)
  merged <- do.call(prepare_merged_transcriptome,cohorts)
  tab_dir <- file.path(step06_dir,"tables")
  src_dir <- file.path(step06_dir,"source_data")
  fig_dir <- file.path(step06_dir,"figures")
  counts <- merged$meta[,.(n=.N),by=.(dataset,group)][order(dataset,group)]
  write_dt(counts,file.path(tab_dir,"merged_transcriptome_group_counts.csv"))
  de <- run_merged_limma_de(merged)
  chosen <- data.table(fdr=0.05,effect=0.50)
  deg <- de[adj.P.Val<chosen$fdr & abs(logFC)>=chosen$effect]
  write_dt(de,file.path(tab_dir,"merged_CRC_vs_Control_DEGs.csv"))
  write_dt(deg,file.path(tab_dir,"merged_selected_CRC_DEGs.csv"))
  write_dt(de[,.(gene,rank_stat=t)],file.path(tab_dir,"merged_rank_statistics.csv"))
  check <- data.table(samples=nrow(merged$meta),genes=nrow(de),deg=nrow(deg),
                      fdr=chosen$fdr,min_abs_logFC=chosen$effect,plot_correction=merged$correction)
  write_dt(check,file.path(tab_dir,"merged_DEG_threshold.csv"))
  print(check)
  # Store a fresh join separately so differences from the archived subset remain visible.
  target_path <- file.path(base,"..","Figure3","targets18.csv")
  if (file.exists(target_path)) {
    targets <- read.csv(target_path,stringsAsFactors=FALSE)
    k <- match(targets$Gene,de$gene)
    write_dt(data.table(UniProt=targets$UniProt,Gene=targets$Gene,
                        logFC=de$logFC[k],FDR=de$adj.P.Val[k]),
             file.path(tab_dir,"Table_S5A_bulk_recalculated.csv"))
  }
  # Pass a plain-text list of gene symbols if labels are needed on the volcano.
  labels <- file.path(p$input,"volcano_labels.txt")
  labels <- if(file.exists(labels)) trimws(readLines(labels,warn=FALSE)) else character()
  volcano <- make_merged_volcano_data(de,chosen,label_genes=labels)
  write_dt(volcano,file.path(src_dir,"Figure_4A_volcano_data.csv"))
  save_plot_pdf_png(plot_merged_volcano(volcano,chosen),file.path(fig_dir,"Figure_4A_volcano"),183,120)
  for(stage in c("pre_batch","post_batch")) {
    mat <- if(stage=="pre_batch") merged$raw_mat else merged$batch_corrected_mat
    pc <- pca_table(mat,merged$meta,stage)
    stem <- paste0(if(stage=="pre_batch") "Figure_S3A" else "Figure_S3B","_merged_",stage,"_PCA")
    write_dt(pc,file.path(src_dir,paste0(stem,"_source_data.csv")))
    save_plot_pdf_png(plot_merged_pca(pc),file.path(fig_dir,stem),150,115)
  }
  hm <- build_merged_heatmap(merged$batch_corrected_mat,merged$meta,de,chosen,top_n=40)
  write_dt(hm$source_matrix,file.path(src_dir,"Figure_4B_heatmap_matrix_source_data.csv"))
  write_dt(hm$source_annotation,file.path(src_dir,"Figure_4B_heatmap_annotation_source_data.csv"))
  write_dt(hm$row_summary,file.path(src_dir,"Figure_4B_heatmap_gene_summary_source_data.csv"))
  save_draw_pdf_png(hm$draw_fun,file.path(fig_dir,"Figure_4B_heatmap"),183,150)
}
run_bulk()
