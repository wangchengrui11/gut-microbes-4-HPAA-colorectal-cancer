# SEA人体靶点热图（两化合物分别出图）及已知配体相似度热图。
# 仅使用R自带函数，不需要安装扩展包。在RStudio中以UTF-8打开并Source。
# ---------- 用户可调整参数 ----------
BASE_DIR <- Sys.getenv("CRC_TARGET_BASE", unset = "")
if (!nzchar(BASE_DIR) || !dir.exists(BASE_DIR)) stop("Set CRC_TARGET_BASE to the target export directory.")
OUT_DIR <- Sys.getenv("CRC_PLOT_OUTPUT", unset = file.path(BASE_DIR, "R绘图输出_投稿版"))
TOP_N <- 20L                       # 每个化合物各自展示的靶点数
P_CUTOFF <- 0.01                   # 原始P值，未作FDR校正
FONT_FAMILY <- "Arial"
FONT_PT <- 8
WIDTH_MM <- 90
HEIGHT_MM <- NULL                  # NULL按行数自动计算；也可改为140
ROW_HEIGHT_MM <- 4.0
DPI <- 600
SHOW_VALUES <- TRUE                # 主图格内显示真实分值
P_COLOURS <- c("#F3F6F7", "#BED9E0", "#5E9EB1", "#215B73")
TC_COLOURS <- c("#FAF5EF", "#EFCFA6", "#C98B4F", "#8C4D26")
MISSING_COLOUR <- "#DEDEDE"
MAKE_LIGAND_HEATMAPS <- TRUE        # 生成网页风格的逐配体Tanimoto热图
LIGAND_TOP_K <- 10L
LIGAND_WIDTH_MM <- 115
LIGAND_ROW_MM <- 3.1
LIGAND_FONT_PT <- 7
LIGAND_SHOW_VALUES <- FALSE
LIGAND_COLOURS <- c("#F4F5F8", "#C9D5E5", "#7F9CBF", "#334D75")
# ---------- 以下为处理与绘图函数 ----------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
stopifnot(TOP_N >= 1, P_CUTOFF > 0, P_CUTOFF < 1, WIDTH_MM >= 70,
          FONT_PT > 0, DPI >= 72, LIGAND_TOP_K >= 1)

read_tsv <- function(path) {
  if (!file.exists(path)) stop("找不到文件：", path)
  read.table(path, header = TRUE, sep = "\t", quote = "\"", comment.char = "",
             check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character",
             fileEncoding = "UTF-8-BOM", fill = FALSE)
}
require_columns <- function(d, columns) {
  absent <- setdiff(columns, names(d))
  if (length(absent)) stop("缺少列：", paste(absent, collapse = ", "))
}
write_csv <- function(d, filename) {
  write.csv(d, file.path(OUT_DIR, filename), row.names = FALSE,
            fileEncoding = "UTF-8", na = "")
}

# 只用于标签显示的UniProt映射；2026-11-30核对。未覆盖的ID显示原UniProt条目名。
# 不使用标签决定靶点入选、不依赖网络下载，日后更换数据也不会猜测基因名。
GENE_MAP <- c(
  "A1L390" = "PLEKHG3",
  "A1Z1Q3" = "MACROD2",
  "A2RRP1" = "NBAS",
  "A4D1E9" = "GTPBP10",
  "A6NHR9" = "SMCHD1",
  "O14842" = "FFAR1",
  "O15121" = "DEGS1",
  "O15164" = "TRIM24",
  "O43174" = "CYP26A1",
  "O43570" = "CA12",
  "O60218" = "AKR1B10",
  "P00338" = "LDHA",
  "P00915" = "CA1",
  "P00918" = "CA2",
  "P01106" = "MYC",
  "P03372" = "ESR1",
  "P07195" = "LDHB",
  "P07451" = "CA3",
  "P10145" = "CXCL8",
  "P10827" = "THRA",
  "P10828" = "THRB",
  "P12821" = "ACE",
  "P15121" = "AKR1B1",
  "P16109" = "SELP",
  "P19793" = "RXRA",
  "P23219" = "PTGS1",
  "P23368" = "ME2",
  "P28702" = "RXRB",
  "P28715" = "ERCC5",
  "P31213" = "SRD5A2",
  "P34949" = "MPI",
  "P35408" = "PTGER4",
  "P39748" = "FEN1",
  "P43166" = "CA7",
  "P48163" = "ME1",
  "P48443" = "RXRG",
  "P51575" = "P2RX1",
  "P54577" = "YARS1",
  "P55789" = "GFER",
  "P56373" = "P2RX3",
  "P56545" = "CTBP2",
  "P62508" = "ESRRG",
  "P78329" = "CYP4F2",
  "Q02928" = "CYP4A11",
  "Q07343" = "PDE4B",
  "Q08499" = "PDE4D",
  "Q16348" = "SLC15A2",
  "Q16790" = "CA9",
  "Q16798" = "ME3",
  "Q8TDS4" = "HCAR2",
  "Q92731" = "ESR2",
  "Q96P20" = "NLRP3",
  "Q96RI1" = "NR1H4",
  "Q96RJ0" = "TAAR1",
  "Q96S37" = "SLC22A12",
  "Q9NR63" = "CYP26B1",
  "Q9NVS9" = "PNPO",
  "Q9ULX7" = "CA14",
  "Q9UPN9" = "TRIM33",
  "Q9UQM7" = "CAMK2A",
  "Q9Y251" = "HPSE",
  "Q9Y345" = "SLC6A5"
)
label_target <- function(d) {
  z <- unname(GENE_MAP[d$Uniprot_Accession])
  absent <- is.na(z) | !nzchar(z)
  z[absent] <- sub("_HUMAN$", "", d$Uniprot_ID[absent])
  make.unique(z)
}
read_sea <- function(code) {
  d <- read_tsv(file.path(BASE_DIR, paste0("sea_result_", code), "sea_result_all.tsv"))
  require_columns(d, c("Target_Chembl_ID", "Uniprot_ID", "Uniprot_Accession", "p_value", "MaxTc"))
  d$raw_P <- suppressWarnings(as.numeric(d$p_value))
  d$MaxTc_numeric <- suppressWarnings(as.numeric(d$MaxTc))
  if (any(!is.finite(d$raw_P) | d$raw_P <= 0 | d$raw_P > 1))
    stop("存在不合法或零P值；请核查，不能用任意小数替代。")
  if (any(!is.na(d$MaxTc_numeric) & (!is.finite(d$MaxTc_numeric) |
      d$MaxTc_numeric < 0 | d$MaxTc_numeric > 1))) stop("MaxTc超出0至1。")
  d$neg_log10_P <- -log10(d$raw_P)
  d$passes_raw_P <- d$raw_P < P_CUTOFF
  d
}

save_figure <- function(stem, draw, width_mm, height_mm, pointsize = FONT_PT) {
  if (!capabilities("cairo")) stop("此R缺少Cairo图形支持。")
  for (kind in c("pdf", "png")) {
    local({
      if (kind == "pdf") grDevices::cairo_pdf(file.path(OUT_DIR, paste0(stem, ".pdf")),
        width = width_mm / 25.4, height = height_mm / 25.4, family = FONT_FAMILY,
        pointsize = pointsize, bg = "white")
      else grDevices::png(file.path(OUT_DIR, paste0(stem, ".png")), width = width_mm,
        height = height_mm, units = "mm", res = DPI, type = "cairo",
        family = FONT_FAMILY, pointsize = pointsize, bg = "white")
      on.exit(grDevices::dev.off(), add = TRUE)
      draw()
    })
  }
}
palette256 <- function(colours) grDevices::colorRampPalette(colours)(256)
map_colour <- function(v, zmax, palette) {
  if (!is.finite(v)) return(MISSING_COLOUR)
  palette[1 + floor(255 * min(1, max(0, v / zmax)))]
}
canvas <- function(width, height) {
  par(mar = rep(0, 4), xpd = NA, family = FONT_FAMILY, xaxs = "i", yaxs = "i")
  plot.new(); plot.window(xlim = c(0, width), ylim = c(0, height))
}
horizontal_bar <- function(x0, x1, y, palette, zmax, ticks) {
  xx <- seq(x0, x1, length.out = 257)
  rect(xx[-257], y, xx[-1], y + 2.2, col = palette, border = NA)
  for (v in ticks) {
    xpos <- x0 + (x1 - x0) * v / zmax
    segments(xpos, y - .8, xpos, y, lwd = .5)
    text(xpos, y - 2.6, format(round(v, 1), trim = TRUE), cex = .74)
  }
}

codes <- c("4-HPAA", "4-PA")
titles <- c("4-HPAA", "4-Pyridoxic acid")
all_sea <- lapply(codes, read_sea)
human <- lapply(all_sea, function(d) {
  d <- d[grepl("_HUMAN$", d$Uniprot_ID), , drop = FALSE]
  if (anyDuplicated(d$Uniprot_Accession)) stop("人类UniProt编号有重复，需要先核对。")
  d <- d[order(d$raw_P, d$Uniprot_Accession), , drop = FALSE]
  d$Gene_label <- label_target(d)
  d
})
# 两张主图P值使用相同的真实色标范围；MaxTc都固定0至1。二者各自色标，绝不相加。
P_SCALE_MAX <- max(vapply(human, function(d) max(d$neg_log10_P), numeric(1)))
p_palette <- palette256(P_COLOURS); tc_palette <- palette256(TC_COLOURS)
summary_rows <- list()
for (i in seq_along(codes)) {
  h <- human[[i]]; d <- head(h, TOP_N); n <- nrow(d)
  total <- nrow(h); hit_count <- sum(h$passes_raw_P)
  write_csv(h[, c("Target_Chembl_ID", "Uniprot_ID", "Uniprot_Accession", "Gene_label",
                  "raw_P", "neg_log10_P", "MaxTc_numeric", "passes_raw_P")],
            paste0("B_SEA_", codes[i], "_all_human.csv"))
  write_csv(d[, c("Target_Chembl_ID", "Uniprot_ID", "Uniprot_Accession", "Gene_label",
                  "raw_P", "neg_log10_P", "MaxTc_numeric", "passes_raw_P")],
            paste0("B_SEA_", codes[i], "_plotted_human.csv"))
  height <- if (is.null(HEIGHT_MM)) 51 + n * ROW_HEIGHT_MM else HEIGHT_MM
  row_height <- (height - 51) / n
  if (row_height < 2.8) warning("当前高度使行距过小；建议增大HEIGHT_MM或减少TOP_N。")
  draw_main <- function() {
    canvas(WIDTH_MM, height)
    # 各坐标按90mm布局等比缩放；字体仍保持指定pt大小。
    sx <- WIDTH_MM / 90
    xP <- c(32, 51) * sx; xT <- c(58, 77) * sx
    text(6 * sx, height - 6, titles[i], adj = c(0, .5), font = 2, cex = 1.15)
    text(6 * sx, height - 11.5, paste0("SEA | top ", n, " human targets"), adj = c(0, .5), cex = .87)
    text(6 * sx, height - 16.5, paste0(hit_count, " / ", total,
       " human targets at raw P < ", P_CUTOFF), adj = c(0, .5), cex = .82)
    text(mean(xP), height - 24, expression(-log[10](P)), cex = .94)
    text(mean(xT), height - 24, "MaxTc", cex = .94)
    for (j in seq_len(n)) {
      yy <- height - 28 - (j - .5) * row_height
      text(29 * sx, yy, d$Gene_label[j], adj = c(1, .5), cex = .91)
      vals <- c(d$neg_log10_P[j], d$MaxTc_numeric[j])
      for (k in 1:2) {
        xx <- if (k == 1) xP else xT
        z <- if (k == 1) P_SCALE_MAX else 1
        pal <- if (k == 1) p_palette else tc_palette
        rect(xx[1], yy - row_height * .47, xx[2], yy + row_height * .47,
             col = map_colour(vals[k], z, pal), border = NA)
        if (SHOW_VALUES) text(mean(xx), yy, if (is.finite(vals[k])) sprintf("%.2f", vals[k]) else "NA",
          cex = .83, col = if (is.finite(vals[k]) && vals[k] / z > .68) "white" else "black")
      }
      if (d$passes_raw_P[j]) points(54.5 * sx, yy, pch = 16, cex = .38)
    }
    bar_y <- 13
    horizontal_bar(xP[1], xP[2], bar_y, p_palette, P_SCALE_MAX, c(0, P_SCALE_MAX / 2, P_SCALE_MAX))
    horizontal_bar(xT[1], xT[2], bar_y, tc_palette, 1, c(0, .5, 1))
    text(mean(xP), 6.4, "Prediction support", cex = .73)
    text(mean(xT), 6.4, "Ligand similarity", cex = .73)
    text(6 * sx, 2.7, paste0("Dot: raw P < ", P_CUTOFF, ". Independent color scales."),
         adj = c(0, .5), cex = .73)
  }
  save_figure(paste0("B_SEA_", codes[i], "_human_heatmap"), draw_main, WIDTH_MM, height)
  summary_rows[[i]] <- data.frame(compound = titles[i], human_targets = total,
                                 raw_P_cutoff = P_CUTOFF, significant_human = hit_count,
                                 displayed = n, shared_P_scale_max = P_SCALE_MAX)
}
write_csv(do.call(rbind, summary_rows), "B_SEA_summary.csv")

# ---------- SEA网页风格的已知配体相似度热图 ----------
# 每个靶点一行，每列为该行对应配体的相似度名次；同一列在不同行不是同一化合物。
# 4-HPAA的显著人类靶点有完整top10导出；4-PA只有两个小鼠条目的top10导出。
ligand_audit <- list()
if (MAKE_LIGAND_HEATMAPS) for (i in seq_along(codes)) {
  available <- list.files(file.path(BASE_DIR, paste0("sea_result_", codes[i])),
                          pattern = "^top10_CHEMBL[0-9]+\\.tsv$", full.names = FALSE)
  available_ids <- sub("^top10_(.*)\\.tsv$", "\\1", available)
  d <- all_sea[[i]]
  d <- d[d$Target_Chembl_ID %in% available_ids, , drop = FALSE]
  # 每种物种分别绘制，不能把鼠靶点替换成人类证据。
  for (species in if (codes[i] == "4-HPAA") "HUMAN" else "MOUSE") {
    ds <- d[grepl(paste0("_", species, "$"), d$Uniprot_ID), , drop = FALSE]
    if (!nrow(ds)) next
    ds <- ds[order(ds$raw_P, ds$Uniprot_Accession), , drop = FALSE]
    labs <- if (species == "HUMAN") label_target(ds) else ds$Uniprot_ID
    mat <- matrix(NA_real_, nrow(ds), LIGAND_TOP_K)
    mapping <- list()
    for (j in seq_len(nrow(ds))) {
      file <- file.path(BASE_DIR, paste0("sea_result_", codes[i]), paste0("top10_", ds$Target_Chembl_ID[j], ".tsv"))
      v <- read_tsv(file)
      require_columns(v, c("Tanimoto_Score", "Known_Hit_ID", "Known_Hit_SMILES", "SMILES"))
      if (!nrow(v)) next
      score <- suppressWarnings(as.numeric(v$Tanimoto_Score))
      if (any(!is.finite(score) | score < 0 | score > 1)) stop("配体Tanimoto值不合法：", file)
      v$Tanimoto_numeric <- score
      v <- v[order(-v$Tanimoto_numeric, v$Known_Hit_ID), , drop = FALSE]
      v <- head(v, LIGAND_TOP_K)
      mat[j, seq_len(nrow(v))] <- v$Tanimoto_numeric
      mapping[[j]] <- data.frame(compound = titles[i], Species = species,
        Target_ChEMBL_ID = ds$Target_Chembl_ID[j], UniProt = ds$Uniprot_Accession[j],
        Target_label = labs[j], raw_P = ds$raw_P[j], Ligand_rank = seq_len(nrow(v)),
        Known_Hit_ID = v$Known_Hit_ID, Tanimoto = v$Tanimoto_numeric,
        Query_SMILES = v$SMILES, Known_Hit_SMILES = v$Known_Hit_SMILES,
        Source_file = basename(file))
    }
    stem <- paste0("B_SI_", codes[i], "_", species, "_ligand_similarity")
    write_csv(do.call(rbind, mapping), paste0(stem, "_mapping.csv"))
    wide <- data.frame(Target = labs, UniProt = ds$Uniprot_Accession,
                        Target_ChEMBL_ID = ds$Target_Chembl_ID, raw_P = ds$raw_P, mat)
    names(wide)[5:ncol(wide)] <- paste0("Ligand_rank_", seq_len(LIGAND_TOP_K))
    write_csv(wide, paste0(stem, "_matrix.csv"))
    n <- nrow(ds); ligand_height <- max(52, 36 + n * LIGAND_ROW_MM)
    pal <- palette256(LIGAND_COLOURS)
    draw_ligand <- function() {
      canvas(LIGAND_WIDTH_MM, ligand_height)
      text(5, ligand_height - 5, titles[i], adj = c(0, .5), font = 2, cex = 1.2)
      text(5, ligand_height - 10, paste0("Known-ligand similarity | ",
        if (species == "HUMAN") "Homo sapiens" else "Mus musculus"), adj = c(0, .5), cex = .94)
      if (species == "MOUSE") text(5, ligand_height - 15,
          "Mouse targets; these are not human-target hits", adj = c(0, .5), cex = .85)
      else text(5, ligand_height - 15, paste0(n, " human targets with exported ligand details"),
                adj = c(0, .5), cex = .85)
      x0 <- 31; x1 <- LIGAND_WIDTH_MM - 17
      cell_w <- (x1 - x0) / LIGAND_TOP_K
      row_h <- min(5, (ligand_height - 36) / n)
      ytop <- ligand_height - 23
      for (j in seq_len(n)) {
        yy <- ytop - (j - .5) * row_h
        text(x0 - 2, yy, labs[j], adj = c(1, .5), cex = .91)
        for (k in seq_len(LIGAND_TOP_K)) {
          xa <- x0 + (k - 1) * cell_w; xb <- xa + cell_w
          rect(xa + .08, yy - row_h * .47, xb - .08, yy + row_h * .47,
               col = map_colour(mat[j, k], 1, pal), border = NA)
          if (!is.finite(mat[j, k])) text((xa + xb) / 2, yy, "-", cex = .7)
          else if (LIGAND_SHOW_VALUES) text((xa + xb) / 2, yy, sprintf("%.2f", mat[j, k]),
               cex = .62, col = if (mat[j, k] > .68) "white" else "black")
        }
      }
      text(x0 + (seq_len(LIGAND_TOP_K) - .5) * cell_w, ytop + 2,
           seq_len(LIGAND_TOP_K), cex = .85)
      text((x0 + x1) / 2, ytop + 5.5, "Known-ligand rank within target", cex = .89)
      # 右侧细色条，固定0到1，所有配体图共享范围。
      bx0 <- x1 + 4; bx1 <- bx0 + 2.8; by0 <- max(13, ytop - n * row_h)
      by1 <- min(ytop, by0 + 45)
      yy <- seq(by0, by1, length.out = 257)
      rect(bx0, yy[-257], bx1, yy[-1], col = pal, border = NA)
      for (v in c(0, .5, 1)) {
        y <- by0 + v * (by1 - by0)
        segments(bx1, y, bx1 + .8, y, lwd = .5)
        text(bx1 + 1.5, y, format(v), adj = c(0, .5), cex = .76)
      }
      text(bx0 - .5, by1 + 3, "Tc", adj = c(0, .5), cex = .9)
      text(5, 5, "Tanimoto similarity; grey = unavailable. Ligand identities differ between rows.",
           adj = c(0, .5), cex = .78)
    }
    save_figure(stem, draw_ligand, LIGAND_WIDTH_MM, ligand_height, LIGAND_FONT_PT)
    ligand_audit[[length(ligand_audit) + 1L]] <- data.frame(compound = titles[i], species = species,
                                                         rows = nrow(mat), columns = ncol(mat))
  }
}
if (length(ligand_audit)) write_csv(do.call(rbind, ligand_audit), "B_SEA_ligand_panels_summary.csv")

writeLines(capture.output(dput(list(TOP_N = TOP_N, P_CUTOFF = P_CUTOFF, FONT_FAMILY = FONT_FAMILY,
  FONT_PT = FONT_PT, WIDTH_MM = WIDTH_MM, HEIGHT_MM = HEIGHT_MM, ROW_HEIGHT_MM = ROW_HEIGHT_MM,
  DPI = DPI, SHOW_VALUES = SHOW_VALUES, P_SCALE_MAX = P_SCALE_MAX, P_COLOURS = P_COLOURS,
  TC_COLOURS = TC_COLOURS, LIGAND_TOP_K = LIGAND_TOP_K, LIGAND_WIDTH_MM = LIGAND_WIDTH_MM,
  LIGAND_ROW_MM = LIGAND_ROW_MM, LIGAND_FONT_PT = LIGAND_FONT_PT))),
  file.path(OUT_DIR, "B_SEA_parameters.txt"), useBytes = TRUE)
writeLines(c(
  "SEA人体靶点主图：分别从两种化合物的完整结果中保留人类条目，按原始P值升序、UniProt编号次序排列，分别展示TOP_N个靶点。排名靠前不代表达到显著性阈值；截止位置的并列结果仅按编号截取用于排版，不改变全表阈值计数。",
  "蓝色列为-log10(原始P)，两化合物共享0至全人类结果真实最大值的色标；橙色列为原表MaxTc，固定0至1。二者分开色标，不相加、不做行标准化。黑点代表原始P<P_CUTOFF；P值未作多重检验校正，不能称FDR。",
  paste0("本次运行：4-HPAA有", sum(human[[1]]$passes_raw_P), "/", nrow(human[[1]]),
    "个人类靶点满足原始P<", P_CUTOFF, "；4-Pyridoxic acid有", sum(human[[2]]$passes_raw_P),
    "/", nrow(human[[2]]), "。正文显示各自排名前列的预测；仅带点者通过所设阈值。模型统计支持及结构相似度不能解释为结合亲和力、细胞活性或药效。"),
  "已知配体热图（SI）：从top10_CHEMBL*.tsv读取逐配体Tanimoto_Score，按每行靶点内的相似度降序展示。列表示该行的配体名次，各行同一列不代表同一化合物；具体Known_Hit_ID、SMILES、原文件名和P值均见mapping.csv。缺失保持NA，不填零。",
  "4-HPAA有43个人类靶点的配体详情。4-Pyridoxic acid仅有PNPO_MOUSE和P2RX1_MOUSE两项鼠靶点的配体详情，其图明确为Mus musculus，只适合补充说明，不能作为人体靶点命中证据。",
  "UniProt基因标签为2026-11-30精确编号查询后内嵌的显示字典，未覆盖条目保留UniProt entry简称；标签不参与筛选。",
  "SEA方法与网页：https://sea16.docking.org/sea_use_cases",
  "热图参考：Gehlenborg and Wong, Heat maps, Nature Methods (2012), https://www.nature.com/articles/nmeth.1902",
  "制图规范：https://research-figure-guide.nature.com/figures/preparing-figures-our-specifications/"
), file.path(OUT_DIR, "B_SEA_figure_captions.txt"), useBytes = TRUE)
print(do.call(rbind, summary_rows))
message("SEA图、原始绘图数据和图注已保存至：", OUT_DIR)
