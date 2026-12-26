# SwissTargetPrediction：两种化合物分别绘制热图（仅基础 R）。
# 直接运行本文件；原始输入不会被修改。PDF 为矢量图，PNG 默认为 600 dpi。
# ========================= 可自行调整的参数 =========================
BASE_DIR <- Sys.getenv("CRC_TARGET_BASE", unset = "")
if (!nzchar(BASE_DIR) || !dir.exists(BASE_DIR)) stop("Set CRC_TARGET_BASE to the target export directory.")
OUT_DIR <- Sys.getenv("CRC_PLOT_OUTPUT", unset = file.path(BASE_DIR, "R绘图输出_投稿版"))
TOP_N <- 20L                         # 每种化合物独立排名；第 TOP_N 位的并列全部保留
FONT_FAMILY <- "Arial"
FONT_PT <- 8                         # 基础字号，单位 pt
WIDTH_MM <- 90                      # 单幅图宽，单位 mm
HEIGHT_MM <- NULL                    # NULL 自动按行数计算；也可填写固定高度（mm）
DPI <- 600
SHOW_VALUES <- TRUE                  # TRUE 在格内标注概率和原始计数
PROBABILITY_DIGITS <- 3L
PROBABILITY_COLORS <- c("#F4F8FA", "#A2CBDA", "#4C90A8")
COUNT_COLORS <- c("#FFF9EF", "#F5D9B2", "#DCA056")
CELL_BORDER_COLOR <- "#FFFFFF"
TEXT_COLOR <- "#000000"
ROW_HEIGHT_MM <- 4.2                 # 自动高度时的行高；建议至少 3.8 mm
# ==================================================================

if (length(TOP_N) != 1L || !is.finite(TOP_N) || TOP_N < 1 || TOP_N != floor(TOP_N))
  stop("TOP_N 必须是正整数。")
if (!is.finite(WIDTH_MM) || WIDTH_MM < 70 || !is.finite(FONT_PT) || FONT_PT <= 0)
  stop("请设置有效的图宽（至少 70 mm）和字号。")
if (!is.null(HEIGHT_MM) && (length(HEIGHT_MM) != 1L || !is.finite(HEIGHT_MM) || HEIGHT_MM <= 0))
  stop("HEIGHT_MM 必须为 NULL 或正数。")
if (!capabilities("cairo")) stop("此 R 未提供 Cairo 图形设备，请使用带 Cairo 的 R 发行版。")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

INPUT_FILES <- c(
  "4-HPAA" = "SwissTargetPrediction/SwissTargetPrediction(4-HPAA).csv",
  "4-Pyridoxic acid" = "SwissTargetPrediction/SwissTargetPrediction(4-PA).csv"
)
OUTPUT_CODES <- c("4-HPAA" = "4HPAA", "4-Pyridoxic acid" = "4PA")

read_swiss <- function(relative_file) {
  path <- file.path(BASE_DIR, relative_file)
  if (!file.exists(path)) stop("找不到输入文件：", path)
  d <- read.table(path, header = TRUE, sep = ",", quote = "\"", comment.char = "",
                  check.names = FALSE, stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM", colClasses = "character", fill = FALSE)
  required <- c("Target", "Common name", "Uniprot ID", "ChEMBL ID", "Target Class",
                "Probability*", "Known actives (3D/2D)")
  if (!all(required %in% names(d))) stop("输入文件缺少字段：", paste(setdiff(required, names(d)), collapse = ", "))
  d$source_row <- seq_len(nrow(d))
  d$UniProt <- trimws(d[["Uniprot ID"]])
  d$gene_label <- trimws(d[["Common name"]])
  absent_label <- is.na(d$gene_label) | !nzchar(d$gene_label)
  d$gene_label[absent_label] <- d$UniProt[absent_label]
  d$probability <- suppressWarnings(as.numeric(d[["Probability*"]]))
  if (any(!is.finite(d$probability) | d$probability < 0 | d$probability > 1))
    stop("Probability* 含无效值或不在 0–1 范围内，请核对输入。")

  # 先清除导出文件中的不换行空格，再严格提取两个计数；无法解析时不填零。
  active_text <- gsub("\u00a0", " ", d[["Known actives (3D/2D)"]], fixed = TRUE)
  pattern <- "^\\s*([0-9]+)\\s*/\\s*([0-9]+)\\s*$"
  if (any(!grepl(pattern, active_text, perl = TRUE)))
    stop("Known actives (3D/2D) 的格式不能识别，请保留类似 10 / 7 的原始计数。")
  d$known_actives_3D <- as.numeric(sub(pattern, "\\1", active_text, perl = TRUE))
  d$known_actives_2D <- as.numeric(sub(pattern, "\\2", active_text, perl = TRUE))
  d$log10_1plus_3D <- log10(1 + d$known_actives_3D)
  d$log10_1plus_2D <- log10(1 + d$known_actives_2D)

  # 复合物具有多个 UniProt 编号，不拆成多个独立预测；另行导出原始记录。
  d$is_single_protein <- grepl("^[A-Z0-9]{6,10}$", d$UniProt)
  single <- d[d$is_single_protein, , drop = FALSE]
  if (!nrow(single)) stop("没有可用于绘图的单蛋白条目。")
  if (anyDuplicated(single$UniProt)) stop("发现重复的单蛋白 UniProt 编号，请先核对。")
  single <- single[order(-single$probability, single$source_row), , drop = FALSE]
  single$rank_with_ties <- rank(-single$probability, ties.method = "min")
  cutoff <- single$probability[min(TOP_N, nrow(single))]
  single$selected_for_plot <- single$probability >= cutoff
  selected <- single[single$selected_for_plot, , drop = FALSE]
  if (anyDuplicated(selected$gene_label)) {
    repeated <- duplicated(selected$gene_label) | duplicated(selected$gene_label, fromLast = TRUE)
    selected$gene_label[repeated] <- paste0(selected$gene_label[repeated], " [", selected$UniProt[repeated], "]")
  }
  list(all = d, single = single, selected = selected,
       excluded = d[!d$is_single_protein, , drop = FALSE], cutoff = cutoff, path = path)
}

DATA <- lapply(INPUT_FILES, read_swiss)

# 概率固定使用 0–1 色标。计数在两个化合物、3D/2D 两列间共用同一色标。
# 计数上限由两份完整单蛋白结果确定，调整 TOP_N 不会改变色标。
COUNT_MAX <- max(unlist(lapply(DATA, function(x)
  c(x$single$known_actives_3D, x$single$known_actives_2D))))
COUNT_COLOR_MAX <- if (COUNT_MAX > 0) log10(1 + COUNT_MAX) else 1
PROB_PALETTE <- grDevices::colorRampPalette(PROBABILITY_COLORS)(256)
COUNT_PALETTE <- grDevices::colorRampPalette(COUNT_COLORS)(256)

map_color <- function(value, palette, maximum) {
  palette[1L + floor(pmin(1, pmax(0, value / maximum)) * 255)]
}

write_csv <- function(d, filename) {
  write.csv(d, file.path(OUT_DIR, filename), row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

draw_colorbar <- function(left, right, bottom, top, palette, limits, title, ticks, labels = ticks) {
  breaks <- seq(left, right, length.out = length(palette) + 1L)
  rect(breaks[-length(breaks)], bottom, breaks[-1], top, col = palette, border = NA)
  text((left + right) / 2, top + 3.2, title, cex = 0.90, col = TEXT_COLOR)
  at <- left + (right - left) * (ticks - limits[1]) / diff(limits)
  segments(at, bottom, at, bottom - 0.7, col = TEXT_COLOR, lwd = 0.5)
  text(at, bottom - 2.6, labels, cex = 0.86, col = TEXT_COLOR)
}

draw_heatmap <- function(d, compound, height_mm) {
  par(mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), family = FONT_FAMILY,
      ps = FONT_PT, cex = 1, xpd = FALSE, xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(xlim = c(0, WIDTH_MM), ylim = c(0, height_mm))

  # 用物理尺寸定位，避免因目标数量不同而产生过大的文字或色块。
  heat_top <- height_mm - 24
  heat_bottom <- 24
  row_height <- (heat_top - heat_bottom) / nrow(d)
  if (row_height < 3.5)
    warning("当前高度对应行高小于 3.5 mm；请增大 HEIGHT_MM 或减少 TOP_N。")
  prob_left <- WIDTH_MM * 0.29
  prob_right <- WIDTH_MM * 0.54
  count3_left <- WIDTH_MM * 0.56
  count3_right <- WIDTH_MM * 0.73
  count2_left <- WIDTH_MM * 0.75
  count2_right <- WIDTH_MM * 0.92
  centers <- c((prob_left + prob_right) / 2,
               (count3_left + count3_right) / 2, (count2_left + count2_right) / 2)

  text(WIDTH_MM * 0.04, height_mm - 4.5, compound, adj = c(0, 0.5), font = 2,
       cex = 1.12, col = TEXT_COLOR)
  text(WIDTH_MM * 0.04, height_mm - 10,
       paste0("SwissTargetPrediction | top ", TOP_N, " + ties; n = ", nrow(d)),
       adj = c(0, 0.5), cex = 0.86, col = TEXT_COLOR)
  text(centers[1], heat_top + 4.6, "Probability", col = TEXT_COLOR, cex = 0.95)
  text((count3_left + count2_right) / 2, heat_top + 8.5,
       "Similar actives (n)", col = TEXT_COLOR, cex = 0.90)
  text(centers[2:3], heat_top + 4.0, c("3D", "2D"), col = TEXT_COLOR, cex = 0.95)

  for (i in seq_len(nrow(d))) {
    top <- heat_top - (i - 1) * row_height
    bottom <- top - row_height
    y <- (top + bottom) / 2
    pad <- 0.13
    rect(prob_left, bottom + pad, prob_right, top - pad,
         col = map_color(d$probability[i], PROB_PALETTE, 1), border = CELL_BORDER_COLOR, lwd = 0.35)
    rect(count3_left, bottom + pad, count3_right, top - pad,
         col = map_color(d$log10_1plus_3D[i], COUNT_PALETTE, COUNT_COLOR_MAX), border = CELL_BORDER_COLOR, lwd = 0.35)
    rect(count2_left, bottom + pad, count2_right, top - pad,
         col = map_color(d$log10_1plus_2D[i], COUNT_PALETTE, COUNT_COLOR_MAX), border = CELL_BORDER_COLOR, lwd = 0.35)
    text(prob_left - 2.2, y, d$gene_label[i], adj = c(1, 0.5), col = TEXT_COLOR)
    if (SHOW_VALUES) {
      vals <- c(formatC(d$probability[i], format = "f", digits = PROBABILITY_DIGITS),
                as.character(d$known_actives_3D[i]), as.character(d$known_actives_2D[i]))
      text(centers, rep(y, 3), vals, cex = 0.92, col = TEXT_COLOR)
    }
  }

  draw_colorbar(WIDTH_MM * 0.08, WIDTH_MM * 0.43, 9, 12.2,
                PROB_PALETTE, c(0, 1), "Probability", c(0, 0.5, 1))
  count_ticks <- pretty(c(0, COUNT_COLOR_MAX), n = 3)
  count_ticks <- count_ticks[count_ticks >= 0 & count_ticks < COUNT_COLOR_MAX - 0.12 * COUNT_COLOR_MAX]
  count_ticks <- c(count_ticks, COUNT_COLOR_MAX)
  draw_colorbar(WIDTH_MM * 0.56, WIDTH_MM * 0.91, 9, 12.2,
                COUNT_PALETTE, c(0, COUNT_COLOR_MAX), "log10(1 + n)", count_ticks,
                labels = format(round(count_ticks, 2), trim = TRUE, scientific = FALSE))
}

save_heatmap <- function(d, compound, filename_stem) {
  height <- if (is.null(HEIGHT_MM)) 48 + nrow(d) * ROW_HEIGHT_MM else HEIGHT_MM
  if (height < 60) stop("图高过小，无法容纳表头和色条。")
  for (format in c("pdf", "png")) {
    local({
      if (format == "pdf") {
        grDevices::cairo_pdf(file.path(OUT_DIR, paste0(filename_stem, ".pdf")),
          width = WIDTH_MM / 25.4, height = height / 25.4,
          family = FONT_FAMILY, pointsize = FONT_PT, bg = "white")
      } else {
        grDevices::png(file.path(OUT_DIR, paste0(filename_stem, ".png")),
          width = WIDTH_MM, height = height, units = "mm", res = DPI,
          type = "cairo", family = FONT_FAMILY, pointsize = FONT_PT, bg = "white")
      }
      on.exit(grDevices::dev.off(), add = TRUE)
      draw_heatmap(d, compound, height)
    })
  }
  height
}

SUMMARY <- data.frame()
for (compound in names(DATA)) {
  item <- DATA[[compound]]
  prefix <- paste0("A_Swiss_", OUTPUT_CODES[[compound]])
  write_csv(item$all, paste0(prefix, "_all_records.csv"))
  write_csv(item$single, paste0(prefix, "_all_single_proteins.csv"))
  write_csv(item$selected, paste0(prefix, "_plotted_data.csv"))
  write_csv(item$excluded, paste0(prefix, "_excluded_complex_records.csv"))
  height <- save_heatmap(item$selected, compound, paste0(prefix, "_heatmap"))
  SUMMARY <- rbind(SUMMARY, data.frame(compound = compound, source_records = nrow(item$all),
    single_protein_records = nrow(item$single), excluded_complex_records = nrow(item$excluded),
    top_n_requested = TOP_N, actual_plotted_rows = nrow(item$selected), probability_cutoff = item$cutoff,
    width_mm = WIDTH_MM, height_mm = height, stringsAsFactors = FALSE))
}
write_csv(SUMMARY, "A_Swiss_plot_summary.csv")

caption <- c(
  "SwissTargetPrediction 分别绘制两种化合物的预测靶点谱。",
  paste0("每份导出表中仅保留具有单个 UniProt 编号的蛋白条目，按原始 Probability* 降序排列，",
         "选取前 ", TOP_N, " 位并保留截点处全部并列条目。复合物未拆分，已另行导出。"),
  "蓝色表示原始预测概率，两幅图统一使用 0–1 色标。该概率以查询分子具有生物活性为前提，不代表结合亲和力、表达量或两种化合物的药效强弱。",
  "3D 和 2D 两列取自原始 Known actives (3D/2D) 字段，表示可查看的相似已知活性化合物数量。它们不是生物学重复、不是独立验证次数，也不是对查询化合物的实验证实。",
  "橙色按 log10(1+n) 映射计数；两图、3D/2D 两列共用同一色标，其上限取两份完整单蛋白结果中的最大计数。格内显示未变换的原始整数。两个计数可能涉及重叠化合物，未相加。",
  "两图各自排序，不同行之间不能按排名直接当作相同靶点比较。未进入某份导出结果不等于预测概率为零，也不等于没有活性。",
  "Data source: user-exported SwissTargetPrediction results; https://www.swisstargetprediction.ch/help_results.php",
  paste0("本次实际显示：", paste(paste0(SUMMARY$compound, " = ", SUMMARY$actual_plotted_rows, " 行"), collapse = "; "))
)
writeLines(enc2utf8(caption), file.path(OUT_DIR, "A_Swiss_caption.txt"), useBytes = TRUE)
parameters <- c(
  "SwissTargetPrediction separate heatmaps | parameters and provenance",
  paste0("BASE_DIR = ", BASE_DIR), paste0("OUT_DIR = ", OUT_DIR),
  paste0("TOP_N = ", TOP_N), paste0("FONT_FAMILY = ", FONT_FAMILY),
  paste0("FONT_PT = ", FONT_PT), paste0("WIDTH_MM = ", WIDTH_MM),
  paste0("HEIGHT_MM = ", if (is.null(HEIGHT_MM)) "NULL (automatic)" else HEIGHT_MM),
  paste0("ROW_HEIGHT_MM = ", ROW_HEIGHT_MM), paste0("DPI = ", DPI),
  paste0("SHOW_VALUES = ", SHOW_VALUES), paste0("PROBABILITY_DIGITS = ", PROBABILITY_DIGITS),
  paste0("PROBABILITY_COLORS = ", paste(PROBABILITY_COLORS, collapse = ", ")),
  paste0("COUNT_COLORS = ", paste(COUNT_COLORS, collapse = ", ")),
  "Probability scale = [0, 1]",
  paste0("Maximum original count across both full single-protein tables = ", COUNT_MAX),
  paste0("Count color scale = [0, ", format(COUNT_COLOR_MAX, digits = 10), "] in log10(1+n)"),
  paste0("Input: ", vapply(DATA, function(x) x$path, character(1))),
  "", capture.output(print(SUMMARY, row.names = FALSE)), "", capture.output(sessionInfo())
)
writeLines(enc2utf8(parameters), file.path(OUT_DIR, "A_Swiss_parameters.txt"), useBytes = TRUE)
print(SUMMARY, row.names = FALSE)
message("Swiss 两幅图及数据已保存至：", OUT_DIR)
