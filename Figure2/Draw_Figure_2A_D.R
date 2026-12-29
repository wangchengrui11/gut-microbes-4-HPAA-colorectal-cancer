# Figure 2A-D. Ordination score plots for MTBLS8090.
# Each file is sorted independently by group and axes. Rows do not encode
# cross-panel pairings. Only the score columns and group labels are included.
# Axis percentages are from the original PCA summaries. No models are refit.
suppressPackageStartupMessages(library(ggplot2))
arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
here <- if (length(arg)) dirname(normalizePath(sub("^--file=", "", arg[1]))) else getwd()
pal <- c(Control="#3F3F46", CRC="#C54845")
draw_panel <- function(panel, assay, axes=NULL) {
  pca <- !is.null(axes)
  method <- if (pca) "PCA" else "OPLSDA"
  file <- paste0("Figure_2", panel, "_", assay, "_", method, ".csv")
  d <- read.csv(file.path(here, file), stringsAsFactors=FALSE)
  coords <- if (pca) c("PC1","PC2") else c("p1","o1")
  stopifnot(identical(names(d),c("group",coords)), nrow(d)==70,
            all(is.finite(as.matrix(d[coords]))))
  d$group <- factor(d$group, levels=names(pal))
  stopifnot(!anyNA(d$group), all(table(d$group)==35))
  names(d)[2:3] <- c("x","y")
  labs_xy <- if (pca) sprintf("PC%d (%.1f%%)", 1:2, axes) else
    c("Predictive score (p1)", "Orthogonal score (o1)")
  p <- ggplot(d,aes(x,y,colour=group)) +
    stat_ellipse(aes(fill=group), geom="polygon", colour=NA,
                 alpha=if (pca) 0.09 else 0.10, show.legend=FALSE)
  if (!pca) {
    p <- p + geom_hline(yintercept=0, linewidth=0.22, colour="#D9D9DE") +
      geom_vline(xintercept=0, linewidth=0.22, colour="#D9D9DE")
  }
  p <- p + geom_point(size=if (pca) 1.35 else 1.55, alpha=if (pca) 0.85 else 0.88) +
    scale_colour_manual(values=pal) + scale_fill_manual(values=pal) +
    labs(x=labs_xy[1], y=labs_xy[2], colour=NULL, fill=NULL) +
    theme_classic(base_size=8, base_family="sans") +
    theme(legend.position="top", axis.text=element_text(colour="black"))
  for (ext in c("pdf","png")) {
    ggsave(file.path(here,paste0("Figure_2",panel,".",ext)), plot=p,
           width=if (pca) 105 else 112, height=if (pca) 92 else 96,
           units="mm", dpi=600, bg="white")
  }
}
draw_panel("A", "RPLC", c(21.4,9.1))
draw_panel("B", "HILIC", c(16.4,12.1))
draw_panel("C", "RPLC")
draw_panel("D", "HILIC")
