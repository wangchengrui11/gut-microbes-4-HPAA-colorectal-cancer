# Generate paired statistics and the Figure 4F donor summary from source/sc_donor.csv.
arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
base <- if(length(arg)) dirname(normalizePath(sub("^--file=","",arg[1]))) else getwd()
read <- function(n) read.csv(file.path(base,"source",paste0(n,".csv")), check.names=FALSE)
out <- file.path(base,"panels");dir.create(out,showWarnings=FALSE)
sc=read("sc_donor");ep=sc[sc$cell_type=="Epithelial cells",]
paired=function(d){merge(d[d$tissue=="Normal",c("patient","CPM")],d[d$tissue=="Tumor",c("patient","CPM")],by="patient",suffixes=c(".normal",".tumor"))}
genes=c("CA1","CA2")
tests=do.call(rbind,lapply(genes,function(g){
  v=paired(ep[ep$gene==g,]);stopifnot(nrow(v)==10)
  p=wilcox.test(v$CPM.tumor,v$CPM.normal,paired=TRUE,exact=TRUE)$p.value
  data.frame(gene=g,n=nrow(v),normal=median(v$CPM.normal),tumor=median(v$CPM.tumor),decreases=sum(v$CPM.tumor<v$CPM.normal),p=p)
}));tests$BH=p.adjust(tests$p,"BH")
write.csv(tests,file.path(out,"paired_statistics.csv"),row.names=FALSE)
# Single-cell dot plot. Each participant contributes one summary per tissue.
cell_types <- c("Epithelial cells", "Stromal cells", "Myeloids",
                "B cells", "T cells", "Mast cells")
cell_labels <- c("Epithelial", "Stromal", "Myeloid", "B cells", "T cells", "Mast cells")
tissues <- c("Normal", "Tumor")
genes_b <- c("CA1", "CA2")

dot_table <- do.call(rbind, lapply(cell_types, function(cell_type) {
  subset_sc <- sc[sc$cell_type == cell_type & sc$gene %in% genes_b, ]
  stopifnot(!anyDuplicated(subset_sc[c("patient", "tissue", "gene")]),
            all(subset_sc$cells > 0),
            all(subset_sc$positive_cells >= 0 & subset_sc$positive_cells <= subset_sc$cells))
  # Select participants with measurements for both genes in both tissues.
  present <- table(subset_sc$patient, factor(subset_sc$tissue, levels = tissues),
                   factor(subset_sc$gene, levels = genes_b))
  paired_ids <- dimnames(present)[[1]][apply(present == 1L, 1, all)]
  stopifnot(length(paired_ids) > 0)
  subset_sc <- subset_sc[subset_sc$patient %in% paired_ids, ]
  do.call(rbind, lapply(genes_b, function(gene) {
    do.call(rbind, lapply(tissues, function(tissue) {
      d <- subset_sc[subset_sc$gene == gene & subset_sc$tissue == tissue, ]
      data.frame(cell_type = cell_type, gene = gene, tissue = tissue,
                 paired_donors = nrow(d), median_CPM = median(d$CPM),
                 color_value = log2(1 + median(d$CPM)),
                 median_detected_percent = median(100 * d$positive_cells / d$cells))
    }))
  }))
}))
write.csv(dot_table, file.path(out, "celltype_dotplot_data.csv"), row.names = FALSE)
