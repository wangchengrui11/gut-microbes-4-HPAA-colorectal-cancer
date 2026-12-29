# Run Extract_GSE132465.py first. Pass its output folder if different from output/.
# The manuscript workbooks are the formatted copies of the three CSV tables.
arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
base <- if(length(arg)) dirname(normalizePath(sub("^--file=","",arg[1]))) else getwd()
out <- file.path(base,"output")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
a <- commandArgs(trailingOnly=TRUE)
src <- if(length(a)) a[1] else out
read <- function(n) read.csv(file.path(src,paste0("GSE132465_",n,".csv")),check.names=FALSE)
save_table <- function(df,name) write.csv(df,file.path(out,paste0(name,".csv")),row.names=FALSE)
sc <- read("donor_expression")
qc <- read("sample_QC")
markers <- read("marker_distribution")
stopifnot(nrow(qc)==34L, sum(qc$cells[qc$patient!="All"])==63689L)
save_table(qc,"Table_S6_Sample_QC")
ep <- subset(sc,cell_type=="Epithelial cells")
ep$mean_UMI <- ep$total_UMI / ep$cells
ep$detected <- 100*ep$positive_cells / ep$cells
d <- merge(subset(ep,tissue=="Normal"),subset(ep,tissue=="Tumor"),by=c("patient","gene"),suffixes=c(".N",".T"))
d1 <- subset(d,gene=="CA1")
d2 <- subset(d,gene=="CA2")
stopifnot(nrow(d1)==10,nrow(d2)==10,identical(d1$patient,d2$patient),all(d1$cells.N==d2$cells.N),all(d1$cells.T==d2$cells.T))
save_table(d[,c("patient","gene","cells.N","cells.T","mean_UMI.N","mean_UMI.T","detected.N","detected.T")],"Table_S7_Epithelial_sampling")
pairs <- merge(subset(sc,tissue=="Normal",select=-tissue),subset(sc,tissue=="Tumor",select=-tissue),
               by=c("patient","gene","cell_type"),suffixes=c(".N",".T"))
pairs$delta_detection_pp <- pairs$detection_pct.T-pairs$detection_pct.N
epi <- subset(pairs,cell_type=="Epithelial cells")
save_table(epi,"Table_S8_Epithelial_pairs")
paired=function(d){merge(d[d$tissue=="Normal",c("patient","CPM")],d[d$tissue=="Tumor",c("patient","CPM")],by="patient",suffixes=c(".normal",".tumor"))}
genes=c("CA1","CA2")
tests=do.call(rbind,lapply(genes,function(g){
  v=paired(ep[ep$gene==g,]);stopifnot(nrow(v)==10)
  p=wilcox.test(v$CPM.tumor,v$CPM.normal,paired=TRUE,exact=TRUE)$p.value
  data.frame(gene=g,n=nrow(v),normal=median(v$CPM.normal),tumor=median(v$CPM.tumor),decreases=sum(v$CPM.tumor<v$CPM.normal),p=p)
}));tests$BH=p.adjust(tests$p,"BH")
write.csv(tests,file.path(out,"Epithelial_paired_statistics.csv"),row.names=FALSE)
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
write.csv(dot_table, file.path(out, "Figure_4F_donor_medians.csv"), row.names = FALSE)
types <- cell_types
qc <- subset(qc,patient!="All")
qc <- qc[order(qc$tissue,qc$patient),]
q <- subset(sc,gene=="CA1")
counts <- xtabs(cells ~ interaction(patient,tissue) + cell_type,q)
counts <- counts[paste(qc$patient,qc$tissue,sep="."),types]
stopifnot(all(rowSums(counts)==qc$cells))
save_table(data.frame(qc[,1:3],unclass(counts),check.names=FALSE,row.names=NULL),"Figure_S3C_lineage_counts")
save_table(markers,"Figure_S4A_markers")
