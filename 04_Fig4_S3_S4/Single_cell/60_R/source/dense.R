# Font scaling for the physical panel width on the final A4 plate.
label_factor <- function() 0.71
# Additional epithelial analyses. Use this directory as the working directory.
# An optional rerun of extract_epithelial.R rebuilds the two-gene cell table from GEO.
library(grid)
cells <- read.csv("epithelial_counts.csv", stringsAsFactors=FALSE)
donors <- subset(read.csv("GSE132465_donor_expression.csv"),cell_type=="Epithelial cells")
stopifnot(nrow(cells)==18539,nrow(donors)==66,!anyDuplicated(cells$cell))
g <- c("CA1","CA2")
for(k in seq_len(nrow(donors))){
  r <- donors[k,]
  v <- cells[[r$gene]][cells$patient==r$patient & cells$tissue==r$tissue]
  stopifnot(length(v)==r$cells,sum(v)==r$gene_UMI,sum(v>0)==r$positive_cells)
}
save_csv <- function(d,n) write.csv(d,paste0("../dense_",n,".csv"),row.names=FALSE,na="")
summary_cells <- function(x) {
  n <- nrow(x)
  counts <- c(sum(x$CA1>0),sum(x$CA2>0),sum(x$CA1>0 & x$CA2>0))
  data.frame(tissue=x$tissue[1],patients=length(unique(x$patient)),cells=n,
      CA1_cells=counts[1],CA2_cells=counts[2],dual_cells=counts[3],
      CA1_pct=100*counts[1]/n,CA2_pct=100*counts[2]/n,dual_pct=100*counts[3]/n)
}
types <- do.call(rbind,lapply(split(cells,cells$subtype),function(z) {
  stopifnot(length(unique(z$tissue))==1)
  cbind(data.frame(subtype=z$subtype[1]),summary_cells(z))
}))
save_csv(types,"subtypes")
mat <- do.call(rbind,lapply(split(cells,list(cells$patient,cells$tissue),drop=TRUE),function(z) {
  cbind(data.frame(patient=z$patient[1]),summary_cells(z))
}))
pairs <- merge(subset(mat,tissue=="Normal"),subset(mat,tissue=="Tumor"),by="patient",suffixes=c("_N","_T"))
stopifnot(nrow(pairs)==10)
pairs <- pairs[,c("patient","cells_N","dual_cells_N","dual_pct_N","cells_T","dual_cells_T","dual_pct_T")]
pairs$change_pp <- pairs$dual_pct_T-pairs$dual_pct_N
save_csv(pairs,"codetection")
extra <- subset(donors,tissue=="Tumor" & !(patient %in% pairs$patient))
stopifnot(nrow(extra)==26)
extra$log2_1plus_CPM <- log2(1+extra$CPM)
save_csv(extra,"additional_tumours")
# Dimensions in mm. Set material scale only here, outside the data calculations.
mm <- function(v) unit(v,"mm")
top <- function(v) unit(1,"npc")-mm(v)
txt <- function(x,y,lab,size=10.4,just="centre",face=1,rot=0)
  grid.text(lab,mm(x),top(y),just=c(just,"centre"),rot=rot,
            gp=gpar(fontfamily="Times New Roman",fontsize=size*label_factor(),col="black",fontface=face))
dot <- function(x,y,fill,r=1.03,stroke=fill)grid.circle(mm(x),top(y),mm(r),gp=gpar(col=stroke,fill=fill,lwd=1))
ln <- function(x,y,u,v,wd=.7)grid.segments(mm(x),top(y),mm(u),top(v),gp=gpar(col="black",lwd=wd))
gene_col <- c("#46789B","#7B6488")
plot_start <- function(tag){
  dir.create("../panels",showWarnings=FALSE)
  png(paste0("../panels/dense_",tag,".png"),width=92,height=42,units="mm",res=600,type="cairo",bg="white")
  grid.newpage()
}
# Cell-level detection within existing epithelial subtypes. Denominators are printed per row.
subtype_panel <- function(tag,labels,subtypes){
  z <- types[match(subtypes,types$subtype),]
  stopifnot(!anyNA(z))
  plot_start(tag)
  on.exit(dev.off())
  x <- function(p) 30+p*.46
  y <- seq(8,27,length.out=nrow(z))
  dot(c(38,57),2.65,gene_col)
  txt(c(41,60),2.65,g,10.9,"left",3)
  txt(85,2.65,"Cells",10.4)
  txt(27.5,y,labels,10.2,"right")
  txt(85,y,format(z$cells,big.mark=",",trim=TRUE),10.3)
  dot(x(z$CA1_pct),y-1.08,gene_col[1],.94)
  dot(x(z$CA2_pct),y+1.08,gene_col[2],.94)
  at <- seq(0,100,25)
  ln(30,30.2,76,30.2);ln(x(at),30.2,x(at),31.2)
  txt(x(at),33.6,at,10)
  txt(53,39.35,"Cells with transcript (%)",10.8)
}
subtype_panel("I",c("Stem-like/TA","Intermediate","Goblet","Enterocyte 1","Enterocyte 2"),
 c("Stem-like/TA","Intermediate","Goblet cells","Mature Enterocytes type 1","Mature Enterocytes type 2"))
subtype_panel("J",paste0("CMS",1:4),paste0("CMS",1:4))
# One trace per donor between matched normal and tumour specimens.
plot_start("K")
dot(28,2.5,"white",1,"#DB791C");txt(31,2.5,"Normal",10.5,"left")
dot(57,2.5,"#C54845");txt(60,2.5,"Tumour",10.5,"left")
x <- seq(19,87,length.out=10)
y <- function(z) 27.4-.69*z
at <- c(0,10,20,30)
ln(14,y(30),14,29.5);ln(14,29.5,91,29.5)
ln(13,y(at),14,y(at));txt(12,y(at),at,10,"right")
txt(3,18.4,"Dual positive (%)",10.5,rot=90)
txt(x,33,sub("^SMC","",pairs$patient),10.4)
txt(52,39.3,"Patient",10.8)
ln(x,y(pairs$dual_pct_N),x,y(pairs$dual_pct_T))
dot(x,y(pairs$dual_pct_N),"white",1,"#DB791C")
dot(x,y(pairs$dual_pct_T),"#C54845")
dev.off()
# Additional tumours with no matched mucosa. Offset points horizontally to show ties.
plot_start("L")
x <- c(32,70)
y <- function(z)30-3.93*z
at <- seq(0,8,2)
ln(14,y(8)+3.7,14,32);ln(14,32,89,32)
at <- seq(0,6,2)
ln(13,y(at),14,y(at));txt(11.4,y(at),at,10,"right")
txt(4,16.9,expression(log[2]*"(1 + CPM)"),11,rot=90)
txt(x,37.7,g,11.5,face=3)
for(j in 1:2){
  v <- sort(extra$log2_1plus_CPM[extra$gene==g[j]])
  # Greedy symmetric packing preserves the exact value on the vertical scale.
  yy <- y(v)
  offsets <- c(0,as.numeric(rbind(1:13,-(1:13))))*2.63
  xx <- numeric(length(v))
  for(k in seq_along(v)){
    prev <- seq_len(k-1)
    ok <- vapply(offsets,function(w) all((xx[prev]-w)^2+(yy[prev]-yy[k])^2>=2.56^2),logical(1))
    xx[k] <- offsets[which(ok)[1]]
  }
  xx <- xx - mean(range(xx))
  ln(x[j]-15,median(yy),x[j]+15,median(yy),1.25)
  dot(x[j]+xx,yy,gene_col[j],1.15)
}
dev.off()
