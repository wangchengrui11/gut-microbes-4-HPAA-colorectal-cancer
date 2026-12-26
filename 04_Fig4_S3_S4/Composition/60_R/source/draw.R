# Use this source directory as the working directory.
# Required libraries: grid (bundled), jsonlite.
# All dimensions are mm. Panel letters are added in PowerPoint only.
library(grid)
args <- grep("^--file=", commandArgs(FALSE), value=TRUE)
base <- getwd()
out <- dirname(base)
dir.create(file.path(out,"panels"),showWarnings=FALSE)
dir.create(file.path(out,"tables"),showWarnings=FALSE)
font <- "Times New Roman"
dpi <- 600
N <- "#DB791C"; Tm <- "#C54845"
col_gene <- c("#356BA8","#704D96")
types <- c("Epithelial cells","Stromal cells","Myeloids","B cells","T cells","Mast cells")
short <- c("Epithelial","Stromal","Myeloid","B cells","T cells","Mast")
tints <- c("#BA4D54","#8271AF","#D98E31","#3A998C","#497EB7","#A2653D")
class_cols <- setNames(tints,types)
file_in <- function(name,ext=".csv") file.path(base,paste0("GSE132465_",name,ext))
read <- function(name) read.csv(file_in(name),stringsAsFactors=FALSE,check.names=FALSE)
tab <- function(df,name) write.csv(df,file.path(out,"tables",paste0("GSE132465_",name,".csv")),row.names=FALSE)
mm <- function(x) unit(x,"mm")
y <- function(v) unit(1,"npc")-mm(v)
txt <- function(x,v,label,size=11,just="left",face=1,rot=0) grid.text(label,mm(x),y(v),just=c(just,"centre"),rot=rot,gp=gpar(fontfamily=font,fontface=face,fontsize=size,col="black"))
seg <- function(x1,v1,x2,v2,col="black",lwd=.78,lty=1) grid.segments(mm(x1),y(v1),mm(x2),y(v2),gp=gpar(col=col,lwd=lwd,lty=lty,lineend="butt"))
dot <- function(x,v,r,fill,border=NA,w=.85) grid.circle(mm(x),y(v),mm(r),gp=gpar(col=border,fill=fill,lwd=w))
rect <- function(x,v,w,h,fill) grid.rect(mm(x),y(v),mm(w),mm(h),just=c("left","top"),gp=gpar(fill=fill,col=NA))
panel_list <- list()
panel <- function(tag,name,x,v,w,h,draw,figure=4) {
   f <- paste0("panels/",name,".png")
   panel_list[[length(panel_list)+1L]] <<- list(figure=figure,label=tag,asset=f,x=x,y=v,w=w,h=h,label_x=x,label_y=v-6)
   png(file.path(out,f), width=w,height=h,units="mm",res=dpi,type="cairo",bg="white")
   tryCatch({grid.newpage();draw()},finally=dev.off())
}
key <- function(x,v,width,palette,stopval,step) {
   n <- length(palette)
   rect(x+width*(0:(n-1))/n,v,width/n+.04,2.7,palette)
   vals <- seq(0,stopval,step)
   txt(x+width*vals/stopval,v+5.9,vals,9.9,"centre")
}
xyaxis <- function(x0,x1,yl,v,label=NULL) {
  seg(x0,yl,x1,yl)
  at <- x0+diff(c(x0,x1))*(v-min(v))/diff(range(v))
  seg(at,yl,at,yl+1.2)
  txt(at,yl+4.4,v,10.5,"centre")
  if(!is.null(label)) txt(mean(c(x0,x1)),yl+11.3,label,10.8,"centre")
}
pal1 <- colorRampPalette(c("#D6DEE8","#7AACC8","#365E98","#2E205E"),space="Lab")(101)
pal2 <- colorRampPalette(c("#F0F4F7","#C5DBE8","#70A4C6","#355982","#342855"),space="Lab")(101)
pick <- function(cs,val,upper) cs[1+round((length(cs)-1)*pmin(1,pmax(0,val/upper)))]
sc <- read("donor_expression")
cell_labels <- read("cell_labels")
qc <- read("sample_QC")
markers <- read("marker_distribution")
pairs <- merge(subset(sc,tissue=="Normal",select=-tissue),subset(sc,tissue=="Tumor",select=-tissue),
               by=c("patient","gene","cell_type"),suffixes=c(".N",".T"))
pairs$delta_detection_pp <- pairs$detection_pct.T-pairs$detection_pct.N
epi <- subset(pairs,cell_type==types[1])
genes <- c("CA1","CA2")
summary_all <- do.call(rbind,lapply(types,function(k) do.call(rbind,lapply(genes,function(g) {
  d <- subset(pairs,gene==g & cell_type==k)
  data.frame(cell_type=k,gene=g,pairs=nrow(d),normal_cells=sum(d$cells.N),tumour_cells=sum(d$cells.T),
             median_normal_CPM=median(d$CPM.N),median_tumour_CPM=median(d$CPM.T),
             median_normal_pct=median(d$detection_pct.N),median_tumour_pct=median(d$detection_pct.T),
             median_delta_detection_pp=median(d$delta_detection_pp))
}))))
stats <- do.call(rbind,lapply(genes,function(g) {
  d <- subset(epi,gene==g)
  stopifnot(nrow(d)==10)
  data.frame(subset(summary_all,gene==g & cell_type==types[1]),lower_tumour_CPM=sum(d$CPM.T<d$CPM.N),
    lower_tumour_detection=sum(d$delta_detection_pp<0),
    tumour_zero=sum(d$CPM.T==0),wilcoxon_p=wilcox.test(d$CPM.T,d$CPM.N,paired=TRUE,alternative="two.sided",exact=TRUE)$p.value)
}))
stats$BH_p <- p.adjust(stats$wilcoxon_p,method="BH")
tab(stats,"epithelial_statistics")
tab(summary_all,"matched_medians")
tab(epi,"epithelial_pairs")
for(f in c("donor_expression","marker_distribution","sample_QC","cell_labels")) tab(read(f),f)
panel_list <- list()
qc <- subset(qc,patient!="All")
qc <- qc[order(qc$tissue,qc$patient),]
q <- subset(sc,gene=="CA1")
counts <- xtabs(cells ~ interaction(patient,tissue) + cell_type,q)
counts <- counts[paste(qc$patient,qc$tissue,sep="."),types]
stopifnot(all(rowSums(counts)==qc$cells))
props <- counts/qc$cells
tab(data.frame(qc[,1:3],unclass(counts),check.names=FALSE,row.names=NULL),"composition")
sx <- seq(27,194,length.out=34)[-11]
scol <- ifelse(qc$tissue=="Normal",N,Tm)
panel("C","qc_by_specimen",6,157,198,67,function(){
   # The same ordered cells and specimens are used here and in the composition panel.
   lab <- c("UMIs","Genes","MT (%)")
   qname <- c("nUMI","nGene","mitochondrial_pct")
   txt(c(mean(sx[1:10]),mean(sx[11:33])),2.9,c("Normal mucosa","Tumour"),10.8,"centre")
   for(i in 1:3) {
      lower <- qc[[paste0(qname[i],"_Q1")]]
      upper <- qc[[paste0(qname[i],"_Q3")]]
      med <- qc[[paste0(qname[i],"_median")]]
      maxv <- c(40000,6000,16)[i]
      if(max(upper)>maxv) maxv <- ceiling(max(upper)/maxv*2)*maxv/2
      axisv <- c(0,maxv/2,maxv)
      yy <- function(z) 22+20.2*(i-1)-z*15/maxv
      txt(5,yy(maxv/2),lab[i],10.4,"centre",rot=90)
      seg(23,yy(0),23,yy(maxv))
      seg(21.8,yy(axisv),23,yy(axisv))
      txt(20.5,yy(axisv),format(axisv,trim=TRUE,scientific=FALSE),9.6,"right")
      seg(sx,yy(lower),sx,yy(upper),lwd=.72)
      dot(sx,yy(med),1.08,scol)
   }
},figure="S3")
panel("D","lineage_composition",6,230,198,59,function(){
  lx <- c(22.5,56,87,119,148,176)
  dot(lx,2.6,1.42,tints)
  txt(lx+3,2.6,short,10.6)
  yy <- function(z) 40-z*31
  y0 <- numeric(33)
  for(i in 1:6){
     y1 <- y0 + props[,i]
     rect(sx-1.89,yy(y1),3.78,yy(y0)-yy(y1),tints[i])
     y0 <- y1
  }
  seg(23,yy(0),23,yy(1))
  ticks <- c(0,.25,.50,.75,1)
  seg(21.8,yy(ticks),23,yy(ticks))
  txt(20.5,yy(ticks),ticks*100,9.8,"right")
  txt(5,yy(.5),"Cells (%)",10.8,"centre",rot=90)
  txt(sx,44,sub("SMC","",qc$patient),9.9,"centre")
  seg(c(25,sx[11]-2),47.2,c(sx[10]+2,196),47.2,lwd=.59)
  txt(c(mean(sx[1:10]),mean(sx[11:33])),51.2,c("Normal mucosa","Tumour"),10.8,"centre")
  txt(110.5,56.6,"Patient ID (SMC)",10.8,"centre")
},figure="S3")
