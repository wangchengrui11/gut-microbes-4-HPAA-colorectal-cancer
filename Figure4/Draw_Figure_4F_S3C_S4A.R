# Plot the bundled summaries or use freshly generated data by passing output/ as the argument.
arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
base <- if(length(arg)) dirname(normalizePath(sub("^--file=","",arg[1]))) else getwd()
out <- file.path(base,"output")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
a <- commandArgs(trailingOnly=TRUE)
src <- if(length(a)) a[1] else base
suppressPackageStartupMessages(library(grid))
input <- file.path(src,"Figure_4F_donor_medians.csv")
d <- read.csv(input,stringsAsFactors=FALSE)
lev <- c("Epithelial cells","Stromal cells","Myeloids","B cells","T cells","Mast cells")
genes <- c("CA1","CA2")
groups <- c("Normal","Tumor")
stopifnot(nrow(d)==24L,!anyNA(d),all(table(d$gene,d$tissue,d$cell_type)==1),
          setequal(d$cell_type,lev),setequal(d$gene,genes),setequal(d$tissue,groups),
          all(d$paired_donors==ifelse(d$cell_type=="Mast cells",2L,10L)),
          max(abs(log2(1+d$median_CPM)-d$color_value))<1e-10,
          all(d$color_value>=0 & d$color_value<=9),
          all(d$median_detected_percent>=0 & d$median_detected_percent<=65),
          all((d$median_detected_percent==0)==(d$median_CPM==0)))
w <- 65; h <- 64; fs <- 8
u <- function(x)unit(x,"mm")
y <- function(v)unit(1,"npc")-u(v)
txt <- function(x,v,s,j="centre",face=1,sz=fs)
 grid.text(s,u(x),y(v),just=c(j,"centre"),gp=gpar(fontfamily="Times New Roman",fontsize=sz,fontface=face,col="black"))
# Area is directly proportional to the median percentage of cells with
# detectable transcript. Zero medians leave the corresponding positions empty.
rad <- function(z)2.77*sqrt(z/65)
pal <- colorRampPalette(c("#D6DEE8","#7AACC8","#365E98","#2E205E"),space="Lab")(361)
colval <- function(z)pal[1+round(z/9*(length(pal)-1))]
bubble <- function(x,v,z,fill)grid.circle(u(x),y(v),u(rad(z)),gp=gpar(fill=fill,col=NA))
xx <- c(22,33.2,46.8,58)
yy <- seq(12.6,42.1,length.out=6)
ix <- 2*(match(d$gene,genes)-1)+match(d$tissue,groups)
iy <- match(d$cell_type,lev)
png(file.path(out,"Figure_4F.png"),width=w,height=h,units="mm",res=600,type="cairo",bg="white")
tryCatch({
 grid.newpage()
 txt(c(27.6,52.4),2.4,c("CA I","CA II"),face=2,sz=8.3)
 txt(xx,6.65,rep(c("Normal","Tumour"),2),sz=7.55)
 txt(15.2,yy,c("Epithelial","Stromal","Myeloid","B cells","T cells","Mast"),"right")
 sel <- d$median_detected_percent>0
 bubble(xx[ix[sel]],yy[iy[sel]],d$median_detected_percent[sel],colval(d$color_value[sel]))
 txt(.85,49.7,"Detected (%)","left",sz=7.8)
 pct <- c(2,10,30,60)
 keyx <- c(20.7,29.1,39.9,53)
 bubble(keyx,49.7,pct,"#658CAE")
 txt(keyx+rad(pct)+.9,49.7,pct,"left",sz=7.8)
 txt(.85,57.6,expression(log[2]*"(1 + median CPM)"),"left",sz=7.8)
 n <- length(pal)
 grid.rect(u(28.4 + (seq_len(n)-1)*33.3/n),y(55.1),u(33.3/n+.05),u(2.95),
           just=c("left","top"),gp=gpar(col=NA,fill=pal))
 txt(28.4+(0:3)*11.1,60.6,c(0,3,6,9),sz=7.7)
},finally=dev.off())

font <- "Times New Roman"
dpi <- 600
N <- "#DB791C"; Tm <- "#C54845"
col_gene <- c("#356BA8","#704D96")
types <- c("Epithelial cells","Stromal cells","Myeloids","B cells","T cells","Mast cells")
short <- c("Epithelial","Stromal","Myeloid","B cells","T cells","Mast")
tints <- c("#BA4D54","#8271AF","#D98E31","#3A998C","#497EB7","#A2653D")
class_cols <- setNames(tints,types)
mm <- function(x) unit(x,"mm")
y <- function(v) unit(1,"npc")-mm(v)
txt <- function(x,v,label,size=11,just="left",face=1,rot=0) grid.text(label,mm(x),y(v),just=c(just,"centre"),rot=rot,gp=gpar(fontfamily=font,fontface=face,fontsize=size,col="black"))
seg <- function(x1,v1,x2,v2,col="black",lwd=.78,lty=1) grid.segments(mm(x1),y(v1),mm(x2),y(v2),gp=gpar(col=col,lwd=lwd,lty=lty,lineend="butt"))
dot <- function(x,v,r,fill,border=NA,w=.85) grid.circle(mm(x),y(v),mm(r),gp=gpar(col=border,fill=fill,lwd=w))
rect <- function(x,v,w,h,fill) grid.rect(mm(x),y(v),mm(w),mm(h),just=c("left","top"),gp=gpar(fill=fill,col=NA))
panel <- function(name,w,h,draw) {
  png(file.path(out,paste0(name,".png")),width=w,height=h,units="mm",res=dpi,type="cairo",bg="white")
  tryCatch({grid.newpage();draw()},finally=dev.off())
}
qc <- read.csv(file.path(src,"Figure_S3C_lineage_counts.csv"),check.names=FALSE)
stopifnot(nrow(qc)==33L,all(rowSums(qc[types])==qc$cells))
props <- as.matrix(qc[types])/qc$cells
sx <- seq(27,194,length.out=34)[-11]
panel("Figure_S3C",198,59,function(){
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
})
key <- function(x,v,width,palette,stopval,step) {
   n <- length(palette)
   rect(x+width*(0:(n-1))/n,v,width/n+.04,2.7,palette)
   vals <- seq(0,stopval,step)
   txt(x+width*vals/stopval,v+5.9,vals,9.9,"centre")
}
pal1 <- colorRampPalette(c("#D6DEE8","#7AACC8","#365E98","#2E205E"),space="Lab")(101)
pick <- function(cs,val,upper) cs[1+round((length(cs)-1)*pmin(1,pmax(0,val/upper)))]
markers <- read.csv(file.path(src,"Figure_S4A_markers.csv"))
show_markers <- c("EPCAM","KRT19","COL1A1","DCN","LYZ","LST1","MS4A1","CD79A","CD3D","CD3E","TPSAB1","TPSB2")
rowy <- seq(14.5,50,by=7.1)
panel("Figure_S4A",115,81,function(){
    xs <- seq(27,110,length.out=12)
    m <- subset(markers,gene %in% show_markers)
    txt(21.6,rowy,short,10.7,"right")
    r <- function(v) 2.94*sqrt(v/100)
    dot(xs[match(m$gene,show_markers)],rowy[match(m$annotated_class,types)],r(m$detection_pct),pick(pal1,m$ln1p_mean_cp10k,6))
    txt(xs+1,54.4,show_markers,10,"right",3,55)
    txt(7,3.5,"Detected (%)",10.6)
    dot(c(35,57,81,103),3.5,r(c(10,25,50,100)),"#658CAE")
    txt(c(39,61,85,107),3.5,c(10,25,50,100),10.3)
    txt(3.8,75.2,"ln(1 + mean CP10K)",10.6)
    key(44,72,64,pal1,6,2)
})
