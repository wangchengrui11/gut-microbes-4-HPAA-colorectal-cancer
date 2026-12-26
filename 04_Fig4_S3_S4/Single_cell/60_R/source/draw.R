# Font scaling for the physical panel width on the final A4 plate.
label_factor <- function() if(round(dev.size("in")[2]*25.4)==81 && round(dev.size("in")[1]*25.4)==115)1.22 else if(round(dev.size("in")[2]*25.4)==92)1.08 else 1.00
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
col_gene <- c("#46789B","#7B6488")
types <- c("Epithelial cells","Stromal cells","Myeloids","B cells","T cells","Mast cells")
short <- c("Epithelial","Stromal","Myeloid","B cells","T cells","Mast")
tints <- c("#BA4D54","#8271AF","#D98E31","#3A998C","#497EB7","#A2653D")
class_cols <- setNames(tints,types)
file_in <- function(name,ext=".csv") file.path(base,paste0("GSE132465_",name,ext))
read <- function(name) read.csv(file_in(name),stringsAsFactors=FALSE,check.names=FALSE)
tab <- function(df,name) write.csv(df,file.path(out,"tables",paste0("GSE132465_",name,".csv")),row.names=FALSE)
mm <- function(x) unit(x,"mm")
y <- function(v) unit(1,"npc")-mm(v)
txt <- function(x,v,label,size=11,just="left",face=1,rot=0) grid.text(label,mm(x),y(v),just=c(just,"centre"),rot=rot,gp=gpar(fontfamily=font,fontface=face,fontsize=size*label_factor(),col="black"))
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
# Gene markers provide an independent display of the original annotation, not new clustering.
show_markers <- c("EPCAM","KRT19","COL1A1","DCN","LYZ","LST1","MS4A1","CD79A","CD3D","CD3E","TPSAB1","TPSB2")
rowy <- seq(14.5,50,by=7.1)
panel("C","lineage_markers",6,109,115,81,function(){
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
panel("E","epithelial_expression",6,199,115,92,function(){
    a <- c(23,72.5)
    b <- c(62,111.5)
    dots <- seq(9.2,62,length.out=10)
    txt(1,3,"Patient",10.9)
    txt(1,dots,sort(unique(epi$patient)),10.5)
    for(j in 1:2) {
      d <- subset(epi,gene==genes[j])
      f <- function(q) a[j]+(b[j]-a[j])*log2(1+q)/10
      txt(mean(c(a[j],b[j])),3,genes[j],11.8,"centre",4)
      seg(f(d$CPM.N),dots,f(d$CPM.T),dots,lwd=.68)
      dot(f(d$CPM.N),dots,1.53,"white",N,1.18)
      dot(f(d$CPM.T),dots,1.55,Tm)
      xyaxis(a[j],b[j],66.2,c(0,2,4,6,8,10))
    }
    txt(66,78.6,expression("Epithelial expression,  "*log[2]*"(1 + CPM)"),11,"centre")
    dot(26,87.7,1.53,"white",N,1.18); txt(29.5,87.7,"Normal mucosa",10.8)
    dot(74,87.7,1.55,Tm); txt(77.5,87.7,"Tumour",10.8)
})
panel("F","epithelial_detection",126,199,78,92,function(){
    axisstart <- 14; axisend <- 75
    mapx <- function(p) axisend+(axisend-axisstart)*p/100
    mid <- c(18.3,49.0)
    txt(1,mid,genes,11.4,"left",4)
    xmed <- mapx(stats$median_delta_detection_pp)
    seg(xmed,3.2,xmed,62.6,col_gene,.96,"44")
    for(j in 1:2) {
      d <- subset(epi,gene==genes[j])
      xx <- sort(mapx(d$delta_detection_pp))
      yy <- numeric(length(xx))
      # Symmetric vertical stacking keeps each original x value.
      for(i in seq_along(xx)) {
         yy[i] <- Filter(function(level) !any(abs(xx[seq_len(i-1)]-xx[i])<3.5 &
                                              yy[seq_len(i-1)]==level),
                        c(0,1,-1,2,-2,3,-3))[1]
      }
      dot(xx,mid[j]+3.48*yy,1.63,col_gene[j],border="white",w=.4)
    }
    xyaxis(axisstart,axisend,66.2,c(-100,-75,-50,-25,0))
    txt(39,78.6,"Change in detection (percentage points)",10.8,"centre")
    txt(10,87.7,"Median:",10.8)
    seg(c(33,55),84.4,c(33,55),91,col_gene,1.05,"33")
    txt(c(36.2,58.2),87.7,genes,11,"left",3)
})
