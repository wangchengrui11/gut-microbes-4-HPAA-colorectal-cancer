# Figure 4F. Run from this directory with the donor median table.
suppressPackageStartupMessages(library(grid))
d <- read.csv("celltype_dotplot_data.csv",stringsAsFactors=FALSE)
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
png("../F.png",width=w,height=h,units="mm",res=600,type="cairo",bg="white")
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
