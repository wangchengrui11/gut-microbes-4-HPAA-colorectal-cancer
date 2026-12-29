# Fig. S1A. Aggregate cohort counts.
label_factor <- function() 0.89
args <- grep("^--file=", commandArgs(FALSE), value=TRUE)
here <- if(length(args)) dirname(normalizePath(sub("^--file=","",args[1]))) else getwd()
library(grid)
font <- "Times New Roman"
resolution <- 600
pal <- c(Control="#356BA8",CRC="#CA5246")
sites <- c("ZellerG_2014","YuJ_2015")
cohorts <- c("Zeller 2014","Yu 2015")
groups <- names(pal)
getdata <- function(stem) read.csv(file.path(here,paste0(stem,".csv")),check.names=FALSE)
mm <- function(x) unit(x,"mm")
yy <- function(y) unit(1,"npc")-mm(y)
tx <- function(x,y,label,size=10.5,just="centre",face="plain",rot=0) {
  grid.text(label,x=mm(x),y=yy(y),just=c(just,"centre"),rot=rot,
            gp=gpar(fontfamily=font,fontsize=size*label_factor(),fontface=face,col="black"))
}
ln <- function(x1,y1,x2,y2,col="black",lwd=.72,lty=1) {
  grid.segments(mm(x1),yy(y1),mm(x2),yy(y2),gp=gpar(col=col,lwd=lwd,lty=lty,lineend="butt"))
}
rect <- function(x,y,w,h,fill,edge=NA,lwd=.72) {
  grid.rect(mm(x),yy(y),mm(w),mm(h),just=c("left","top"),gp=gpar(fill=fill,col=edge,lwd=lwd))
}
plotpanel <- function(stem,w,h,draw) {
  path <- file.path(here,paste0(stem,".png"))
  png(path,width=w,height=h,units="mm",res=resolution,type="cairo",bg="white")
  tryCatch({grid.newpage();draw()},finally=dev.off())
}

tab <- getdata("sample_counts")
cnt <- xtabs(n ~ dataset + group, tab)[sites, groups]
stopifnot(sum(cnt)==197, all(cnt > 0))
plotpanel("Figure_S1A",69,71,function(){
   at<-seq(0,60,20)
   fy<-function(v)54-40*v/max(at)
   ln(12,11,12,54);ln(12,54,67,54)
   ln(11,fy(at),12,fy(at));tx(10,fy(at),at,9.7,"right")
   tx(2.5,32,"Faecal samples",10.5,rot=90)
   for(j in 1:2){
    xx<-c(26,53)[j]+c(-4.5,4.5)
    v<-cnt[j,]
    rect(xx-3.7,fy(v),7.4,54-fy(v),pal)
    tx(xx,fy(v)-2.9,as.character(v),10)
   }
   tx(c(26,53),58.5,cohorts,10.5)
   rect(c(10,39),64,3,3,pal);tx(c(14.5,43.5),65.5,groups,10.5,'left')
 })
