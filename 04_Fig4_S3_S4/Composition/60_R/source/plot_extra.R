# Use this source directory as the working directory.
# Independent paired sampling checks for GSE132465.
library(grid)
args <- grep("^--file=",commandArgs(FALSE),value=TRUE)
base <- getwd()
output <- file.path(dirname(base),"panels")
dir.create(output,showWarnings=FALSE,recursive=TRUE)
font <- "Times New Roman"
dpi <- 600L
sc <- read.csv(file.path(base,"GSE132465_donor_expression.csv"),stringsAsFactors=FALSE)
ep <- subset(sc,cell_type=="Epithelial cells")
ep$mean_UMI <- ep$total_UMI / ep$cells
ep$detected <- 100*ep$positive_cells / ep$cells
d <- merge(subset(ep,tissue=="Normal"),subset(ep,tissue=="Tumor"),by=c("patient","gene"),suffixes=c(".N",".T"))
d1 <- subset(d,gene=="CA1")
d2 <- subset(d,gene=="CA2")
stopifnot(nrow(d1)==10,nrow(d2)==10,identical(d1$patient,d2$patient),all(d1$cells.N==d2$cells.N),all(d1$cells.T==d2$cells.T))
mm <- function(v) unit(v,"mm")
top <- function(v) unit(1,"npc")-mm(v)
txt <- function(x,y,s,sz=10.6,j="centre",r=0) grid.text(s,mm(x),top(y),just=c(j,"centre"),rot=r,gp=gpar(col="black",fontfamily=font,fontsize=sz))
ln <- function(x1,y1,x2,y2,l=.7) grid.segments(mm(x1),top(y1),mm(x2),top(y2),gp=gpar(lwd=l,col="black",lineend="butt"))
ptN <- function(x,y) grid.circle(mm(x),top(y),mm(1.37),gp=gpar(fill="white",col="#DB791C",lwd=1.16))
ptT <- function(x,y) grid.circle(mm(x),top(y),mm(1.39),gp=gpar(fill="#C54845",col=NA))
plotpair <- function(filename,d,var,axis,at,labels=at,fun=identity){
  n <- d[[paste0(var,".N")]]; t <- d[[paste0(var,".T")]]
  a <- fun(at)
  stopifnot(all(fun(c(n,t))>=min(a)),all(fun(c(n,t))<=max(a)))
  x <- seq(24,86,length.out=nrow(d))
  y <- function(v) 47.4-(fun(v)-min(a))/diff(range(a))*37.8
  png(file.path(output,paste0(filename,".png")),width=90,height=65,units="mm",res=dpi,bg="white",type="cairo")
  tryCatch({
     grid.newpage()
     ptN(20.8,3.2);txt(24.2,3.2,"Normal mucosa",10.6,"left")
     ptT(61.8,3.2);txt(65.2,3.2,"Tumour",10.6,"left")
     txt(3.3,29.5,axis,11.0,r=90)
     ln(20.2,9.6,20.2,49.7)
     ln(19,y(at),20.2,y(at))
     txt(17.9,y(at),labels,10.1,"right")
     ln(20.2,49.7,89.2,49.7)
     ln(x,49.7,x,50.8)
     txt(x,54.2,sub("SMC","",d$patient),10.2)
     txt(54.8,61.0,"Patient ID (SMC)",11)
     ln(x,y(n),x,y(t),.69)
     ptN(x,y(n));ptT(x,y(t))
  },finally=dev.off())
  data.frame(panel=filename,paired_patients=length(n),normal_min=min(n),normal_median=median(n),normal_max=max(n),tumour_min=min(t),tumour_median=median(t),tumour_max=max(t),higher_in_tumour=sum(t>n),lower_in_tumour=sum(t<n))
}
summary <- rbind(
  plotpair("paired_epithelial_yield",d1,"cells","Epithelial cells",c(10,30,100,300,1000,2000),fun=log10),
  plotpair("paired_epithelial_umi",d1,"mean_UMI","Mean UMIs per cell",seq(0,25000,5000)),
  plotpair("paired_CA1_detection",d1,"detected",expression(italic(CA1)*"-positive cells (%)"),seq(0,40,10)),
  plotpair("paired_CA2_detection",d2,"detected",expression(italic(CA2)*"-positive cells (%)"),seq(0,80,20))
)
write.csv(summary,file.path(output,"paired_summary.csv"),row.names=FALSE)
write.csv(d[,c("patient","gene","cells.N","cells.T","mean_UMI.N","mean_UMI.T","detected.N","detected.T")],file.path(output,"paired_individual.csv"),row.names=FALSE)
