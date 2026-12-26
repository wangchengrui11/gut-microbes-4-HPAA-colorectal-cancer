# Figure 4C. Run Rscript --vanilla plot_target_effects.R from this directory.
ca_label <- c("CA1"="CA I","CA2"="CA II","CA3"="CA III","CA4"="CA IV","CA5A"="CA VA","CA5B"="CA VB","CA6"="CA VI","CA7"="CA VII","CA9"="CA IX","CA12"="CA XII","CA14"="CA XIV")
shown <- function(z) ifelse(z %in% names(ca_label),unname(ca_label[z]),z)
face_ca <- function(x) ifelse(x %in% c("CA1","CA2"),2L,ifelse(x %in% names(ca_label),1L,3L))
cmd <- grep("^--file=",commandArgs(FALSE),value=TRUE)
if(length(cmd)) setwd(dirname(normalizePath(sub("^--file=","",cmd[1]))))
library(grid)
dest <- "80_R_Output"
dir.create(dest,showWarnings=FALSE)
# R 4.5.1. Gene-level effects in the dataset-adjusted bulk analysis.
target_path <- "60_R/targets18.csv"
if (!file.exists(target_path)) {
  target_path <- file.path(Sys.getenv("CRC_FIGURE_OUT", file.path("..", "Target_expression", "results")), "F06_05_plotted_data.csv")
}
dat <- read.csv(target_path,check.names=FALSE,na.strings=c("","NA"))
ok <- with(dat,is.finite(logFC)&is.finite(FDR)&FDR<0.05&abs(logFC)>=0.5)
z <- dat[ok,]
z <- z[order(-z$logFC),]
stopifnot(!anyDuplicated(z$gene),nrow(z)==8,all(z$DE_confirmed))
write.csv(z[,c("gene","logFC","FDR")],"80_R_Output/C_values.csv",row.names=FALSE)
diverge <- function(){
 grid.newpage()
 pushViewport(viewport(x=unit(11.6,"mm"),y=unit(10,"mm"),width=unit(53.6,"mm"),height=unit(53,"mm"),just=c("left","bottom"),xscale=c(-6.9,4.85),yscale=c(.5,8.5)))
 x <- function(x)unit(x,"native")
 tj <- function(size,face=1)gpar(fontfamily="Times New Roman",fontsize=size,fontface=face,col="black")
 t <- seq(-6,4,by=2)
 grid.segments(x(t),0,x(t),1,gp=gpar(col="#D4D7D9",lwd=.78))
 grid.segments(x(0),0,x(0),1,gp=gpar(col="#151515",lwd=1.1,lty="dashed"))
 grid.segments(x(t),0,x(t),unit(-1.4,"mm"),gp=gpar(lwd=.9))
 grid.text(gsub("-","\u2212",as.character(t)),x(t),unit(-3.25,"mm"),gp=tj(7.2))
 grid.text(expression("Tumour vs non-tumour  "*log[2]*" fold change"),.50,unit(-7.7,"mm"),gp=tj(7.8))
 for(i in seq_len(nrow(z))){
   a <- z$logFC[i];y <- x(9-i);pos <- a>0
   grid.rect(x(min(0,a)),y,width=x(abs(a)),height=x(.70),just=c("left","centre"),
             gp=gpar(col="#222222",fill=if(pos)"#D55E00" else "#1B9E77",lwd=.75))
   grid.text(shown(z$gene[i]),unit(-1.15,"mm"),y,just="right",gp=tj(7.8,face_ca(z$gene[i])))
   grid.text(gsub("-","\u2212",sprintf("%.3f",a)),x(a)+unit(if(pos)0.78 else -0.78,"mm"),y,just=if(pos)"left" else "right",gp=tj(7.2))
 }
 grid.rect(gp=gpar(fill=NA,col="black",lwd=.92))
 popViewport()
}
cairo_pdf("80_R_Output/Figure_4C.pdf",width=66/25.4,height=65/25.4)
diverge()
invisible(dev.off())
png("80_R_Output/Figure_4C.png",width=66,height=65,units="mm",res=600,type="cairo",bg="white")
diverge()
invisible(dev.off())
jpeg("80_R_Output/Figure_4C.jpg",width=66,height=65,units="mm",res=500,type="cairo",quality=100)
diverge()
invisible(dev.off())
