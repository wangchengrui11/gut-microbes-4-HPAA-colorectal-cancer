# Figure 4C. Join the archived bulk estimates to the 18 predictions in Figure 3.
# Blank estimates indicate that the archived filtered table has no estimate for this target.
# A blank is not a negative differential-expression result.
arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
base <- if(length(arg)) dirname(normalizePath(sub("^--file=","",arg[1]))) else getwd()
out <- file.path(base,"output")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
ca_label <- c("CA1"="CA I","CA2"="CA II","CA3"="CA III","CA4"="CA IV","CA5A"="CA VA","CA5B"="CA VB","CA6"="CA VI","CA7"="CA VII","CA9"="CA IX","CA12"="CA XII","CA14"="CA XIV")
shown <- function(z) ifelse(z %in% names(ca_label),unname(ca_label[z]),z)
face_ca <- function(x) ifelse(x %in% c("CA1","CA2"),2L,ifelse(x %in% names(ca_label),1L,3L))
library(grid)
targets <- read.csv(file.path(base,"..","Figure3","targets18.csv"),check.names=FALSE)
estimates <- read.csv(file.path(base,"Table_S5A_Bulk_expression.csv"),na.strings=c("","NA"))
stopifnot(nrow(targets)==18,nrow(estimates)==18,!anyDuplicated(targets$UniProt),
          !anyDuplicated(estimates$UniProt),setequal(targets$UniProt,estimates$UniProt))
dat <- estimates[match(targets$UniProt,estimates$UniProt),]
stopifnot(identical(dat$Gene,targets$Gene))
dat$gene <- dat$Gene
write.csv(cbind(targets,dat[c("logFC","FDR")]),file.path(out,"Table_S5A.csv"),row.names=FALSE,na="")
ok <- with(dat,is.finite(logFC)&is.finite(FDR)&FDR<0.05&abs(logFC)>=0.5)
z <- dat[ok,]
z <- z[order(-z$logFC),]
stopifnot(!anyDuplicated(z$gene),nrow(z)==8)
write.csv(z[,c("gene","logFC","FDR")],file.path(out,"Figure_4C_values.csv"),row.names=FALSE)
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
cairo_pdf(file.path(out,"Figure_4C.pdf"),width=66/25.4,height=65/25.4)
diverge()
invisible(dev.off())
png(file.path(out,"Figure_4C.png"),width=66,height=65,units="mm",res=600,type="cairo",bg="white")
diverge()
invisible(dev.off())
