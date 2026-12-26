# Figure 1D. Run with R in the directory containing the unmodified source CSV.
# Only base R and grDevices are required. Each ribbon is one distinct pair.
args <- commandArgs(FALSE)
f <- grep("^--file=",args,value=TRUE)
script <- if(length(f)) sub("^--file=","",f[1]) else if("-f" %in% args) args[match("-f",args)+1L] else tryCatch(sys.frame(1L)$ofile,error=function(e) NULL)
here <- if(length(script)) dirname(normalizePath(script)) else getwd()
d <- read.csv(file.path(here,"01_gutMGene_pairs.csv"), stringsAsFactors=FALSE,
              fileEncoding="UTF-8", check.names=FALSE)
sp <- c("Ruminococcus bromii","Agathobacter rectalis","Anaerostipes hadrus","Faecalibacterium prausnitzii")
cols <- c("#568B80","#6486AB","#CA9672","#A38DAA")
target <- "4-Hydroxyphenylacetic acid"
violet <- "#704D96"        # target colour in Figure 2
tint <- function(hex,f) rgb(t(round(255*(1-f)+col2rgb(hex)*f)),maxColorValue=255)
box_col <- tint(violet,0.56)
counts <- table(d$metabolite)
priority <- c(target,"4-Pyridoxic acid")
mt <- c(priority,setdiff(names(counts)[order(-as.integer(counts),names(counts),method="radix")],priority))
i <- match(d$microbe,sp)
j <- match(d$metabolite,mt)
stopifnot(nrow(d)==40, sum(d$n_records)==49, !anyDuplicated(d[c("microbe","metabolite")]),
          all(d$weight==1), !anyNA(i),!anyNA(j), length(mt)==25,
          identical(which(tabulate(i[j==1],4)>0),2:4))
# Keep the data keys in the CSV intact. Correct one misspelling in the display label.
label <- mt
label[label=="Phenyalanine"] <- "Phenylalanine"
# Canvas coordinates in typographic points, with the origin at upper left.
W <- 564; H <- 352
xL <- 136; xR <- 354
yt <- 2; yb <- 334
box <- tabulate(j,length(mt))
bh <- pmax(11.2,6.6*box+0.4)
bh <- bh*(yb-yt)/sum(bh)
br <- yt+c(0,cumsum(bh)); mids <- br[-1]-bh/2
bl <- yt+c(0,cumsum(tabulate(i,length(sp))))*(yb-yt)/length(i)
s <- yt+(order(order(i,j))-.5)*(yb-yt)/length(i)
e <- numeric(length(j))
pitch <- min(bh/box)
for(k in seq_along(mt)){
  idx <- which(j==k); idx <- idx[order(i[idx])]
  e[idx] <- mids[k]+(seq_along(idx)-(length(idx)+1)/2)*pitch
}
t <- seq(0,1,length.out=280)
u <- pbeta(t,2.2,2.2)
x <- xL+(xR-xL)*t
half <- (pitch-0.32)/2
draw <- function(){
  par(mar=c(0,0,0,0),xaxs="i",yaxs="i",family="Times New Roman",ps=10,bg="white",fg="black")
  plot.new(); plot.window(c(0,W),c(H,0))
  frame <- "#687482"
  for (k in order(i,j)){
    y <- s[k]+(e[k]-s[k])*u
    polygon(c(x,rev(x)), c(y-half,rev(y+half)), border=NA,
            col=adjustcolor(cols[i[k]],alpha.f=0.74))
  }
  for (k in seq_along(sp)){
    rect(1,bl[k],xL,bl[k+1],col="white",border=frame,lwd=.54)
    rect(1,bl[k],5,bl[k+1],col=cols[k],border=NA)
    text((5+xL)/2,(bl[k]+bl[k+1])/2,sp[k],cex=1.02,font=3)
  }
  for(k in seq_along(mt)){
    pick <- mt[k]==target
    rect(xR,br[k],W-1,br[k+1],col=if(pick) box_col else "white",border=frame,lwd=.53)
    text((xR+W-1)/2,mids[k],label[k],cex=if(pick) 1.04 else .92,
         font=if(pick) 2 else 1, col="black")
  }
  rect(xR,br[1],W-1,br[2],border=violet,lwd=.92)
  text((xL+5)/2,343,"Microbiome",cex=1.05)
  text((xR+W-1)/2,343,"Metabolome",cex=1.05)
}
render <- function(type){
  dest <- file.path(here,paste0("03_Figure_1D.",type))
  switch(type,
    pdf=cairo_pdf(dest,width=W/72,height=H/72,pointsize=10,family="Times New Roman",bg="white",fallback_resolution=600),
    png=png(dest,width=W/72,height=H/72,units="in",type="cairo",res=504,pointsize=10,bg="white"),
    jpg=jpeg(dest,width=W/72,height=H/72,units="in",type="cairo",res=504,quality=99,pointsize=10,bg="white"))
  on.exit(dev.off())
  draw()
}
for(fmt in c("pdf","png","jpg")) render(fmt)
cat("40 pairs | 25 metabolites | 4 species | target links:",sum(j==1),"| fill:",box_col,"\n")
