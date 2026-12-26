# Figure 2E,F and S2A,B. Run after recalculate.R with the two curated CSV inputs.
args <- commandArgs(FALSE)
f <- grep("^--file=",args,value=TRUE)
script <- if(length(f)) sub("^--file=","",f[1]) else if("-f" %in% args) args[match("-f",args)+1L] else tryCatch(sys.frame(1L)$ofile,error=function(e) NULL)
here <- if(length(script)) dirname(normalizePath(script)) else getwd()
library(grid)
read_table <- function(n) read.csv(file.path(here,n),stringsAsFactors=FALSE,check.names=FALSE,fileEncoding="UTF-8")
matches <- read_table("02_Matched_metabolites.csv")
links <- read_table("03_gutMGene_pairs.csv")
read_fit <- function(mode, archived_name) {
  result <- file.path(here, "..", "50_limma", paste0(mode, "_limma.csv"))
  if (file.exists(result)) {
    message("Reading ", result)
    return(read.csv(result, stringsAsFactors=FALSE, check.names=FALSE, fileEncoding="UTF-8"))
  }
  message("Reading archived input ", archived_name)
  read_table(archived_name)
}
rplc <- read_fit("RPLC", "04_RPLC_limma.csv")
hilic <- read_fit("HILIC", "05_HILIC_limma.csv")
key <- function(x) tolower(trimws(x))
stopifnot(nrow(rplc)==554, nrow(hilic)==373,
          length(unique(key(links$metabolite)))==25, nrow(matches)==5)
in_tissue <- unique(key(c(rplc$feature,hilic$feature)))
stopifnot(length(in_tissue)==924,
          setequal(intersect(in_tissue,key(links$metabolite)), key(matches$gutMGene_name)))
# Count distinct species, not publications or total database records.
counts <- vapply(key(matches$gutMGene_name), function(z)
  length(unique(links$microbe[key(links$metabolite)==z])),integer(1))
stopifnot(all(counts==matches$n_species))
ranked <- matches[order(-counts,key(matches$label)),]
stopifnot(all(ranked$n_species==c(3,2,1,1,1)))
blue <- "#356BA8"; red <- "#CA5246"; grey <- "#BBC7D0"
font <- "Times New Roman"
mm <- function(x) unit(x,"mm")
yy <- function(y) unit(1,"npc")-mm(y)
tx <- function(x,y,label,size=10.5,just="centre",face="plain",rot=0,ink="black") {
  grid.text(label,x=mm(x),y=yy(y),just=c(just,"centre"),rot=rot,
            gp=gpar(fontfamily=font,fontsize=size,fontface=face,col=ink))
}
ln <- function(x1,y1,x2,y2,col="black",lwd=.72,lty=1) {
  grid.segments(mm(x1),yy(y1),mm(x2),yy(y2),gp=gpar(col=col,lwd=lwd,lty=lty,lineend="butt"))
}
dot <- function(x,y,r,fill)
  grid.circle(mm(x),yy(y),r=mm(r),gp=gpar(fill=fill,col=NA))
num <- function(v) sub("^-","\u2212",as.character(v))
saveplot <- function(stem,w,h,fun){
 for(ext in c("pdf","png","jpg")){
   dst <- file.path(here,paste0(stem,".",ext))
   switch(ext,pdf=cairo_pdf(dst,width=w/25.4,height=h/25.4,family=font,bg="white"),
     png=png(dst,w,h,units="mm",res=600,type="cairo",bg="white"),
     jpg=jpeg(dst,w,h,units="mm",res=600,type="cairo",bg="white",quality=99))
   tryCatch({grid.newpage();fun()},finally=dev.off())
 }
}
# Three-way overlap of normalised names, irrespective of the FDR.
g <- unique(key(links$metabolite))
r <- unique(key(rplc$feature))
h <- unique(key(hilic$feature))
universe <- sort(unique(c(g,r,h)))
overlap <- data.frame(name=universe, gutMGene=universe %in% g, RPLC=universe %in% r, HILIC=universe %in% h)
membership <- with(overlap,4L*gutMGene+2L*RPLC+HILIC)
n <- tabulate(membership,nbins=7)
stopifnot(identical(n,c(369L,549L,1L,20L,2L,3L,0L)),
          all(c(length(g),length(r),length(h))==c(25,553,372)),
          identical(intersect(r,h),"l-serine"))
write.csv(overlap,file.path(here,"15_name_membership.csv"),row.names=FALSE)
saveplot("Figure_2E",97,86,function(){
  centres <- c(48.5,32.6,64.4)
  cy <- c(30.5,57,57)
  grid.circle(mm(centres), yy(cy), r=mm(22.5),
    gp=gpar(fill=c("#96C4B470","#F4BD827F","#E8A0AB78"),col=NA))
  grid.circle(mm(centres), yy(cy), r=mm(22.5),
    gp=gpar(fill=NA,col=c("#538F81","#BD7637","#B96270"),lwd=.95))
  tx(c(48.5,24,73),c(3.6,83,83),c("gutMGene","RPLC","HILIC"),12.6)
  tx(c(48.5,24,73,36.7,60.3,48.5,48.5),c(21,59.6,59.6,41.2,41.2,62.7,48.2),
     n[c(4,2,1,6,5,3,7)],12.4)
})

saveplot("Figure_2F",97,79,function(){
  pos <- seq(8,57,length.out=5); left <- 35
  xx <- function(n) left+17.6*n
  # Same fill and edge colours as the Figure 1D metabolite box.
  target <- ranked$label == "4-HPAA"
  stopifnot(sum(target)==1, ranked$n_species[target]==3)
  inks <- ifelse(target,"#704D96","black")
  faces <- ifelse(target,2L,1L)
  grid.rect(mm(left),yy(pos),mm(xx(ranked$n_species)-left),mm(6.6),
            just=c("left","centre"),gp=gpar(fill=ifelse(target,"#AF9BC4",blue),col=NA))
  tx(left-2.3,pos,ranked$label,10.6,"right",face=faces,ink=inks)
  tx(xx(ranked$n_species)+2.2,pos,as.character(ranked$n_species),10.7,"left",face=faces,ink=inks)
  ln(left,1.7,left,63);ln(left,63,xx(3.33),63)
  ln(xx(0:3),63,xx(0:3),64.4);tx(xx(0:3),67.3,0:3,10.3)
  tx((left+xx(3.33))/2,74.4,"Number of associated species",10.8)
})
# No metabolite-specific styling. Each feature is plotted once.
volcano <- function(d) {
  v <- -log10(d$adj.P.Val)
  sig <- d$adj.P.Val<.05
  stopifnot(all(is.finite(v)),max(v)<7,min(d$logFC)>-11,max(d$logFC)<8.5)
  x <- function(a) 14.6+80.5*(a+11)/19.5
  y <- function(a) 51.3-47.8*a/7
  ln(14.6,3.5,14.6,52);ln(14.6,52,95.1,52)
  xt <- c(-10,-5,0,5);yt <- c(0,2,4,6)
  ln(x(xt),52,x(xt),53);ln(13.6,y(yt),14.6,y(yt))
  tx(x(xt),56,num(xt),10.4);tx(12.4,y(yt),num(yt),10.4,"right")
  tx(54.85,62.1,"Tumour vs adjacent mucosa logFC",11.128)
  tx(3.05,27.75,expression(-log[10](FDR)),11.128,rot=90)
  ythr <- y(-log10(.05))
  ln(14.6,ythr,95.1,ythr,lwd=.65,lty=2)
  for(hit in c(FALSE,TRUE)){
    ix <- which(sig==hit)
    col <- if(hit) ifelse(d$logFC[ix]<0,blue,red) else grey
    dot(x(d$logFC[ix]),y(v[ix]),if(hit) .77 else .49,col)
  }
}
ma <- function(d){
  xx <- function(v) 16.5+(90-16.5)*(v+1)/31
  yt <- c(-10,-5,0,5); xt <- seq(0,30,5)
  y <- function(v) 73-(73-2)*(v+11)/19
  ln(16.5,73,90,73); ln(xx(xt),73,xx(xt),74.15)
  tx(xx(xt),77.25,xt,10);tx(53.25,83.25,"Mean log intensity",11)
  ln(16.5,73,16.5,2);ln(15.3,y(yt),16.5,y(yt))
  tx(14.4,y(yt),yt,10,"right");tx(4.5,37.5,"CRC vs control logFC",11,rot=90)
  colour <- ifelse(d$adj.P.Val>=.05,grey,ifelse(d$logFC<0,blue,red))
  i <- order(d$adj.P.Val,decreasing=TRUE)
  stopifnot(all(d$AveExpr>=-1 & d$AveExpr<=30))
  dot(xx(d$AveExpr[i]),y(d$logFC[i]),ifelse(d$adj.P.Val[i]<.05,.81,.62),colour[i])
  dot(c(6,37,68),91.3,.98,c(blue,red,grey))
  tx(c(8.4,39.4,70.4),91.3,c("Lower in CRC","Higher in CRC","FDR \u2265 0.05"),10.3,"left")
}
stopifnot(sum(rplc$adj.P.Val<.05)==40,sum(hilic$adj.P.Val<.05)==20)
saveplot("Figure_S2A",97,65,function() volcano(hilic))
saveplot("Figure_S2B",94,95,function() ma(hilic))
print(ranked[,c("label","n_species")],row.names=FALSE)
