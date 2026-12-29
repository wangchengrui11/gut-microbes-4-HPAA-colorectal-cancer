# Fig. 1C,E,F and source tables for Tables S1-S3.
label_factor <- function() 1.035
args <- grep("^--file=", commandArgs(FALSE), value=TRUE)
here <- if(length(args)) dirname(normalizePath(sub("^--file=","",args[1]))) else getwd()
library(grid)
source(file.path(here,"warm_venn.R"),local=TRUE)
font <- "Times New Roman"
resolution <- 600
sites <- c("ZellerG_2014","YuJ_2015")
cohorts <- c("Zeller 2014","Yu 2015")
getdata <- function(stem) read.csv(file.path(here,paste0(stem,".csv")),check.names=FALSE)
save_table <- function(x,stem) write.csv(x,file.path(here,paste0(stem,".csv")),row.names=FALSE,na="")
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
num <- function(v) sub("^-","\u2212",as.character(v))
plotpanel <- function(stem,w,h,draw) {
  path <- file.path(here,paste0(stem,".png"))
  png(path,width=w,height=h,units="mm",res=resolution,type="cairo",bg="white")
  tryCatch({grid.newpage();draw()},finally=dev.off())
}

# The two cohorts were ranked separately. LEfSe thresholds and
# species labels follow the archived source table, including the name E. rectale.
lda <- getdata("lda")
links <- getdata("microbe_metabolite")
full <- getdata("curated_records")
stopifnot(nrow(full)==49,nrow(links)==40,length(unique(links$metabolite))==25,
          nrow(unique(full[c("taxon","metabolite")]))==nrow(links))
top_k <- 16L
ranked <- lapply(sites,function(site) {
  d <- lda[lda$dataset==site,]
  d <- d[order(-d$abs_lda_score,d$feature),]
  d$abs_LDA_rank <- seq_len(nrow(d))
  d$control_rank <- NA_integer_
  d$control_rank[d$enriched_group=="Control"] <- seq_len(sum(d$enriched_group=="Control"))
  d$selected_for_lookup <- d$control_rank %in% 1:3
  d$gutMGene_taxon <- ifelse(d$feature=="Eubacterium rectale","Agathobacter rectalis",d$feature)
  d$in_link_set <- d$selected_for_lookup & d$gutMGene_taxon %in% links$microbe
  d$displayed <- d$abs_LDA_rank<=top_k
  stopifnot(all(d$displayed[d$selected_for_lookup]),all(d$lda_score[d$selected_for_lookup]<0))
  d
})
allda <- do.call(rbind,ranked)
stopifnot(setequal(allda$gutMGene_taxon[allda$in_link_set],unique(links$microbe)))
save_table(allda,"Table_S1_LEfSe")
save_table(full,"Table_S3_gutMGene")

taxa <- lapply(ranked,function(d) unique(d$feature))
both <- Reduce(intersect,taxa)
stopifnot(all(lengths(taxa)==c(39,34)),length(both)==13)
plotpanel("Figure_1C",82,45,function() {
    draw_warm_venn(taxa,cohorts,41,25.4,18.8,c(26,13,21),font,"above")
})
z <- ranked[[1]]$lda_score[match(both,ranked[[1]]$feature)]
u <- ranked[[2]]$lda_score[match(both,ranked[[2]]$feature)]
pairs <- data.frame(species=both,ZellerG_2014=z,YuJ_2015=u,
                    direction=ifelse(sign(z)==sign(u),ifelse(z<0,"Control in both","CRC in both"),"Opposite"))
pairs <- pairs[order(pairs$ZellerG_2014),]
stopifnot(sum(pairs$direction=="Opposite")==1L)
save_table(pairs,"Table_S2_Cohort_concordance")

# The upstream LEfSe chart uses a common factor order across both panels.
# Select the top 16 per cohort, then apply that order to the shared labels.
top <- allda[allda$displayed,]
order_taxa <- unique(top$feature[order(top$dataset, -top$abs_lda_score)])
pal <- c(Control = "#3B6FB6", CRC = "#C54845")
for (i in seq_along(sites)) {
  d <- top[top$dataset==sites[i],]
  d <- d[order(match(d$feature, order_taxa)),]
  stopifnot(nrow(d)==16, all((d$lda_score<0)==(d$enriched_group=="Control")))
  letter <- c("F","E")[i]
  plotpanel(paste0("Figure_1",letter),130,116,function() {
    xx <- function(x) 90 + 7*x
    y <- seq(14,96,length.out=nrow(d))
    tx(90,8,sites[i],10.2,face="bold")
    rect(c(65,92),1,3,3,pal)
    tx(c(69,96),2.5,names(pal),8.6,"left")
    rect(xx(pmin(0,d$lda_score)),y-1.83,7*abs(d$lda_score),3.66,pal[d$enriched_group],"black",.36)
    ln(xx(0),11,xx(0),99,lwd=.5)
    ln(xx(-5),99,xx(5),99)
    ticks <- seq(-4,4,2)
    ln(xx(ticks),99,xx(ticks),100)
    tx(xx(ticks),103,num(ticks),8.8)
    tx(90,110,"Signed LDA score (Control < 0, CRC > 0)",8.7)
    for(j in seq_len(nrow(d))) {
      lab <- d$feature[j]
      w <- convertWidth(grobWidth(textGrob(lab,gp=gpar(fontfamily=font,fontface="italic",fontsize=9*label_factor()))),"mm",valueOnly=TRUE)
      tx(53,y[j],lab,9*min(1,52/w),"right","italic")
    }
  })
}
