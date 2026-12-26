# Font scaling for the physical panel width on the final A4 plate.
label_factor <- function() 1.035
# Use this source directory as the working directory.
# Only jsonlite and the standard R graphics packages are required.
args <- grep("^--file=", commandArgs(FALSE), value=TRUE)
here <- if(file.exists(file.path(getwd(),"inputs","lda.csv"))) getwd() else if(length(args)) dirname(normalizePath(sub("^--file=","",args[1]))) else getwd()
root <- dirname(here)
library(grid)
source(file.path(here,"warm_venn.R"),local=TRUE)
source(file.path(here,"sankey.R"),local=TRUE)
font <- "Times New Roman"
resolution <- 600
pal <- c(Control="#446D90",CRC="#A95145")
muted <- "#BBC7D0"
violet <- "#703F87"
fill <- c(Control="#DEE7ED", CRC="#F4E1DB")
sites <- c("ZellerG_2014","YuJ_2015")
cohorts <- c("Zeller 2014","Yu 2015")
groups <- names(pal)
getdata <- function(stem) read.csv(file.path(here,"inputs",paste0(stem,".csv")),check.names=FALSE)
out <- file.path(root,"panels")
dir.create(out,showWarnings=FALSE)
tbl <- file.path(root,"tables")
dir.create(tbl,showWarnings=FALSE)
save_table <- function(x,stem) write.csv(x,file.path(tbl,paste0(stem,".csv")),row.names=FALSE,na="")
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
dot <- function(x,y,r,fill,edge=NA,lwd=.5) {
  grid.circle(mm(x),yy(y),r=mm(r),gp=gpar(fill=fill,col=edge,lwd=lwd))
}
num <- function(v) sub("^-","\u2212",as.character(v))
plotpanel <- function(letter,stem,x,y,w,h,draw,offset=6.9) {
  for(ext in "png") {
    path <- file.path(out,paste0(stem,".",ext))
    if(ext=="svg") svg(path,w/25.4,h/25.4,family=font,bg="white") else
      png(path,width=w,height=h,units="mm",res=resolution,type="cairo",bg="white")
    tryCatch({grid.newpage();draw()},finally=dev.off())
  }
  data.frame(label=letter,asset=paste0("panels/",stem,".png"),x=x,y=y,w=w,h=h,label_x=x-.3,label_y=y-offset)
}

# Main panel A. The two cohorts were ranked separately. LEfSe thresholds and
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
save_table(allda,"LEfSe")
save_table(full,"gutMGene_records")
save_table(links[c("microbe","metabolite","n_records")],"gutMGene_pairs")

main <- list()
fit_label <- function(name,right,y,size=10.5,bold=FALSE) {
  face <- if(bold) "bold.italic" else "italic"
  s <- sub("^([A-Za-z])[a-z]+ ","\\1. ",name)
  width <- convertWidth(grobWidth(textGrob(s,gp=grid::gpar(fontfamily=font,fontface=face,fontsize=size*label_factor()))),"mm",valueOnly=TRUE)
  tx(right,y,s,size*min(1,(right-.5)/(width*label_factor())),"right",face)
}
taxa <- lapply(ranked,function(d) unique(d$feature))
both <- Reduce(intersect,taxa)
stopifnot(all(lengths(taxa)==c(39,34)),length(both)==13)
main[[1]] <- plotpanel("D","C_overlap",5,112,82,45,function() {
    draw_warm_venn(taxa,cohorts,41,25.4,18.8,c(26,13,21),font,"above")
})
z <- ranked[[1]]$lda_score[match(both,ranked[[1]]$feature)]
u <- ranked[[2]]$lda_score[match(both,ranked[[2]]$feature)]
pairs <- data.frame(species=both,ZellerG_2014=z,YuJ_2015=u,
                    direction=ifelse(sign(z)==sign(u),ifelse(z<0,"Control in both","CRC in both"),"Opposite"))
pairs <- pairs[order(pairs$ZellerG_2014),]
stopifnot(sum(pairs$direction=="Opposite")==1L)
save_table(pairs,"cross_cohort")
main[[2]] <- plotpanel("E","D_shared_lda",5,165,82,75,function() {
  xx <- function(v) 33.7+(v+5)*4.68
  y <- seq(2.95,52.7,length.out=13)
  ln(xx(0),.75,xx(0),55.4,lwd=.55,lty=2)
  for(i in 1:13) fit_label(pairs$species[i],32.3,y[i],10.1)
  a <- xx(pairs$ZellerG_2014); b <- xx(pairs$YuJ_2015)
  ln(a,y-.54,b,y+.54,lwd=.65)
  dot(a,y-.54,.89,"white","#C77331",.94)
  dot(b,y+.54,.84,"#6E537A")
  ln(xx(-5),55.4,xx(5),55.4)
  ax <- c(-4,-2,0,2,4)
  ln(xx(ax),55.4,xx(ax),56.4)
  tx(xx(ax),59,num(ax),10.1)
  tx(xx(0),64.2,"Signed LDA score",10.6)
  dot(16,71.3,.95,"white","#C77331",1)
  dot(48,71.3,.95,"#6E537A")
  tx(c(18.4,50.4),71.3,cohorts,10.25,"left")
})
species <- c("Ruminococcus bromii","Agathobacter rectalis","Anaerostipes hadrus","Faecalibacterium prausnitzii")
freq <- table(links$metabolite)
coverage <- data.frame(species=species)
coverage$species_specific <- sapply(species,function(s) sum(freq[links$metabolite[links$microbe==s]]==1))
coverage$shared <- sapply(species,function(s) sum(freq[links$metabolite[links$microbe==s]]>1))
coverage$total <- coverage$species_specific+coverage$shared
stopifnot(sum(coverage$total)==40,all(coverage$total==c(4,10,5,21)))
save_table(coverage,"species_coverage")
main[[3]] <- plotpanel("F","F_species_metabolites",0,0,106,120,function() draw_sankey(links,font))
