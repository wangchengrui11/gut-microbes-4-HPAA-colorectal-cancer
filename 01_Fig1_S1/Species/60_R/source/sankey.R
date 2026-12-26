# Use this source directory as the working directory.
# The widths of the 40 ribbons are equal. Scale indicates distinct pairs.
draw_sankey <- function(d,font) {
  stopifnot(nrow(d)==40,!anyDuplicated(d[c("microbe","metabolite")]),all(d$weight==1))
  species <- c("Ruminococcus bromii","Agathobacter rectalis","Anaerostipes hadrus","Faecalibacterium prausnitzii")
  fills <- setNames(c("#568B80","#6486AB","#CA9672","#A38DAA"),species)
  stopifnot(setequal(species,unique(d$microbe)))
  counts <- table(d$metabolite)
  target <- "4-Hydroxyphenylacetic acid"
  ranked <- names(counts)[order(-as.integer(counts),enc2utf8(names(counts)),method="radix")]
  met <- c(target,setdiff(ranked,target))
  tax_id <- match(d$microbe,species)
  met_id <- match(d$metabolite,met)
  left <- order(order(tax_id,met_id))-1
  right <- order(order(met_id,tax_id))-1
  # Anchor positions in mm. This panel is generated at the printed aspect ratio.
  # Keep equal ribbon widths. Separate sets of endpoints for easier tracing.
  start <- 5.8
  dy <- 2.45
  gap <- .62
  sep <- gap*(length(met)-1)/(length(species)-1)
  from <- start+dy*left+sep*(tax_id-1)
  to <- start+dy*right+gap*(met_id-1)
  u <- seq(0,1,length.out=152)
  x0 <- 22.7
  x1 <- 63.7
  xx <- x0+(x1-x0)*u
  ease <- u^2*(3-2*u)
  for(i in order(tax_id,met_id)){
    pos <- from[i]+(to[i]-from[i])*ease
    grid.polygon(mm(c(xx,rev(xx))),yy(c(pos,rev(pos+dy))),
                 gp=gpar(fill=adjustcolor(fills[tax_id[i]],alpha.f=.78),col="white",lwd=.32))
  }
  h <- as.numeric(table(factor(d$microbe,levels=species)))*dy
  y <- start+cumsum(h)-h+sep*(seq_along(h)-1)
  rect(x0-1.6,y,1.6,h,fills)
  for(i in seq_along(species)) {
    txt <- sub(" ","\n",species[i],fixed=TRUE)
    grid.text(txt,x=mm(x0-2.7),y=yy(y[i]+h[i]/2),just=c("right","centre"),
              gp=gpar(col="black",fontfamily=font,fontface="italic",fontsize=7.5,lineheight=1))
  }
  h <- as.numeric(counts[met])*dy
  y <- start+cumsum(h)-h+gap*(seq_along(h)-1)
  rect(x1,y,1.32,h,c("#754685",rep("#67869F",length(h)-1)))
  labels <- sub("^Phenyalanine$","Phenylalanine",met)
  labels <- sub(" Acid$"," acid",labels)
  labels[grepl("^2-Amino-1-methyl-",labels)] <- "PhIP"
  for(i in seq_along(labels)){
    tx(x1+2.45,y[i]+h[i]/2,labels[i],7.05,"left",if(i==1)"bold" else "plain")
  }
  tx(x0-2.7,2,"Gut species",7.35,"right","bold")
  tx(x1+2.45,2,"Metabolites",7.35,"left","bold")
}
