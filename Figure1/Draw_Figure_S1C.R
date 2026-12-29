args <- grep("^--file=", commandArgs(FALSE), value=TRUE)
here <- if(length(args)) dirname(normalizePath(sub("^--file=","",args[1]))) else getwd()
# Count rows and unique taxon names separately for each metabolite.
suppressPackageStartupMessages(library(grid))
d <- read.csv(file.path(here,"curated_records.csv"),stringsAsFactors=FALSE)
m <- do.call(rbind,lapply(split(d,d$metabolite),function(s)
     data.frame(metabolite=s$metabolite[1],n_records=nrow(s),n_taxa=length(unique(s$taxon)))))
m <- m[order(-m$n_records,-m$n_taxa,m$metabolite),]
stopifnot(nrow(m)==25,sum(m$n_records)==49,sum(m$n_taxa)==40)
m$label <- sub("^Phenyalanine$","Phenylalanine",m$metabolite)
m$label <- sub(" Acid$"," acid",m$label)
m$label[grepl("^2-Amino-1-methyl-",m$label)] <- "PhIP"
focus <- m$label=="4-Hydroxyphenylacetic acid"
stopifnot(sum(focus)==1,m$n_records[focus]==3,m$n_taxa[focus]==3)
write.csv(m,file.path(here,"Figure_S1C_counts.csv"),row.names=FALSE)
mm <- function(x) unit(x,"mm")
y <- function(a) unit(1,"npc")-mm(a)
ln <- function(a,b,c,d) grid.segments(mm(a),y(b),mm(c),y(d),gp=gpar(col="black",lwd=.68,lineend="butt"))
tx <- function(a,b,z,size=7.15,face="plain",just="centre")
  grid.text(z,mm(a),y(b),just=c(just,"centre"),gp=gpar(col="black",fontfamily="Times New Roman",fontface=face,fontsize=size))
png(file.path(here,"Figure_S1C.png"),width=96,height=70,units="mm",res=600,type="cairo",bg="white")
grid.newpage()
x <- function(n)36.9+4.15*n
r <- seq(3.78,61.5,length.out=25)
grid.rect(mm(36.9),y(r),mm(x(m$n_records)-36.9),mm(1.62),just=c("left","centre"),
          gp=gpar(col=NA,fill=ifelse(focus,"#754685","#678AA6")))
tx(91.7,1.32,"Taxa",7.3,"bold")
for(i in seq_along(r)){
 f <- if(focus[i])"bold" else "plain"
 tx(35.7,r[i],m$label[i],7.05,f,"right")
 tx(91.7,r[i],m$n_taxa[i],7.05,f)
}
ln(36.9,2.55,36.9,62.92)
ln(36.9,62.92,x(12),62.92)
k <- seq(0,12,2)
ln(x(k),62.92,x(k),63.58)
tx(x(k),65.06,k,7.1)
tx(x(6),68.25,"gutMGene records",7.55)
dev.off()
