
ca_label <- c("CA1"="CA I","CA2"="CA II","CA3"="CA III","CA4"="CA IV","CA5A"="CA VA","CA5B"="CA VB","CA6"="CA VI","CA7"="CA VII","CA9"="CA IX","CA12"="CA XII","CA14"="CA XIV")
shown <- function(z) ifelse(z %in% names(ca_label),unname(ca_label[z]),z)
face_ca <- function(x) ifelse(x %in% c("CA1","CA2"),2L,ifelse(x %in% names(ca_label),1L,3L))
# Font scaling for the physical panel width on the final A4 plate.
label_factor <- function() 1
# Run Rscript --vanilla draw.R from this directory for Figure 3A-D.
suppressPackageStartupMessages(library(grid))
args <- grep("^--file=",commandArgs(FALSE),value=TRUE)
base <- "."
root <- ".."
pan <- file.path(root,"panels")
dir.create(pan,showWarnings=FALSE)
font <- "Times New Roman"
dpi <- 600
n_show <- 20L   # Keep ties at the last Swiss probability.
cutoff <- .01
focus <- c("CA1","CA2")
berry <- "#704D96"
blue <- "#356BA8"
red <- "#CA5246"
grey <- "#BBC7D0"
swatch <- c("#D5E6F1","#F8DCBA","#EADFF2","#F3D4D2","#D6E9E5","#E9E4CC")
class_names <- c("Lyase","Oxidoreductase","Nuclear receptor","Kinase","Secreted protein","Electrochemical transporter")
read <- function(n) read.csv(file.path(base,paste0(n,".csv")),check.names=FALSE,encoding="UTF-8",stringsAsFactors=FALSE)
write <- function(d,n) write.csv(d,file.path(root,paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
source(file.path(base,"warm_venn.R"),local=TRUE)
mm <- function(x) unit(x,"mm")
top <- function(y) unit(1,"npc")-mm(y)
text_at <- function(x,y,s,sz=11,just="centre",face=1,angle=0)
  grid.text(s,mm(x),top(y),just=c(just,"centre"),rot=angle,gp=gpar(fontfamily=font,fontface=face,fontsize=sz*label_factor(),col="black"))
line <- function(x1,y1,x2,y2,col="black",wd=.7,lt=1)
  grid.segments(mm(x1),top(y1),mm(x2),top(y2),gp=gpar(col=col,lwd=wd,lty=lt,lineend="butt"))
dot <- function(x,y,r,fill,border=NA,wd=.7)
  grid.circle(mm(x),top(y),mm(r),gp=gpar(fill=fill,col=border,lwd=wd))
rect <- function(x,y,w,h,fill)
  grid.rect(mm(x),top(y),mm(w),mm(h),just=c("left","top"),gp=gpar(col=NA,fill=fill))
node <- function(x,y,w,h,fill,border="black",wd=.55)
  grid.roundrect(mm(x),top(y),mm(w),mm(h),r=mm(1.45),gp=gpar(fill=fill,col=border,lwd=wd))
axis_x <- function(l,r,b,limits,ticks,title,lab=ticks){
  xx <- function(v) l+(r-l)*(v-limits[1])/diff(limits)
  line(l,b,r,b)
  line(xx(ticks),b,xx(ticks),b+1.15)
  text_at(xx(ticks),b+4.25,lab,10)
  text_at((l+r)/2,b+10.25,title,11)
  xx
}
axis_y <- function(l,b,t,limits,ticks,title){
  yy <- function(v) b-(b-t)*(v-limits[1])/diff(limits)
  line(l,b,l,t)
  line(l-1.2,yy(ticks),l,yy(ticks))
  text_at(l-2.1,yy(ticks),ticks,10,"right")
  text_at(l-12,(t+b)/2,title,11,angle=90)
  yy
}
panel <- function(slide,label,id,x,y,w,h,draw,labx=x,laby=y-6){
  for(fmt in c("png","pdf")){
    fn <- file.path(pan,paste0(id,".",fmt))
    if(fmt=="png") grDevices::png(fn,w,h,units="mm",res=dpi,type="cairo",bg="white")
    else grDevices::cairo_pdf(fn,width=w/25.4,height=h/25.4,family=font,bg="white")
    tryCatch({grid.newpage();draw()},finally=dev.off())
  }
}
sw <- read("A_Swiss_4HPAA_all_single_proteins")
se <- read("B_SEA_4-HPAA_all_human")
sw <- sw[sw$is_single_protein & sw$probability>0,]
sw <- sw[order(-sw$probability,sw$source_row),]
se <- se[order(se$raw_P),]
sw$r <- rank(-sw$probability,ties.method="min")
se$r <- rank(se$raw_P,ties.method="min")
s1 <- sw$UniProt
s2 <- se$Uniprot_Accession[se$raw_P<cutoff]
shared <- intersect(s1,s2)
audit <- read("prediction_set_membership")
check <- read("check18")
stopifnot(endsWith(names(check)[1], "UniProt"))
names(check)[1] <- "UniProt"
stopifnot(length(s1)==95,length(s2)==43,nrow(se)==4524,!anyDuplicated(s1),!anyDuplicated(se$Uniprot_Accession),
          all(endsWith(se$Uniprot_ID,"_HUMAN")),setequal(s1,audit$UniProt[audit$source=="SwissTargetPrediction"]),
          setequal(s2,audit$UniProt[audit$source=="SEA"]),setequal(shared,check$UniProt))
a <- sw[match(shared,s1),]
b <- se[match(shared,se$Uniprot_Accession),]
ass <- read("C_ChEMBL_human_record_audit")
ki_flag <- ass[["Standard Type"]]=="Ki" & ass[["Standard Units"]]=="nM" &
           ass[["Standard Relation"]]=="'='" & ass[["Target Organism"]]=="Homo sapiens" &
           grepl("human recombinant",ass[["Assay Description"]],ignore.case=TRUE) &
           ass[["Target ChEMBL ID"]] %in% a[["ChEMBL ID"]]
ki <- ass[ki_flag,]
ki <- ki[order(ki[["Target Name"]]),]
stopifnot(nrow(ass)==12,nrow(ki)==2,
          all(ki[["Target ChEMBL ID"]]==c("CHEMBL261","CHEMBL205")),
          all(a$gene_label==b$Gene_label),all(a[["ChEMBL ID"]]==b$Target_Chembl_ID))
k <- match(a[["ChEMBL ID"]],ki[["Target ChEMBL ID"]])
tab <- data.frame(Gene=a$gene_label,UniProt=shared,Protein=a$Target,Target_ChEMBL_ID=a[["ChEMBL ID"]],
  Swiss_class=a[["Target Class"]],Swiss_rank=a$r,Swiss_probability=a$probability,
  Swiss_similar_3D=a$known_actives_3D,Swiss_similar_2D=a$known_actives_2D,
  SEA_rank=b$r,SEA_raw_P=b$raw_P,SEA_MaxTc=b$MaxTc_numeric,
  Recombinant_human_Ki_uM=ki[["Standard Value"]][k]/1000,
  Assay_ID=ki[["Assay ChEMBL ID"]][k],Document_ID=ki[["Document ChEMBL ID"]][k],
  Data_validity_flag=ki[["Data Validity Comment"]][k])
stopifnot(max(abs(tab$Swiss_probability-check$Swiss_probability[match(shared,check$UniProt)]))<1e-12,
          max(abs(tab$SEA_raw_P-check$SEA_P[match(shared,check$UniProt)]))<1e-12,all(tab$Swiss_class %in% class_names))
write(tab,"targets18")
aa <- ass[,c("Molecule ChEMBL ID","Target ChEMBL ID","Target Name","Target Organism","Assay ChEMBL ID",
             "Assay Description","Standard Type","Standard Relation","Standard Value","Standard Units",
             "Comment","Data Validity Comment","Document ChEMBL ID")]
aa$Shared_prediction <- aa[["Target ChEMBL ID"]] %in% tab$Target_ChEMBL_ID
aa$Recombinant_human_Ki <- ki_flag
aa$Recombinant_human_Ki_uM <- ifelse(ki_flag,ass[["Standard Value"]]/1000,NA_real_)
write(aa,"ChEMBL_12")

# Three independent scales for probability, SEA support and 3D/2D neighbour counts.
# The MaxTc track uses its original 0-1 range. No matrix is row-standardised.
seqblue <- colorRampPalette(c("#F0F5FB","#A9C6E3",blue,"#183C6D"),space="Lab")(201)
seqgold <- colorRampPalette(c("#FFF6DF","#F7BC75","#D47047","#962E37"),space="Lab")(201)
pick <- function(v,lim,pal) pal[1L+round(200*pmin(1,pmax(0,v/lim)))]
key <- function(cx,y,w,pal,end,mid){
  for(i in seq_along(pal)) rect(cx-w/2+(i-1)*w/length(pal),y,w/length(pal)+.04,2.15,pal[i])
  text_at(cx+c(-1,0,1)*w/2,y+4.6,c(0,mid,end),7.1)
}
heat <- function(swiss){
  d <- if(swiss) sw[sw$r<=n_show,] else se[seq_len(n_show),]
  stopifnot(nrow(d)==if(swiss)26L else 20L)
  nm <- if(swiss) d$gene_label else d$Gene_label
  step <- 84/nrow(d)
  y <- 8.4+(seq_len(nrow(d))-.5)*step
  hh <- step-.19
  hi <- nm %in% focus
  rect(8.45,y[hi]-hh/2,.55,hh,berry)
  for(i in seq_len(nrow(d)))text_at(15.9,y[i],shown(nm[i]),7.65,"right",face_ca(nm[i]))
  if(swiss){
   text_at(25.2,2.15,"Swiss",7.6)
   text_at(25.2,5.8,"Probability",7.6)
   text_at(47.9,2.15,"Similar actives",7.6)
   text_at(c(40.8,54.8),5.8,c("3D","2D"),7.6)
   rect(17.5,y-hh/2,15.4,hh,pick(d$probability,1,seqblue))
   rect(34.2,y-hh/2,13.2,hh,pick(d$log10_1plus_3D,3,seqgold))
   rect(48.3,y-hh/2,13,hh,pick(d$log10_1plus_2D,3,seqgold))
   key(25.2,94.3,15.4,seqblue,1,.5)
   key(47.8,94.3,25,seqgold,3,1.5)
   text_at(47.8,102.8,expression(log[10](1+italic(n))),7.5)
   text_at(25.2,102.8,"Probability",7.5)
  } else {
   text_at(27.7,2.15,"SEA",7.6)
   text_at(27.7,5.8,expression(-log[10](italic(P))),7.6)
   text_at(49.9,5.8,"MaxTc",7.6)
   rect(17.5,y-hh/2,20.6,hh,pick(d$neg_log10_P,24,seqblue))
   rect(39.6,y-hh/2,20.7,hh,pick(d$MaxTc_numeric,1,seqgold))
   key(27.7,94.3,17.9,seqblue,24,12)
   key(49.9,94.3,17.9,seqgold,1,.5)
   text_at(27.7,102.8,expression(-log[10](italic(P))),7.5)
   text_at(49.9,102.8,"MaxTc",7.5)
  }
}
panel("main","A","swiss",0,0,62,105,function()heat(TRUE))
panel("main","B","sea",0,0,61,105,function()heat(FALSE))
panel("main","C","target_overlap",0,0,75,50,function(){
 draw_warm_venn(list(s1,s2),c("SwissTargetPrediction","SEA"),37.5,26.6,22.5,c(77,18,25),font,"above")
})
network <- function(){
 cl <- match(tab$Swiss_class,class_names)
 ix <- order(cl,match(tab$Gene,c("CA1","CA2","CA3","CA7","CA9","CA12","CA14")),tab$Gene)
 gn <- tab$Gene[ix];ci <- cl[ix]
 fill <- c("#A9C6E3","#F6B48B","#B5DAD1","#CDBCE4","#F3D486","#EBA1AD")
 # Clockwise order follows annotation. Edges are undirected predictions.
 theta <- (seq(-150,190,20))*pi/180
 x <- 56+46*cos(theta); y <- 32.2+28.6*sin(theta)
 hi <- gn %in% focus
 line(56,32.2,x,y,ifelse(hi,berry,"#8495A7"),ifelse(hi,1.05,.65))
 for(i in seq_along(gn)){
   node(x[i],y[i],if(gn[i]=="SLC22A12")14 else 12.4,5.5,fill[ci[i]],if(hi[i])berry else "#536371",if(hi[i])1.25 else .5)
   text_at(x[i],y[i],shown(gn[i]),7.55,face=face_ca(gn[i]))
 }
 node(56,32.2,20,8.3,"#F6F1FA",berry,1.1)
 text_at(56,32.2,"4-HPAA",8.1,face=2)
 for(i in 1:6){
   xx <- c(7,37,70)[(i-1)%%3+1]; yy <- if(i<=3)69 else 74.7
   dot(xx,yy,1.55,fill[i],"#536371",.5)
   text_at(xx+3,yy,class_names[i],7.5,"left")
 }
}
panel("main","D","target_network",0,0,112,78,network)
