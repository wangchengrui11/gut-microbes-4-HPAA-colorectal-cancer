# Font scaling for the physical panel width on the final A4 plate.
label_factor <- function() 0.89
# Use this source directory as the working directory.
# Only jsonlite and the standard R graphics packages are required.
args <- grep("^--file=", commandArgs(FALSE), value=TRUE)
here <- getwd()
root <- dirname(here)
library(grid)
font <- "Times New Roman"
resolution <- 600
pal <- c(Control="#356BA8",CRC="#CA5246")
muted <- "#BBC7D0"
violet <- "#704D96"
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
  for(ext in c("png","svg")) {
    path <- file.path(out,paste0(stem,".",ext))
    if(ext=="svg") svg(path,w/25.4,h/25.4,family=font,bg="white") else
      png(path,width=w,height=h,units="mm",res=resolution,type="cairo",bg="white")
    tryCatch({grid.newpage();draw()},finally=dev.off())
  }
  data.frame(label=letter,asset=paste0("panels/",stem,".png"),x=x,y=y,w=w,h=h,label_x=x-.3,label_y=y-offset)
}

# Equal-depth rank comparisons are descriptive. Cohorts are analysed independently.
tab<-getdata("metadata")
d<-getdata("lda")
paired<-list()
for(i in 1:2) {
 g<-groups[i]
 r<-lapply(sites,function(k){
  sub<-d[d$dataset==k & d$enriched_group==g,]
  sub$feature[order(-abs(sub$lda_score),sub$feature)]
 })
 ks<-seq_len(min(lengths(r)))
 paired[[i]]<-do.call(rbind,lapply(ks,function(k){
  m<-intersect(head(r[[1]],k),head(r[[2]],k))
  data.frame(enriched=g,top_k=k,shared=length(m),overlap=length(m)/k,taxa=paste(m,collapse=" | "))
 }))
}
save_table(do.call(rbind,paired),"rank_overlap")
for(i in 1:2) {
 tb<-if(i==1)tab else d
 cc<-if(i==1)tb$group else tb$enriched_group
 cnt<-table(factor(tb$dataset,levels=sites),factor(cc,levels=groups))
 print(cnt)
 plotpanel("",c("sample_count","lda_count")[i],0,0,69,71,function(){
   at<-if(i==1)seq(0,60,20) else seq(0,20,5)
   fy<-function(v)54-40*v/max(at)
   ln(12,11,12,54);ln(12,54,67,54)
   ln(11,fy(at),12,fy(at));tx(10,fy(at),at,9.7,"right")
   tx(2.5,32,c("Faecal samples","LEfSe species")[i],10.5,rot=90)
   for(j in 1:2){
    xx<-c(26,53)[j]+c(-4.5,4.5)
    v<-cnt[j,]
    rect(xx-3.7,fy(v),7.4,54-fy(v),pal)
    tx(xx,fy(v)-2.9,as.character(v),10)
   }
   tx(c(26,53),58.5,cohorts,10.5)
   rect(c(10,39),64,3,3,pal);tx(c(14.5,43.5),65.5,groups,10.5,'left')
 })
}
for(i in 1:2){
 q<-paired[[i]]
 print(subset(q,top_k%in%c(3,5,10,15,19)))
 plotpanel("",c("control_ranks","crc_ranks")[i],0,0,95,78,function(){
  fx<-function(v)17+(v-1)*72/(max(q$top_k)-1)
  fy<-function(v)59-49*v/7
  at<-unique(c(1,3,5,seq(10,max(q$top_k),5),max(q$top_k)))
  ln(14,9,14,62);ln(14,62,91,62)
  ln(fx(at),62,fx(at),63);tx(fx(at),66,at,10)
  yt<-seq(0,6,2)
  ln(13,fy(yt),14,fy(yt));tx(11.7,fy(yt),yt,10,'right')
  tx(3,35,"Shared species",11,rot=90)
  tx(52,74,"Top species per cohort",11)
  tx(52,4,paste0(gsub("Control","Control",groups[i]),"-enriched species"),11.5)
  xx<-fx(q$top_k);y<-fy(q$shared)
  ln(head(xx,-1),head(y,-1),tail(xx,-1),tail(y,-1),pal[i],1.15)
  dot(xx,y,1.25,pal[i])
 })
}
