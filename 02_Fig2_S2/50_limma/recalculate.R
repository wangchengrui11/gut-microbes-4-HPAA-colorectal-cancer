# Rscript --vanilla recalculate.R
# Dependencies: R, Bioconductor limma. Relative paths only.
suppressPackageStartupMessages(library(limma))
arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
home <- if(length(arg)) dirname(normalizePath(sub("^--file=","",arg[1]))) else getwd()
inp <- file.path(home,"source")
read <- function(file) read.delim(file, check.names=FALSE, quote="", comment.char="",encoding="UTF-8",stringsAsFactors=FALSE)
save <- function(d,n) write.csv(d,file.path(home,paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
samples <- read(file.path(inp,"s_MTBLS8090.txt"))
sid <- samples[["Sample Name"]]
dx <- samples[["Factor Value[Disease]"]]
crc <- dx=="colorectal carcinoma"
normal <- dx=="control"
stopifnot(length(sid)==70L,!anyDuplicated(sid),all(samples[["Characteristics[Organism part]"]]=="colon"),
          sum(normal)==35L,sum(crc)==35L,all(crc|normal))
design <- cbind(Intercept=1,CRC=as.numeric(crc))
rownames(design) <- sid
run_mode <- function(mode){
  key <- if(mode=="RPLC") "reverse-phase" else "hilic"
  fk <- Sys.glob(file.path(inp,paste0("m_MTBLS8090_*",key,"*maf.tsv")))
  stopifnot(length(fk)==1)
  m <- read(fk)
  stopifnot(!anyDuplicated(names(m)),sum(names(m) %in% sid)==70L)
  x <- as.matrix(m[,sid,drop=FALSE])
  storage.mode(x) <- "numeric"
  ids <- trimws(m[["feat_ID"]])
  valid <- !is.na(ids) & nzchar(ids) & rowSums(!is.finite(x) | x<0)==0
  message(mode,": ",nrow(m)," rows, ",sum(valid)," valid features, ",sum(!valid)," excluded")
  if(any(!valid)) print(m[!valid,c("feat_ID","metabolite_identification")])
  ids <- ids[valid]
  stopifnot(!anyDuplicated(ids))
  x <- x[valid,,drop=FALSE]
  rownames(x) <- ids
  m <- m[valid,,drop=FALSE]
  y <- log2(1+x)
  fit <- eBayes(lmFit(y,design))
  # Never attach the MAF names by position to a table sorted by significance.
  st <- topTable(fit,coef="CRC",number=Inf,sort.by="none",adjust.method="BH")
  stopifnot(identical(rownames(st),ids),
    max(abs(st$logFC-rowMeans(y[,crc])+rowMeans(y[,normal])))<1e-10,
    max(abs(st$AveExpr-rowMeans(y)))<1e-10)
  result <- cbind(st,feature=m$metabolite_identification,
      dataset=paste0("MTBLS8090_",if(mode=="RPLC")"reverse_phase" else "HILIC"),
      direction=ifelse(st$adj.P.Val>=.05,"NS",ifelse(st$logFC<0,"Down in CRC","Up in CRC")),
      feat_ID=ids, database_identifier=m$database_identifier,
      median_CRC=apply(x[,crc,drop=FALSE],1,median),
      median_control=apply(x[,normal,drop=FALSE],1,median))
  save(result,paste0(mode,"_limma"))
  print(table(result$direction))
  print(result[grepl("hydroxyphenylacetic acid|hypoxanthine|indole-3-acetic acid|tryptamine$",result$feature,ignore.case=TRUE),c("feature","logFC","P.Value","adj.P.Val","median_CRC","median_control")])
  if(mode=="RPLC"){
    sel <- match("MEDN0097",ids)
    stopifnot(tolower(result$feature[sel])=="4-hydroxyphenylacetic acid", all(x>0))
    # Sensitivity check using log2(x) and a two-sided Welch test.
    test <- t(apply(log2(x),1,function(z){
      if(sd(z)==0)return(c(delta=0,p=1))
      c(delta=mean(z[crc])-mean(z[normal]),p=t.test(z[crc],z[normal],paired=FALSE,var.equal=FALSE)$p.value)
    }))
    sa <- data.frame(feature_id=ids,name=m$metabolite_identification,test,FDR=p.adjust(test[,"p"],method="BH"))
    print(sa[sel,])
    save(sa,"RPLC_sensitivity")
    save(data.frame(Sample_Name=sid,Source_Name=samples[["Source Name"]],Disease=dx,
      Organism_part=samples[["Characteristics[Organism part]"]],MEDN0097_signal=x[sel,],log2_1plus_signal=y[sel,]),"MEDN0097_samples")
    save(result[tolower(result$feature) %in% paste0(2:4,"-hydroxyphenylacetic acid"),],"RPLC_isomers")
  }
  invisible(result)
}
r <- run_mode("RPLC")
h <- run_mode("HILIC")
writeLines(capture.output(sessionInfo()),file.path(home,"sessionInfo.txt"))
