# Rscript --vanilla Figure2/Differential_abundance.R MTBLS8090_DIRECTORY
# Supply s_MTBLS8090.txt and the RPLC and HILIC v2 MAFs. Output is keyed by feat_ID.
# The accompanying S4 workbooks preserve the original study exports.
# Dependencies: R, Bioconductor limma. Relative paths only.
suppressPackageStartupMessages(library(limma))
arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
home <- if(length(arg)) dirname(normalizePath(sub("^--file=","",arg[1]))) else getwd()
args <- commandArgs(trailingOnly=TRUE)
if (!length(args)) stop("Supply the MTBLS8090 data directory.")
inp <- normalizePath(args[1], mustWork=TRUE)
out <- file.path(home,"output")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
read <- function(file) read.delim(file, check.names=FALSE, quote="", comment.char="",encoding="UTF-8",stringsAsFactors=FALSE)
save <- function(d,n) write.csv(d,file.path(out,paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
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
  fk <- Sys.glob(file.path(inp,paste0("m_MTBLS8090_*",key,"*v2_maf.tsv")))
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
  # Keep feature identifiers in the same order as the matrix.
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
  invisible(result)
}
run_mode("RPLC")
run_mode("HILIC")
