# Reproduce the source-to-estimate mapping. Read-only inputs.
arg <- commandArgs(FALSE)
f <- grep("^--file=",arg,value=TRUE)
filename <- if(length(f)) sub("^--file=","",f[1]) else if("-f" %in% arg) arg[match("-f",arg)+1L] else tryCatch(sys.frame(1L)$ofile,error=function(e) NULL)
here <- if(length(filename)) dirname(normalizePath(filename)) else getwd()
fp <- function(x) file.path(here,x)
s <- read.delim(fp("01_samples.txt"),check.names=FALSE,quote="",comment.char="")
m <- read.delim(fp("02_RPLC_MAF.tsv"),check.names=FALSE,quote="",comment.char="")
old <- read.csv(fp("03_original_DE.csv"),check.names=FALSE)
checked <- read.csv(fp("04_checked_DE.csv"),check.names=FALSE)
ids <- s[["Sample Name"]]
case <- s[["Factor Value[Disease]"]]=="colorectal carcinoma"
stopifnot(length(ids)==70,all(ids %in% colnames(m)),sum(case)==35, !anyDuplicated(ids))
x <- as.matrix(m[,ids]);storage.mode(x)<-"numeric"
keep <- !is.na(m$feat_ID)&nzchar(m$feat_ID)&rowSums(!is.finite(x)|x<0)==0
stopifnot(sum(keep)==554,all(is.na(x[!keep,])))
x <- x[keep,];rownames(x) <- m$feat_ID[keep]
y <- log2(1+x)
res <- data.frame(feat_ID=rownames(y),name=m$metabolite_identification[keep],
                  avg_CRC=rowMeans(y[,case]),avg_mucosa=rowMeans(y[,!case]),AveExpr=rowMeans(y))
res$logFC <- res$avg_CRC-res$avg_mucosa
stopifnot(identical(res$feat_ID,checked$feat_ID),max(abs(res$logFC-checked$logFC))<1e-10,
          all(x['MEDN0097',]==x['MEDN0334',]))
ii <- match(c("MEDN0097","MEDP1423","MEDN0334"),res$feat_ID)
stopifnot(abs(res$logFC[ii[2]]-old$logFC[3])<1e-10,
          abs(res$AveExpr[ii[2]]-old$AveExpr[3])<1e-10)
z <- data.frame(sample_id=ids,group=ifelse(case,"CRC","Adjacent mucosa"),
         MEDN0097=x["MEDN0097",],log_MEDN0097=y["MEDN0097",],
         MEDP1423=x["MEDP1423",],log_MEDP1423=y["MEDP1423",],MEDN0334=x["MEDN0334",])
write.csv(z,fp('06_70_sample_intensities.csv'),row.names=FALSE)
res$P <- checked$P.Value
res$FDR <- checked$adj.P.Val
write.csv(res[ii,],fp("07_feature_check.csv"),row.names=FALSE)
print(res[ii,],digits=12)
# Verify the full model and reconstruct the suspected mismatch in the older export.
library(limma)
design <- cbind(Intercept=1,CRC=as.numeric(case))
fit <- function(Z,sorting) topTable(eBayes(lmFit(Z,design)),coef=2,number=Inf,sort.by=sorting,adjust.method="BH")
ct <- fit(y,"none")
stopifnot(identical(rownames(ct),res$feat_ID))
cat('limma', as.character(packageVersion("limma")), '\n')
cat("Max diff for the 554-feature model",max(abs(ct$adj.P.Val-checked$adj.P.Val)),"\n")
print(ct[res$feat_ID[ii],])
# This extra zero row is used only to diagnose the original output.
legacy <- fit(rbind(y,empty_last_row=rep(0,ncol(y))),"P")
cat("Reconstruction of the original 555-row export\n")
print(legacy[1:3,],digits=15)
print(old[1:3,1:6],digits=15)
cat('P and FDR sorted deviations',max(abs(legacy$P.Value-old$P.Value)),max(abs(legacy$adj.P.Val-old$adj.P.Val)),"\n")
cat("Max abs diff of sorted estimated changes",max(abs(sort(legacy$logFC)-sort(old$logFC))),"\n")
cat('Estimates at the original name positions',sum(abs(old$logFC[1:554]-res$logFC)<1e-9 & abs(old$AveExpr[1:554]-res$AveExpr)<1e-9),"\n")
write.csv(data.frame(legacy_table_row=seq_len(nrow(old))+1,old_label=old$feature,old_logFC=old$logFC,
          old_FDR=old$adj.P.Val,model_ID=rownames(legacy),model_name=res$name[match(rownames(legacy),res$feat_ID)],
          model_logFC=legacy$logFC,model_FDR=legacy$adj.P.Val),fp("08_legacy_diagnostic.csv"),row.names=FALSE)
