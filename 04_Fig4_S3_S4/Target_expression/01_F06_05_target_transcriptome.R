# Prepare the 18-target evidence table for Figure 4C and Table S5A.
PROJECT_DIR <- Sys.getenv("CRC_PROJECT", unset = "")
if (!nzchar(PROJECT_DIR) || !dir.exists(PROJECT_DIR)) stop("Set CRC_PROJECT to the input project directory.")
SEA_P_CUTOFF <- .01
SWISS_PROB_CUTOFF <- 0
FDR_CUTOFF <- .05
LOGFC_CUTOFF <- .5
# Shared preparation -----------------------------------------------------
script_dir <- function() {
 a <- grep("^--file=",commandArgs(FALSE),value=TRUE)
 if(length(a)) return(dirname(normalizePath(sub("^--file=","",a[1]),winslash="/")))
 f <- Filter(Negate(is.null),lapply(sys.frames(),function(z)z$ofile))
 if(length(f)) return(dirname(normalizePath(tail(f,1)[[1]],winslash="/")))
 getwd()
}
SCRIPT_DIR <- script_dir()
OUT_DIR <- Sys.getenv("CRC_FIGURE_OUT",file.path(SCRIPT_DIR,"results"))
source(file.path(SCRIPT_DIR,"00_read_evidence.R"),encoding="UTF-8")
ev <- get_evidence(PROJECT_DIR,SEA_P_CUTOFF,SWISS_PROB_CUTOFF,FDR_CUTOFF,LOGFC_CUTOFF)
write_evidence(ev,OUT_DIR)
d <- ev$data[order(ev$data$rank_stat,ev$data$gene,na.last=TRUE),]
write.csv(d,file.path(OUT_DIR,"F06_05_plotted_data.csv"),row.names=FALSE,na="",fileEncoding="UTF-8")
write.csv(data.frame(region=c("Swiss only","Both","SEA only"),n=c(ev$swiss_only,ev$consensus_n,ev$sea_only)),file.path(OUT_DIR,"F06_05_Venn_counts.csv"),row.names=FALSE)
