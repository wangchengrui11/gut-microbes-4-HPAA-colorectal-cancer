# Shared input and export functions. Base R only; no package installation.
# This file is sourced by either figure script. Do not replace missing DE values with zero.
read_source <- function(path, sep = ",") {
  if (!file.exists(path)) stop("Input not found: ", path)
  read.table(path, header=TRUE, sep=sep, quote='"', comment.char="",
    check.names=FALSE, stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM",
    colClasses="character", fill=FALSE)
}
require_cols <- function(d, cols) {
  if (!all(cols %in% names(d))) stop("Missing columns: ", paste(setdiff(cols,names(d)),collapse=", "))
}
get_evidence <- function(root, sea_cutoff=.01, swiss_cutoff=0, fdr_cutoff=.05, effect_cutoff=.5) {
  target <- file.path(root,"05_metabolite_target_prediction","自己做的结果")
  paths <- c(
    Swiss=file.path(target,"SwissTargetPrediction","SwissTargetPrediction(4-HPAA).csv"),
    SEA=file.path(target,"sea_result_4-HPAA","sea_result_all.tsv"),
    ChEMBL=file.path(target,"ChEMBL_4-HPAA","ChEMBL_4-HPAA.csv"),
    legacy_DE_subset=file.path(root,"06_bulk_transcriptomics","tables","metabolite_target_related_crc_genes.csv"),
    rank_background=file.path(root,"07_functional_enrichment","tables","merged_rank_statistics.csv"))
  sw <- read_source(paths[["Swiss"]]); se <- read_source(paths[["SEA"]],"\t")
  require_cols(sw,c("Uniprot ID","Common name","ChEMBL ID","Probability*"))
  require_cols(se,c("Uniprot_ID","Uniprot_Accession","p_value"))
  pr <- suppressWarnings(as.numeric(sw[["Probability*"]]))
  sw <- sw[grepl("^[A-Z0-9]{6,10}$",sw[["Uniprot ID"]]) & is.finite(pr) & pr>swiss_cutoff,,drop=FALSE]
  se <- se[grepl("_HUMAN$",se$Uniprot_ID),,drop=FALSE]
  se$p <- as.numeric(se$p_value)
  if (any(!is.finite(se$p) | se$p<=0 | se$p>1)) stop("Invalid SEA P values.")
  se <- se[se$p<sea_cutoff,,drop=FALSE]
  if (anyDuplicated(sw[["Uniprot ID"]]) || anyDuplicated(se$Uniprot_Accession)) stop("Duplicated target identifiers: audit before plotting.")
  dat <- merge(data.frame(UniProt=sw[["Uniprot ID"]],gene=sw[["Common name"]],
    Target_ChEMBL_ID=sw[["ChEMBL ID"]],Swiss_probability=as.numeric(sw[["Probability*"]])),
    data.frame(UniProt=se$Uniprot_Accession,SEA_P=se$p),by="UniProt",sort=FALSE)
  if (!nrow(dat) || anyDuplicated(dat$gene)) stop("No consensus targets or non-unique gene mapping.")
  dat$SEA_log10P <- -log10(dat$SEA_P)
  de <- read_source(paths[["legacy_DE_subset"]]); ranks <- read_source(paths[["rank_background"]])
  require_cols(de,c("gene","logFC","adj.P.Val","t","effect_type")); require_cols(ranks,c("gene","rank_stat"))
  if (anyDuplicated(de$gene) || anyDuplicated(ranks$gene)) stop("Duplicate gene identifiers.")
  md <- match(dat$gene,de$gene); mr <- match(dat$gene,ranks$gene)
  dat$logFC <- as.numeric(de$logFC[md]); dat$FDR <- as.numeric(de$adj.P.Val[md])
  dat$rank_stat <- as.numeric(ranks$rank_stat[mr]); dat$in_rank_background <- !is.na(mr)
  dat$effect_type <- de$effect_type[md]
  ok <- !is.na(md) & !is.na(mr)
  if (any(abs(as.numeric(de$t[md[ok]])-dat$rank_stat[ok])>1e-8)) stop("DE and rank-statistic sources are inconsistent.")
  dat$DE_confirmed <- is.finite(dat$logFC)&is.finite(dat$FDR)&dat$FDR<fdr_cutoff&abs(dat$logFC)>=effect_cutoff
  dat$DE_status <- ifelse(dat$DE_confirmed,"Confirmed DE in available subset",
    ifelse(dat$in_rank_background,"Ranked; DE status unresolved","Not present in rank table"))
  # A target missing from the legacy multi-metabolite subset is not a non-DE gene.
  # This input cannot yield a complete target-versus-DEG Venn diagram.
  ch <- read_source(paths[["ChEMBL"]],";")
  require_cols(ch,c("Molecule ChEMBL ID","Target Organism","Target ChEMBL ID","Assay Organism",
    "Assay Description","Standard Type","Standard Value","Standard Units","Data Validity Comment","Comment"))
  ch <- ch[ch[["Molecule ChEMBL ID"]]=="CHEMBL1772" & ch[["Target Organism"]]=="Homo sapiens",,drop=FALSE]
  ch$numeric_value <- suppressWarnings(as.numeric(ch[["Standard Value"]]))
  ch$usable_Ki <- ch[["Standard Type"]]=="Ki" & is.finite(ch$numeric_value) &
    !grepl("inactive|inconclusive|not active",ch$Comment,ignore.case=TRUE)
  ch$unknown_origin <- grepl("unknown origin",ch[["Assay Description"]],ignore.case=TRUE)
  ch$quality_flag <- nzchar(ch[["Data Validity Comment"]])
  ch$human_recombinant <- ch[["Assay Organism"]]=="Homo sapiens" &
    grepl("human recombinant",ch[["Assay Description"]],ignore.case=TRUE) & !ch$unknown_origin
  ch$Ki_uM <- ifelse(ch[["Standard Units"]]=="nM",ch$numeric_value/1000,
    ifelse(ch[["Standard Units"]]%in%c("uM","µM"),ch$numeric_value,NA_real_))
  dat$ChEMBL_category <- "No qualifying Ki record retrieved"
  dat$ChEMBL_Ki_uM <- NA_real_; dat$ChEMBL_note <- ""; dat$ChEMBL_documents <- ""
  for (i in seq_len(nrow(dat))) {
    hit <- ch[ch[["Target ChEMBL ID"]]==dat$Target_ChEMBL_ID[i] & ch$usable_Ki,,drop=FALSE]
    human <- hit[hit$human_recombinant,,drop=FALSE]
    if(nrow(human)) {
      dat$ChEMBL_category[i] <- if(any(human$quality_flag)) "Human recombinant Ki; quality flag" else "Human recombinant Ki"
      dat$ChEMBL_Ki_uM[i] <- if(nrow(human)==1) human$Ki_uM else NA_real_
      dat$ChEMBL_note[i] <- paste(unique(human[["Data Validity Comment"]][human$quality_flag]),collapse="; ")
    } else if(nrow(hit) && any(hit$unknown_origin)) {
      dat$ChEMBL_category[i] <- "Ki record; assay origin unclear"
      dat$ChEMBL_note[i] <- "Assay description states unknown origin; not counted as confirmed human recombinant enzyme evidence"
    }
    if(nrow(hit)) dat$ChEMBL_documents[i] <- paste(unique(hit[["Document ChEMBL ID"]]),collapse="; ")
  }
  # Display confirmed DE first, sorted by the original expression effect; never rank by a fabricated combined score.
  group <- ifelse(dat$DE_confirmed,1,ifelse(dat$in_rank_background,2,3))
  dat <- dat[order(group,ifelse(dat$DE_confirmed,dat$logFC,Inf),dat$gene),,drop=FALSE]
  list(data=dat,swiss_n=nrow(sw),sea_n=nrow(se),consensus_n=nrow(dat),
    swiss_only=nrow(sw)-nrow(dat),sea_only=nrow(se)-nrow(dat),
    source_paths=paths,chembl=ch,
    membership=rbind(data.frame(source="SwissTargetPrediction",UniProt=sw[["Uniprot ID"]]),
      data.frame(source="SEA",UniProt=se$Uniprot_Accession)))
}
write_evidence <- function(ev,out) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write.csv(ev$data,file.path(out,"4HPAA_target_CRC_evidence.csv"),row.names=FALSE,na="",fileEncoding="UTF-8")
  write.csv(ev$membership,file.path(out,"prediction_set_membership.csv"),row.names=FALSE,fileEncoding="UTF-8")
  write.csv(data.frame(source=names(ev$source_paths),path=unname(ev$source_paths)),file.path(out,"source_files.csv"),row.names=FALSE,fileEncoding="UTF-8")
  write.csv(ev$chembl,file.path(out,"ChEMBL_human_record_audit.csv"),row.names=FALSE,na="",fileEncoding="UTF-8")
}
