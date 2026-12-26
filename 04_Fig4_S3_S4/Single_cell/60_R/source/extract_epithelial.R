# Optional rebuild. Run with working directory 60_R/source.
# Uses the original compressed GEO matrix and annotation, without rewriting either file.
extract_epithelial <- function() {
  input <- function(key){
    f <- list.files("../..",pattern=key,recursive=TRUE,full.names=TRUE)
    stopifnot(length(f)==1L)
    f
  }
  meta <- read.delim(input("GSE132465.*cell_annotation.txt.gz$"),stringsAsFactors=FALSE)
  gz <- gzfile(input("GSE132465.*raw_UMI_count_matrix.txt.gz$"),"rt")
  on.exit(close(gz))
  ids <- strsplit(readLines(gz,n=1L),"\t",fixed=TRUE)[[1L]][-1L]
  stopifnot(!anyDuplicated(ids), !anyDuplicated(meta$Index), setequal(ids,meta$Index))
  meta <- meta[match(ids,meta$Index),]
  ii <- which(meta$Cell_type=="Epithelial cells")
  stopifnot(length(ii)==18539)
  mat <- data.frame(cell=ids[ii],patient=meta$Patient[ii],tissue=meta$Class[ii],
                    subtype=meta$Cell_subtype[ii],stringsAsFactors=FALSE)
  found <- character()
  repeat {
    lines <- readLines(gz,n=96L,warn=FALSE)
    if(!length(lines)) break
    hit <- lines[startsWith(lines,"CA1\t") | startsWith(lines,"CA2\t")]
    for(line in hit) {
      fields <- strsplit(line,"\t",fixed=TRUE)[[1L]]
      gene <- fields[1L]
      stopifnot(!gene %in% found, length(fields)==length(ids)+1L)
      mat[[gene]] <- as.integer(fields[ii+1L])
      found <- c(found,gene)
    }
    if(length(found)==2L) break
  }
  stopifnot(setequal(found,c("CA1","CA2")), all(mat$CA1>=0), all(mat$CA2>=0))
  mat <- mat[,c("cell","patient","tissue","subtype","CA1","CA2")]
  write.csv(mat,"epithelial_counts.csv",row.names=FALSE)
}
extract_epithelial()
