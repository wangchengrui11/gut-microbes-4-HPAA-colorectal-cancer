# 03 | 4-HPAA共识靶点网络：Cytoscape风格，独立运行，无须扩展包。
# ---------- 可自定义参数 ----------
BASE_DIR <- Sys.getenv("CRC_TARGET_BASE", unset = "")
if (!nzchar(BASE_DIR) || !dir.exists(BASE_DIR)) stop("Set CRC_TARGET_BASE to the target export directory.")
OUT_DIR <- Sys.getenv("CRC_PLOT_OUTPUT", unset = file.path(BASE_DIR, "R绘图输出_投稿版"))
FONT_FAMILY <- "Arial"              # 如需新罗马可改为"Times New Roman"
FONT_PT <- 8
WIDTH_MM <- 180
HEIGHT_MM <- 125
DPI <- 600
P_CUTOFF <- 0.01                     # SEA原始P；不是FDR
LAYOUT <- "grouped"                  # "grouped"按蛋白类别环形排布，或"circle"按基因名排布
NODE_WIDTH <- 0.36                   # 坐标单位；所有蛋白节点大小相同
NODE_HEIGHT <- 0.16
EDGE_WIDTH <- 0.70
EDGE_COLOR <- "#B6C2CA"
COMPOUND_FILL <- "#E4B88C"
CLASS_COLORS <- c("Lyase"="#A9CBDE", "Nuclear receptor"="#E9C9A6",
  "Oxidoreductase"="#ACCCBC", "Kinase"="#C5B7D5",
  "Secreted protein"="#CDD6DF", "Electrochemical transporter"="#E1D69F")
SHOW_ASSAY_BORDER <- TRUE
SHOW_QUALITY_MARK <- TRUE
TITLE <- "4-HPAA consensus human targets"
# 边表示预测关联；不补入没有数据的蛋白互作，不把节点大小当成重要性。
# ---------- 读入和筛选 ----------
base_dir <- BASE_DIR; out_dir <- OUT_DIR; p_cutoff <- P_CUTOFF
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
read_table <- function(relative, sep = ",") {
 f <- file.path(base_dir, relative)
 if (!file.exists(f)) stop("找不到输入文件：", f)
 read.table(f, header=TRUE, sep=sep, quote="\"", comment.char="", check.names=FALSE,
            stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM", colClasses="character", fill=FALSE)
}
need <- function(d, cols) {if (!all(cols %in% names(d))) stop("缺少列：", paste(setdiff(cols,names(d)),collapse=", "))}
read_sea <- function(code) {
 d <- read_table(paste0("sea_result_",code,"/sea_result_all.tsv"), "\t")
 need(d,c("Uniprot_ID","Uniprot_Accession","p_value"))
 d <- d[grepl("_HUMAN$",d$Uniprot_ID),,drop=FALSE]
 d$p <- as.numeric(d$p_value)
 if (any(!is.finite(d$p) | d$p<=0 | d$p>1) || anyDuplicated(d$Uniprot_Accession)) stop("SEA人类结果有无效P值或重复UniProt。")
 d
}
write_data <- function(d, f) write.csv(d,file.path(out_dir,f),row.names=FALSE,na="",fileEncoding="UTF-8")
sw <- read_table("SwissTargetPrediction/SwissTargetPrediction(4-HPAA).csv")
need(sw, c("Uniprot ID", "Common name", "ChEMBL ID", "Probability*"))
prob <- suppressWarnings(as.numeric(sw[["Probability*"]]))
sw <- sw[grepl("^[A-Z0-9]{6,10}$", sw[["Uniprot ID"]]) & is.finite(prob) & prob > 0, , drop = FALSE]
if (anyDuplicated(sw[["Uniprot ID"]])) stop("Swiss单蛋白编号重复，需要先核查。")
sea <- read_sea("4-HPAA"); sea <- sea[sea$p < p_cutoff, , drop = FALSE]
nodes <- merge(data.frame(UniProt = sw[["Uniprot ID"]], Gene = sw[["Common name"]],
  Target_ChEMBL_ID = sw[["ChEMBL ID"]], Target_Class = sw[["Target Class"]], Swiss_probability = as.numeric(sw[["Probability*"]])),
  data.frame(UniProt = sea$Uniprot_Accession, SEA_p = sea$p), by = "UniProt", sort = FALSE)
if (!nrow(nodes)) stop("当前条件下没有共识靶点。")
nodes <- nodes[order(nodes$Gene), , drop = FALSE]
ch <- read_table("ChEMBL_4-HPAA/ChEMBL_4-HPAA.csv", ";")
need(ch, c("Molecule ChEMBL ID", "Target Organism", "Target ChEMBL ID", "Comment",
           "Standard Value", "Standard Type", "Assay Description", "Data Validity Comment", "Document ChEMBL ID"))
ch <- ch[ch[["Molecule ChEMBL ID"]] == "CHEMBL1772" & ch[["Target Organism"]] == "Homo sapiens", , drop = FALSE]
numeric_value <- suppressWarnings(as.numeric(ch[["Standard Value"]]))
ch$eligible_for_annotation <- is.finite(numeric_value) &
  !grepl("inactive|inconclusive|not active", ch$Comment, ignore.case = TRUE) &
  ch[["Standard Type"]] %in% c("Ki", "Kd", "IC50", "EC50", "Kinact", "Potency", "Inhibition")
ch$unknown_origin <- grepl("unknown origin", ch[["Assay Description"]], ignore.case = TRUE)
ch$quality_flag <- nzchar(ch[["Data Validity Comment"]])
write_data(ch, "C_ChEMBL_human_record_audit.csv")
nodes$Evidence <- "Swiss + SEA only"
nodes$ChEMBL_records <- 0L; nodes$ChEMBL_documents <- ""; nodes$Quality_note <- ""
for (i in seq_len(nrow(nodes))) {
  hit <- ch[ch[["Target ChEMBL ID"]] == nodes$Target_ChEMBL_ID[i] & ch$eligible_for_annotation, , drop = FALSE]
  if (!nrow(hit)) next
  nodes$ChEMBL_records[i] <- nrow(hit)
  nodes$ChEMBL_documents[i] <- paste(unique(hit[["Document ChEMBL ID"]]), collapse = ";")
  nodes$Evidence[i] <- if (all(hit$unknown_origin)) "Assay origin unclear" else "Human assay record"
  flags <- unique(hit[["Data Validity Comment"]][hit$quality_flag])
  nodes$Quality_note[i] <- paste(flags, collapse = ";")
}

# ---------- 布局：分组只依据Swiss原始蛋白类别，不是计算所得网络模块 ----------
nodes$id <- nodes$UniProt
nodes$fill <- unname(CLASS_COLORS[nodes$Target_Class])
if(anyNA(nodes$fill)) stop("新数据出现未设置颜色的类别，请补充CLASS_COLORS。")
nodes$label <- paste0(nodes$Gene, ifelse(SHOW_QUALITY_MARK & nzchar(nodes$Quality_note), "*", ""))
nodes$x <- nodes$y <- 0
if(LAYOUT == "grouped") {
 nodes <- nodes[order(match(nodes$Target_Class,names(CLASS_COLORS)),nodes$Gene),]
} else if(LAYOUT == "circle") {
 nodes <- nodes[order(nodes$Gene),]
} else stop("LAYOUT只能是grouped或circle。")
# 所有节点在椭圆外围；直线边不会穿过其他蛋白节点。
th <- seq(pi/2,pi/2-2*pi,length.out=nrow(nodes)+1)[seq_len(nrow(nodes))]
nodes$x <- 1.27*cos(th); nodes$y <- .90*sin(th)+.13
nodes$border_width <- ifelse(SHOW_ASSAY_BORDER & nodes$Evidence=="Human assay record",1.7,.65)
nodes$border_type <- ifelse(SHOW_ASSAY_BORDER & nodes$Evidence=="Assay origin unclear",2,1)
nodes$node_width <- NODE_WIDTH; nodes$node_height <- NODE_HEIGHT
edges <- data.frame(source="4-HPAA",target=nodes$id,target_gene=nodes$Gene,
  interaction="predicted_association",Swiss_probability=nodes$Swiss_probability,
  SEA_raw_P=nodes$SEA_p,ChEMBL_evidence=nodes$Evidence)
write_data(nodes,"C_network_nodes.csv");write_data(edges,"C_network_edges.csv")
compound_x <- 0; compound_y <- .16
rounded_node <- function(x,y,w,h,fill,border,lwd=1,lty=1) {
  rad <- min(w,h)*.23
  corner_x <- c(x+w/2-rad,x-w/2+rad,x-w/2+rad,x+w/2-rad)
  corner_y <- c(y+h/2-rad,y+h/2-rad,y-h/2+rad,y-h/2+rad)
  angles <- list(seq(0,pi/2,length.out=9),seq(pi/2,pi,length.out=9),
                 seq(pi,3*pi/2,length.out=9),seq(3*pi/2,2*pi,length.out=9))
  px <- py <- numeric()
  for(k in 1:4) {px<-c(px,corner_x[k]+rad*cos(angles[[k]]));py<-c(py,corner_y[k]+rad*sin(angles[[k]]))}
  polygon(px,py,col=fill,border=border,lwd=lwd,lty=lty)
}
draw_network <- function() {
 par(mar=c(0,0,0,0),family=FONT_FAMILY,ps=FONT_PT,xpd=FALSE)
 plot.new();plot.window(xlim=c(-1.55,1.55),ylim=c(-1.49,1.48),xaxs="i",yaxs="i")
 text(-1.48,1.36,TITLE,adj=0,font=2,cex=1.12)
 text(-1.48,1.22,paste0("SwissTargetPrediction + SEA  |  ",nrow(nodes)," single-protein targets"),adj=0,cex=.85)
 segments(compound_x,compound_y,nodes$x,nodes$y,col=EDGE_COLOR,lwd=EDGE_WIDTH)
 # 中心化合物采用六边形，外围蛋白用等大小圆角矩形。
 ang <- seq(0,2*pi,length.out=7)
 polygon(compound_x+.235*cos(ang),compound_y+.17*sin(ang),col=COMPOUND_FILL,border="#63594D",lwd=.85)
 text(compound_x,compound_y,"4-HPAA",font=2,cex=1.05)
 for(i in seq_len(nrow(nodes))) {
   rounded_node(nodes$x[i],nodes$y[i],NODE_WIDTH,NODE_HEIGHT,nodes$fill[i],"#46535C",
                lwd=nodes$border_width[i],lty=nodes$border_type[i])
   text(nodes$x[i],nodes$y[i],nodes$label[i],cex=.95)
 }
 # 简短图例；实验性质与指标定义移至配套图注。
 present <- names(CLASS_COLORS)[names(CLASS_COLORS)%in%nodes$Target_Class]
 labs <- c("Lyase"="Carbonic anhydrases", "Nuclear receptor"="Nuclear receptors",
           "Oxidoreductase"="Oxidoreductases", "Kinase"="Kinase",
           "Secreted protein"="Secreted protein", "Electrochemical transporter"="Transporter")
 for(i in seq_along(present)) {
  lx <- c(-1.43,-.38,.65)[(i-1)%%3+1];ly <- -1.04-((i-1)%/%3)*.16
  rect(lx,ly-.028,lx+.06,ly+.028,col=CLASS_COLORS[present[i]],border="#6E787F",lwd=.5)
  text(lx+.085,ly,labs[present[i]],adj=0,cex=.78)
 }
 text(-1.43,-1.34,"Thick border: human assay record; dashed border: assay origin unclear; *quality flag",adj=0,cex=.72)
}
save_plot <- function(ext) {
 f <- file.path(OUT_DIR,paste0("C_4HPAA_Cytoscape_style.",ext))
 if(ext=="pdf") cairo_pdf(f,width=WIDTH_MM/25.4,height=HEIGHT_MM/25.4,family=FONT_FAMILY,pointsize=FONT_PT)
 else png(f,width=WIDTH_MM,height=HEIGHT_MM,units="mm",res=DPI,type="cairo",family=FONT_FAMILY,pointsize=FONT_PT)
 on.exit(dev.off(),add=TRUE);draw_network()
}
if(!capabilities("cairo"))stop("需要支持Cairo的R。")
save_plot("pdf");save_plot("png")

# ---------- 可编辑Cytoscape网络：带坐标、类别、分数、颜色和边框属性 ----------
xml_escape <- function(x) {
 x <- gsub("&","&amp;",as.character(x),fixed=TRUE)
 x <- gsub("<","&lt;",x,fixed=TRUE);x<-gsub(">","&gt;",x,fixed=TRUE)
 x <- gsub('"',"&quot;",x,fixed=TRUE);x
}
attr_xml <- function(name,value,type="string") paste0('<att name="',xml_escape(name),'" value="',xml_escape(value),'" type="',type,'"/>')
xml <- c('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
 '<graph label="4-HPAA consensus human targets" directed="0" xmlns="http://www.cs.rpi.edu/XGMML" xmlns:cy="http://www.cytoscape.org">',
 '<att name="networkDescription" type="string" value="Predicted associations only; no PPI edges. Node class from SwissTargetPrediction. Human assay records are annotations, not independent validations."/>',
 '<node id="compound" label="4-HPAA">',attr_xml("name","4-HPAA"),attr_xml("node_type","compound"),
 paste0('<graphics type="HEXAGON" x="0" y="',-compound_y*180,'" w="84.6" h="61.2" fill="',COMPOUND_FILL,'" outline="#63594D" width="1"><att name="NODE_LABEL" value="4-HPAA" type="string"/></graphics>'),'</node>')
for(i in seq_len(nrow(nodes))) {
 n<-nodes[i,]
 xml<-c(xml,paste0('<node id="',n$id,'" label="',xml_escape(n$label),'">'),
  attr_xml("name",n$Gene),attr_xml("node_type","protein"),attr_xml("UniProt",n$UniProt),
  attr_xml("Target_Class",n$Target_Class),attr_xml("Swiss_probability",n$Swiss_probability,"real"),
  attr_xml("SEA_raw_P",n$SEA_p,"real"),attr_xml("ChEMBL_evidence",n$Evidence),
  attr_xml("Quality_note",n$Quality_note),attr_xml("fill_color",n$fill),
  paste0('<graphics type="ROUND_RECTANGLE" x="',n$x*180,'" y="',-n$y*180,'" w="',NODE_WIDTH*180,'" h="',NODE_HEIGHT*180,'" fill="',n$fill,'" outline="#46535C" width="',n$border_width,'">'),
  attr_xml("NODE_LABEL",n$label),attr_xml("NODE_LABEL_FONT_FACE",paste0(FONT_FAMILY,",plain,13")),
  attr_xml("NODE_BORDER_LINE_TYPE",if(n$border_type==2) "DASH" else "SOLID"),'</graphics></node>')
}
for(i in seq_len(nrow(edges))) {
 e<-edges[i,]
 xml<-c(xml,paste0('<edge id="e',i,'" source="compound" target="',e$target,'" label="predicted association">'),
  attr_xml("interaction",e$interaction),attr_xml("Swiss_probability",e$Swiss_probability,"real"),
  attr_xml("SEA_raw_P",e$SEA_raw_P,"real"),paste0('<graphics width="',EDGE_WIDTH,'" fill="',EDGE_COLOR,'"><att name="EDGE_TARGET_ARROW_SHAPE" value="NONE" type="string"/></graphics>'),'</edge>')
}
writeLines(c(xml,'</graph>'),file.path(OUT_DIR,"C_4HPAA_editable_Cytoscape.xgmml"),useBytes=TRUE)
writeLines(c(
 paste0("4-HPAA consensus human targets. Single-protein SwissTargetPrediction entries with probability > 0 were intersected by UniProt accession with human SEA targets at raw P < ",P_CUTOFF,". This is an exploratory selection; SEA P values were not adjusted for multiple testing."),
 "Node fill denotes the protein class in the Swiss export. Protein nodes have equal size. The layout groups annotated classes only; it does not represent inferred network modules, protein-protein interactions or spatial distances.",
 "Thick borders indicate available human assay records in the supplied ChEMBL export, not independent confirmation by multiple prediction tools. Dashed borders indicate an assay-origin qualification. CA1 carries an Outside typical range flag. CA1/CA2 records concern inhibitory enzyme assays; the network does not indicate activation or establish a cellular mechanism.",
 "Only compound-target association edges are shown. No PPI edges were added. Cytoscape: File > Import > Network from File > select the XGMML. Coordinates and graphical attributes are supplied; rendering can vary by Cytoscape version. Node/edge CSV files provide editable numeric attributes.",
 "Style reference: https://manual.cytoscape.org/en/stable/Styles.html",
 "Format reference: https://manual.cytoscape.org/en/stable/Supported_Network_File_Formats.html"
),file.path(OUT_DIR,"C_network_caption_and_Cytoscape_import.txt"))
writeLines(c(capture.output(dput(list(P_CUTOFF=P_CUTOFF,LAYOUT=LAYOUT,FONT_FAMILY=FONT_FAMILY,
 FONT_PT=FONT_PT,WIDTH_MM=WIDTH_MM,HEIGHT_MM=HEIGHT_MM,DPI=DPI,NODE_WIDTH=NODE_WIDTH,NODE_HEIGHT=NODE_HEIGHT))),
 capture.output(sessionInfo())),file.path(OUT_DIR,"C_parameters_session.txt"))
message("C: ",nrow(nodes)," targets; PDF, PNG, XGMML and source tables saved to ",OUT_DIR)
