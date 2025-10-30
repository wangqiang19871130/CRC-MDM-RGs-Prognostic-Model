##GSE17536 download----
setwd("E:/YQNC-10602-1/00_rawdata/geo/GSE17536")
rm(list = ls())
library(GEOquery)
library(limma)
#install.packages("umap")
library(umap)
library(data.table)
library(tidyverse)

# eries_matrix
gset <- getGEO(filename = "GSE17536_series_matrix.txt.gz", getGPL = F)



probes_expr <- exprs(gset)
dim(probes_expr)
data_use <- as.data.frame(probes_expr)
#data_use <- log2(data_use+1)
boxplot(data_use,outline=F,notch=F,las=2)

##
anno <- fread("GPL570.annot.gz",data.table = FALSE)
anno <- anno[,c("ID","Gene symbol")]
same <- match(rownames(data_use),anno$ID)
data_use$Gene_symbol <- anno[same,c("Gene symbol")]
colnames(data_use)

data_use <- data_use[!is.na(data_use$Gene_symbol)&!grepl('///',data_use$Gene_symbol),]
data_use <- data_use[data_use$Gene_symbol!="",]
data_use<- as.data.frame(avereps(data_use[,-178],ID = data_use$Gene_symbol) )
data_use <- na.omit(data_use)#20848
View(data_use)


phenoDat <- pData(gset)
dim(phenoDat)

pd1 <- phenoDat[,c(15,18,11,10,13)]
pd1 <- pd1[,-c(3:4)]
colnames(pd1)
colnames(pd1) <- c("OS","OS.time","Gender","Age","stage")
pd1 <- na.omit(pd1)
write.csv(pd1,file = "clinical.csv")

pd2 <- read.csv("clinical.csv",row.names = 1,header = T,check.names = F)
data1 <- t(data_use)
sam <- rownames(pd2)
data1 <- data1[sam,]
data1 <- t(data1)
write.csv(data1,file = "expr.csv")




##GSE14333 download----
setwd("E:/YQNC-10602-1/00_rawdata/geo/GSE14333")
rm(list = ls())
library(GEOquery)
library(limma)
#install.packages("umap")
library(umap)
library(data.table)
library(tidyverse)

# eries_matrix
gset <- getGEO(filename = "GSE14333_series_matrix.txt.gz", getGPL = F)

##experssion matrix
##geneID transform
probes_expr <- exprs(gset)
dim(probes_expr)
data_use <- as.data.frame(probes_expr)
#data_use <- log2(data_use+1)
boxplot(data_use,outline=F,notch=F,las=2)

##
anno <- fread("GPL570.annot.gz",data.table = FALSE)
anno <- anno[,c("ID","Gene symbol")]
same <- match(rownames(data_use),anno$ID)
data_use$Gene_symbol <- anno[same,c("Gene symbol")]
colnames(data_use)

data_use <- data_use[!is.na(data_use$Gene_symbol)&!grepl('///',data_use$Gene_symbol),]
data_use <- data_use[data_use$Gene_symbol!="",]
data_use<- as.data.frame(avereps(data_use[,-291],ID = data_use$Gene_symbol) )
data_use <- na.omit(data_use)#20848
View(data_use)


##
phenoDat <- pData(gset)
dim(phenoDat)

pd1 <- phenoDat[,c(2,38)]
#pd1 <- pd1[,-c(3:4)]
# colnames(pd1)
# colnames(pd1) <- c("OS","OS.time","Gender","Age","stage")
# pd1 <- na.omit(pd1)
write.csv(pd1,file = "clinical.csv",row.names = F)

pd2 <- read.csv("clinical.csv",row.names = 1,header = T,check.names = F)
pd2 <- na.omit(pd2)
pd2 <- pd2[order(pd2$OS),]
data1 <- t(data_use)
sam <- rownames(pd2)
data1 <- data1[sam,]
data1 <- t(data1)
write.csv(data1,file = "expr.csv")






##GSE17538 download-----
setwd("E:/YQNC-10602-1/00_rawdata/geo/GSE17538")
rm(list = ls())
library(GEOquery)
library(limma)
#install.packages("umap")
library(umap)
library(data.table)
library(tidyverse)

# eries_matrix
gset <- getGEO(filename = "GSE17538-GPL570_series_matrix.txt.gz", getGPL = F)

##experssion matrix
##geneID transform
probes_expr <- exprs(gset)
dim(probes_expr)
data_use <- as.data.frame(probes_expr)
#data_use <- log2(data_use+1)
boxplot(data_use,outline=F,notch=F,las=2)

##
anno <- fread("GPL570.annot.gz",data.table = FALSE)
anno <- anno[,c("ID","Gene symbol")]
same <- match(rownames(data_use),anno$ID)
data_use$Gene_symbol <- anno[same,c("Gene symbol")]
colnames(data_use)

data_use <- data_use[!is.na(data_use$Gene_symbol)&!grepl('///',data_use$Gene_symbol),]
data_use <- data_use[data_use$Gene_symbol!="",]
data_use<- as.data.frame(avereps(data_use[,-239],ID = data_use$Gene_symbol) )
data_use <- na.omit(data_use)#20848
View(data_use)


##
phenoDat <- pData(gset)
dim(phenoDat)

pd1 <- phenoDat[,c(49:50,11,10,13)]
#pd1 <- pd1[,-c(3:4)]
colnames(pd1)
colnames(pd1) <- c("OS","OS.time","Gender","Age","stage")
pd1 <- na.omit(pd1)
write.csv(pd1,file = "clinical.csv")

pd2 <- read.csv("clinical.csv",row.names = 1,header = T,check.names = F)
data1 <- t(data_use)
sam <- rownames(pd2)
data1 <- data1[sam,]
data1 <- t(data1)
write.csv(data1,file = "expr.csv")






##GSE39582 download-----
setwd("E:/YQNC-10602-1/00_rawdata/geo/GSE39582")
rm(list = ls())
library(GEOquery)
library(limma)
#install.packages("umap")
library(umap)
library(data.table)
library(tidyverse)

# eries_matrix
gset <- getGEO(filename = "GSE39582_series_matrix.txt.gz", getGPL = F)

##experssion matrix
##geneID transform
probes_expr <- exprs(gset)
dim(probes_expr)
data_use <- as.data.frame(probes_expr)
#data_use <- log2(data_use+1)
boxplot(data_use,outline=F,notch=F,las=2)

##
anno <- fread("GPL570.annot.gz",data.table = FALSE)
anno <- anno[,c("ID","Gene symbol")]
same <- match(rownames(data_use),anno$ID)
data_use$Gene_symbol <- anno[same,c("Gene symbol")]
colnames(data_use)

data_use <- data_use[!is.na(data_use$Gene_symbol)&!grepl('///',data_use$Gene_symbol),]
data_use <- data_use[data_use$Gene_symbol!="",]
data_use<- as.data.frame(avereps(data_use[,-586],ID = data_use$Gene_symbol) )
data_use <- na.omit(data_use)#20848
View(data_use)

##
phenoDat <- pData(gset)
dim(phenoDat)

pd1 <- phenoDat[,c(23,24,12:17)]
#pd1 <- pd1[,-c(3:4)]
colnames(pd1)
colnames(pd1) <- c("OS","OS.time","Gender","Age","stage","T","N","M")
pd1 <- na.omit(pd1)
write.csv(pd1,file = "clinical.csv")

pd2 <- read.csv("clinical.csv",row.names = 1,header = T,check.names = F)
data1 <- t(data_use)
sam <- rownames(pd2)
data1 <- data1[sam,]
data1 <- t(data1)
write.csv(data1,file = "expr.csv")



##GSE87211 download----
setwd("E:/YQNC-10602-1/00_rawdata/geo/GSE87211")
rm(list = ls())
library(GEOquery)
library(limma)
#install.packages("umap")
library(umap)
library(data.table)
library(tidyverse)

# eries_matrix
gset <- getGEO(filename = "GSE87211_series_matrix.txt.gz", getGPL = F)

##experssion matrix
##geneID transform
probes_expr <- exprs(gset)
dim(probes_expr)
data_use <- as.data.frame(probes_expr)
#data_use <- log2(data_use+1)
boxplot(data_use,outline=F,notch=F,las=2)

##
gpl <- fread("GPL13497-9755.txt",sep = "\t",header = T)
SymbleID <- colnames(gpl)[grep(pattern = "symbol", 
                               x = tolower(colnames(gpl)), fixed = T)]
probe <- gpl %>% dplyr::select(ID, all_of(SymbleID))
# probe ID to gene ID 
probe2symbol <- probe %>%
  dplyr::select("ID",all_of(SymbleID)) %>% 
  dplyr::rename(probeset = "ID", symbol = all_of(SymbleID)) %>%
  dplyr::filter(symbol != "") %>% 
  tidyr::separate_rows(`symbol`, sep = " /// ")
probe2symbol$probeset <- as.character(probe2symbol$probeset)

##
exprSet <- data_use %>% 
  as.data.frame() %>% 
  rownames_to_column(var = "probeset") %>% 
  inner_join(probe2symbol, by = "probeset") %>% 
  dplyr::select(-probeset) %>% 
  dplyr::select(symbol,everything()) %>% 
  mutate(rowMean = rowMeans(.[grep("GSM", names(.))])) %>% 
  filter(symbol != "NA") %>% 
  filter(symbol != "---") %>% 
  arrange(desc(rowMean)) %>% 
  distinct(symbol,.keep_all = T) %>% 
  dplyr::select(-rowMean) %>% 
  column_to_rownames(var = "symbol")

##
phenoDat <- pData(gset)
dim(phenoDat)

pd1 <- phenoDat[,c(8,24,25,12,11)]
table(pd1$source_name_ch1)
pd1 <- pd1[-c(204:363),-1]
colnames(pd1)
colnames(pd1) <- c("OS","OS.time","Gender","Age")
pd1 <- na.omit(pd1)
write.csv(pd1,file = "clinical.csv")

pd2 <- read.csv("clinical.csv",row.names = 1,header = T,check.names = F)
data1 <- t(exprSet)
sam <- rownames(pd2)
data1 <- data1[sam,]
data1 <- t(data1)
write.csv(data1,file = "expr.csv")



## TCGA download----
setwd("E:/YQNC-10602-1/00_rawdata/tcga_xena")
##TCGA-COAD
rm(list = ls())
library(readr)
library(dplyr)
library(rtracklayer)
library(limma)
library(stringr)
library(data.table)
library(tidyverse)

##TCGA-COAD
coad <- read_tsv("TCGA-COAD.htseq_counts.tsv.gz")%>% as.data.frame()

gtf_v22 <- rtracklayer::import('E:/note/gencode.v22.annotation.gtf.gz') %>% as.data.frame()
mrnadata <- dplyr::select(gtf_v22,c("gene_id","gene_type", "gene_name")) %>%
  subset(., gene_type == "protein_coding") %>% unique()

COAD <- coad %>%
  inner_join(mrnadata, by = c("Ensembl_ID" = "gene_id"))%>%
  dplyr::select(gene_name, starts_with("TCGA") )

ncol(COAD)->size
COAD$median<-apply(COAD[,2:size],1,median)
COAD<-COAD[order(COAD$gene_name,COAD$median,decreasing = T),]
COAD<-COAD[ !duplicated(COAD$gene_name),]
rownames(COAD)<-COAD[,1]
COAD<-COAD[,-1]
COAD<-COAD[,-size]
COAD<-COAD[,grepl("11A|01A",substr(colnames(COAD),14,16))]
COAD <- 2^COAD-1
#write.csv(COAD,file = "TCGA-COAD_count.csv")


##TCGA-READ
read <- read_tsv("TCGA-READ.htseq_counts.tsv.gz")%>% as.data.frame()
READ <- read %>%
  inner_join(mrnadata, by = c("Ensembl_ID" = "gene_id"))%>%
  dplyr::select(gene_name, starts_with("TCGA") )

ncol(READ)->size
READ$median<-apply(READ[,2:size],1,median)
READ<-READ[order(READ$gene_name,READ$median,decreasing = T),]
READ<-READ[ !duplicated(READ$gene_name),]
rownames(READ)<-READ[,1]
READ<-READ[,-1]
READ<-READ[,-size]
READ<-READ[,grepl("11A|01A",substr(colnames(READ),14,16))]
READ <- 2^READ-1
write.csv(READ,file = "TCGA-READ_count.csv")

##CRC
CRC<-cbind(COAD,READ)


##group
group_list = ifelse(as.numeric(str_sub(colnames(CRC),14,15)) == "11",'normal','tumor')
table(group_list)
group <- data.frame(sample = colnames(CRC),group=group_list)
class(group)
group <- group[order(group$group,decreasing = T),]
group$group <- factor(group$group,levels = c("tumor","normal"))
class(group)


#order according to group
sam <- group[,1]
data1 <- CRC[,sam]
boxplot(data1,outline=F,notch=F,las=2)

#clinical information in COAD
clinical = read.table("TCGA-COAD.GDC_phenotype.tsv.gz",fill = T,header = T,sep = "\t")
colnames(clinical)
clin <- dplyr::select(clinical,c("submitter_id.samples","age_at_initial_pathologic_diagnosis","gender.demographic",
                                 "tumor_stage.diagnoses","pathologic_T","pathologic_M","pathologic_N"))
colnames(clin) <- c("Sample","Age","Sex","Stage","T","M","N")
rownames(clin) <- clin[,1]
clin <- clin[sam,]
clin <- na.omit(clin)
write.csv(clin,file = "clinical_COAD.csv",row.names = F)

#survival information in COAD
surv <- read.table("TCGA-COAD.survival.tsv",header = T)
surv <- surv[,-3]
rownames(surv) <- surv[,1]
x <- is.na(surv)
surv <- surv[sam,]
surv <- na.omit(surv)
write.csv(surv,file = "survival_COAD.csv",row.names = F)


#clinical information in READ
clinical1 = read.table("TCGA-READ.GDC_phenotype.tsv.gz",fill = T,header = T,sep = "\t")
colnames(clinical1)
clin1 <- dplyr::select(clinical,c("submitter_id.samples","age_at_initial_pathologic_diagnosis","gender.demographic",
                                  "tumor_stage.diagnoses","pathologic_T","pathologic_M","pathologic_N"))
colnames(clin1) <- c("Sample","Age","Sex","Stage","T","M","N")
rownames(clin1) <- clin1[,1]
clin1 <- clin1[sam,]
clin1 <- na.omit(clin1)
write.csv(clin1,file = "clinical_READ.csv",row.names = F)

#survival information in READ
surv1 <- read.table("TCGA-READ.survival.tsv",header = T)
surv1 <- surv1[,-3]
rownames(surv1) <- surv1[,1]
x <- is.na(surv1)
surv1 <- surv1[sam,]
surv1 <- na.omit(surv1)
write.csv(surv1,file = "survival_READ.csv",row.names = F)

#clinical information in READ
CRC_clin <- rbind(clin,clin1)
CRC_clin <- CRC_clin[ !duplicated(CRC_clin$Sample),]
write.csv(CRC_clin,file = "clinical_CRC.csv",row.names = F)


#survival information in READ
CRC_surv <- rbind(surv,surv1)
CRC_surv <- CRC_surv[ !duplicated(CRC_surv$sample),]
write.csv(CRC_surv,file = "survival_CRC.csv",row.names = F)


sample <- intersect(colnames(data1),CRC_surv$sample)
data2 <- data1[,sample]
rownames(group) <- group[,1]
group1 <- group[sample,]
write.csv(data2,file = "CRC_count.csv")
write.csv(group1,file = "CRC_group.csv",row.names = F)

##DEG----
setwd("E:/YQNC-10602-1/01_DEG")
rm(list = ls())
library(DESeq2)
library(ggrepel)
data2 <- read.csv("E:/YQNC-10602-1/00_rawdata/tcga_xena/CRC_count.csv",header = T,row.names = 1,check.names = F)
group <- read.csv("E:/YQNC-10602-1/00_rawdata/tcga_xena/CRC_group.csv",header = T,row.names = 1,check.names = F)
group$group <- factor(group$group,levels = c("tumor","normal"))
dds <-DESeqDataSetFromMatrix(countData=round(data2), 
                             colData=group, 
                             design=~group,
                             tidy=FALSE)
dds <- DESeq(dds)
res <- results(dds,
               contrast = c("group",levels(group$group)))
head(res)
RES<- as.data.frame(res)
RES <- na.omit(RES)
write.csv(RES, file = "DESeq_res.csv", row.names = T,quote = F)

vsd <- vst(dds, blind=FALSE)
mRNA_exprSet <- as.data.frame(assay(vsd))
boxplot(mRNA_exprSet,outline=F,notch=F,las=2)
write.csv(mRNA_exprSet, file = "mRNA_exprset_vst.csv",row.names = T,quote = F)


#single gene
plot_data<-data.frame(mRNA_exprSet["CA1",])
plot_data<-t(plot_data)
plot_data<-data.frame(plot_data)
plot_data <- cbind(plot_data,sample=group$group)
#
library(ggplot2)
#install.packages("ggpubr")
library(ggpubr)
library(dplyr)
p<-ggplot(plot_data,aes(x=sample,y=CA1,fill=sample))+
  geom_boxplot()+
  theme_classic()+
  ggpubr::stat_compare_means(color="red")+
  ggsci::scale_fill_jco()+
  theme(legend.position = "none")+
  ylab("CA1 counts")
print(p)

##volcano
RES <- read.csv("DESeq_res.csv",header = T,row.names = 1,check.names = F)
DEGs_file <- RES
DEGs_file$sig <- ifelse(DEGs_file$padj < 0.05 & abs(DEGs_file$log2FoldChange) >= 1,
                        ifelse(DEGs_file$log2FoldChange >1,'up','down'),'none')
table(DEGs_file$sig)

volcano_color <- c( "#DF7565", "#2FAECE", "gray80")
volcano_plot <- function(dataframe){
  ggplot(data = dataframe,aes(log2FoldChange,-log10(padj),color = sig))+geom_point(size = 2.2)+
    scale_colour_manual(values = volcano_color)+
    geom_point(data = top,aes(log2FoldChange,-log10(padj)),color =  "#6A5ACD",size=3,alpha=0.9)+
    labs(title="DEGs_volcano",x="log2(fold change)",y="-log10(padj)")+ 
    geom_hline(yintercept = c(-log10(0.05)),lwd= 1.3,color= "orange",lty= "dashed")+
    geom_vline(xintercept = c(-1,1),lwd= 1.5,color= "orange",lty= "dashed")+
    geom_label_repel(data= top,aes(log2FoldChange,-log10(padj),label=gene),nudge_x= 1,nudge_y= 5,
                     color= "white",alpha= 0.9,point.padding = 0.5,size= 6,fill= "#6A5ACD",
                     segment.size = 0.5,segment.color = "grey50",direction= "y",hjust= 0.5)+
    theme_bw()+
    theme(axis.text.x = element_text(size = 24),
          axis.text.y = element_text(size = 24),
          axis.title = element_text(size = 24),
          legend.text = element_text(size = 24),
          plot.title = element_text(size = 24))+
    guides(color = guide_legend(override.aes = list(size = 5),title = NULL))
}
DEGs_file$sig <- factor(DEGs_file$sig,levels = c('up','down','none'),ordered = T)
top_up <- DEGs_file %>% filter(sig == "up") %>% top_n(4, abs(log2FoldChange))
top_down <- DEGs_file %>% filter(sig == "down") %>% top_n(4, abs(log2FoldChange))
top <- rbind(top_up,top_down)
top$gene <- rownames(top)

p1 <- volcano_plot(DEGs_file)
ggsave(filename = 'volcano.pdf',plot = p1,width = 8,height = 6)



#BiocManager::install("ComplexHeatmap")
#BiocManager::install("circlize")
library(ComplexHeatmap)
library(circlize)
library(dplyr)
expr <- read.csv("mRNA_exprset_vst.csv",header = T,row.names = 1,check.names = F)

top_up <- DEGs_file %>% filter(sig == "up") %>% top_n(20, abs(log2FoldChange))
top_down <- DEGs_file %>% filter(sig == "down") %>% top_n(20, abs(log2FoldChange))
top <- rbind(top_up,top_down)
top$gene <- rownames(top)


DEG_id1 <- rownames(top)
DEG_exp <- expr[DEG_id1,]
hmexp <- na.omit(DEG_exp)

eset_dat <- hmexp
index <- DEG_id1
index_matrix <- t(scale(t(eset_dat[index,])))
index_matrix[index_matrix >= 1] = 1
index_matrix[index_matrix <= -1] = -1
hmexp <- index_matrix
col_fun <- colorRamp2(
  c(-1, 0, 1), 
  c("orange", "#EEEEEE", "purple"),space = "RGB"
)
table(group$group)
pdf("pheatmap.pdf", width=7, height=6)

ha1 = HeatmapAnnotation(group = as.factor(c(rep("tumor", 584),rep("normal",48))),col =list(group = c("tumor" = "pink", "normal" = "#95d6f0")))
densityHeatmap(hmexp, ylim = c(-1, 1),col=colorRampPalette(c("blue", "white", "red"))(100),quantile_gp = gpar(fontsize = 7),title = " ", 
               ylab = "Expression",top_annotation = ha1)%v%
  #HeatmapAnnotation(Expression = anno_barplot(1:length(colnames(hmexp)))) %v%
  Heatmap(hmexp, name = "expression",col =col_fun,show_row_names = FALSE,show_column_names = FALSE, cluster_rows =TRUE,height = unit(9, "cm"))
dev.off()

write.csv(deg,file = "DEG.csv")

##score----
setwd("E:/YQNC-10602-1/02_score_km")
rm(list = ls())
options(stringsAsFactors = F)
library(tidyverse)
library(msigdbr)  #install.packages("msigdbr")
library(GSVA) 
library(GSEABase)
library(pheatmap)
library(limma)
library(BiocParallel)
library(ggthemes)
#install.packages("ggprism")
library(ggprism)
library(Biobase)
#library(multtest)
library(ggpubr)
library(openxlsx)
library(data.table)
library(tidyverse)
library(survival)
library(survminer)

dat<- fread("E:/YQNC-10602-1/01_DEG/mRNA_exprset_vst.csv") %>% as.data.frame()
rownames(dat) <- dat[,1]
dat <- dat[,-1]
dat <- as.matrix(dat)
group <- read.csv("E:/YQNC-10602-1/00_rawdata/tcga_xena/CRC_group.csv",check.names = F,row.names = 1,header = T)

geneset <- read.csv("E:/YQNC-10602-1/00_rawdata/线粒体DNA甲基化相关基因.csv",header = T,check.names = F)
geneset <- as.list(geneset)

gsva_mat <- gsva(expr=dat, method="gsva",
                 gset.idx.list=geneset, 
                 kcdf="Gaussian" ,
                 verbose=T, 
                 parallel.sz = parallel::detectCores())#

write.csv(gsva_mat,"01_gsva_matrix.csv")

##
score <- data.frame(t(gsva_mat))
colnames(score) <- "Score"
score$group <- group[,1]


pdf("02_score_boxplot.pdf",height = 6,width = )
theme_set(theme_bw())
p1 <- ggplot(data = score,aes(x=group,y=Score,color=group))+geom_boxplot()+
  geom_point(position = "jitter")+stat_compare_means(method = "wilcox.test")+
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))+
  theme(axis.title = element_text(size = 14))+
  theme(axis.text = element_text(size = 12))
print(p1)
dev.off()

##KM
survival <- read.csv("E:/YQNC-10602-1/00_rawdata/tcga_xena/survival_CRC.csv", header = T,check.names = F)
#colnames(survival)[1] <- "id.small"
time <- data.frame(id.small = survival$sample, fustat = survival$OS,
                   futime = survival$OS.time)
time$futime <- ifelse(time$futime > 0, time$futime, NA)
time <- na.omit(time)

dat1 <- as.data.frame(t(dat))
sample_long <- row.names(dat1)
dat1$id.small <- sample_long

expr.time <- merge(time, dat1, by = "id.small")
rownames(expr.time) <- expr.time$id.small
expr.time <- expr.time[,-1]
expr.time <- expr.time[substr(rownames(expr.time), 14, 16) == "01A",]
expr <-expr.time 
expr$futime=expr$futime/365


score1 <- score[substr(rownames(score), 14, 16) == "01A",]
dat2 <- as.data.frame(score1)
dat3 <- data.frame(row.names = rownames(dat2),score=dat2$Score,futime=expr$futime,fustat=expr$fustat)


bestthreshold <- surv_cutpoint(dat3,time = "futime",
                               event = "fustat",
                               "score",
                               minprop = 0.30,
                               progressbar = TRUE)
bestthreshold <- bestthreshold$cutpoint$cutpoint #-0.06332873
group <- ifelse(dat3[,1] > bestthreshold,"high","low")
diff = survdiff(Surv(futime, fustat) ~ group,data = dat3)
pValue = 1-pchisq(diff$chisq,df=1)
pValue = round(pValue,6)
fit <- survfit(Surv(futime, fustat) ~ group, data = dat3)
p <- ggsurvplot(fit,
                conf.int=TRUE,
                pval=TRUE,
                risk.table=TRUE,
                xlab="time (years)",
                #legend.labs=legend.labs,
                legend.title="Score
                ",
                #linetype = lty,
                palette = c( "red", "blue"),
                title="Kaplan-Meier Curve for Survival",
                risk.table.height=.15)
pdf("03_km.pdf",height = 9,width = 9)
print(p)
dev.off()



##wgcna----
rm(list = ls())
library(WGCNA)
library(impute)
library(preprocessCore)
library(reshape2)
library(stringr)
library(data.table)
library(dplyr)

options(stringsAsFactors = FALSE)
allowWGCNAThreads()
enableWGCNAThreads()

count <- fread("mRNA_exprset_vst.csv") %>% as.data.frame()
rownames(count) <- count$V1
count <- count[,-1]
count <- count[, substr(colnames(count), 14, 16) == "01A"]
count <- t(count)
count[,] <- as.numeric(unlist(count[,]))
count <- count[complete.cases(count),]


score <- read.csv("01_gsva_matrix.csv",header = T,row.names = 1,check.names = F)
score <- score[, substr(colnames(score), 14, 16) == "01A"]
score <- t(score)
colnames(score) <- "Score"
dat <- as.data.frame(score)
str(dat)


##
gsg = goodSamplesGenes(count, verbose = 3);
if (!gsg$allOK){
  if (sum(!gsg$goodGenes)>0)
    printFlush(paste("Removing genes:",
                     paste(names(count)[!gsg$goodGenes], collapse = ",")));
  if (sum(!gsg$goodSamples)>0)
    printFlush(paste("Removing samples:",
                     paste(rownames(count)[!gsg$goodSamples], collapse = ",")));
  count = count[gsg$goodSamples, gsg$goodGenes]
}
nGenes = ncol(count)
nSamples = nrow(count)
dim(count)

#
sampleTree = hclust(dist(count), method = "complete")
pdf("01_sample_clustering.pdf",height = 8,width = 10)
traitColors = numbers2colors(dat, signed = TRUE) 
plotDendroAndColors(sampleTree, traitColors,dendroLabels = FALSE,
                    groupLabels = names(dat),
                    main = "Sample dendrogram and trait heatmap")
dev.off()


####
powers = c(c(1:10), seq(from = 12, to=16, by=2))
sft = pickSoftThreshold(count, powerVector=powers,verbose=5)
power = sft$powerEstimate
power#7

pdf("02_softPower.pdf",height = 8,width = 10)
par(mfrow = c(1,2))
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",
     ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,col="red")
abline(h=0.85,col="red")

###
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers,col="red")
dev.off()


######
cor <- WGCNA::cor
type = "unsigned"
corType = "pearson"
maxPOutliers = ifelse(corType=="pearson",1,0.05)
robustY = ifelse(corType=="pearson",T,F)
net = blockwiseModules(count, power = 7, maxBlockSize = nGenes,
                       TOMType = type, minModuleSize = 100,
                       reassignThreshold = 0, mergeCutHeight = 0.15,
                       numericLabels = TRUE, pamRespectsDendro = FALSE,
                       saveTOMs=TRUE, corType = corType, 
                       maxPOutliers=maxPOutliers, loadTOMs=TRUE,
                       saveTOMFileBase = paste0("WGCNA TOM"),
                       verbose = 3)

table(net$colors)

moduleLabels = net$colors
moduleColors = labels2colors(moduleLabels)
pdf("03_cluster_dendrogram.pdf",height = 8,width = 8)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()

#####
MEs = net$MEs
MEs_col = MEs
colnames(MEs_col) = paste0("ME", labels2colors(
  as.numeric(str_replace_all(colnames(MEs),"ME",""))))
MEs_col = orderMEs(MEs_col)
pdf("04_Eigengene adjacency heatmap.pdf",height = 8,width = 8)
plotEigengeneNetworks(MEs_col, "Eigengene adjacency heatmap", 
                      marDendro = c(1,2,2,4),
                      marHeatmap = c(3,4,2,2), plotDendrograms = T, 
                      xLabelsAngle = 90)
dev.off()

### 
if (corType=="pearsoon") {
  modTraitCor = cor(MEs_col, dat, use = "p")
  modTraitP = corPvalueStudent(modTraitCor, nSamples)
} else {
  modTraitCorP = bicorAndPvalue(MEs_col, dat, robustY=robustY)
  modTraitCor = modTraitCorP$bicor
  modTraitP   = modTraitCorP$p
}



# signif
textMatrix = paste(signif(modTraitCor, 2), "\n(", signif(modTraitP, 1), ")", sep = "")
dim(textMatrix) = dim(modTraitCor)
pdf("05_Module_trait relationship.pdf",height = 6,width = 4)
labeledHeatmap(Matrix = modTraitCor, xLabels = colnames(dat), 
               yLabels = colnames(MEs_col), 
               ySymbols = colnames(MEs_col), colorLabels = FALSE, 
               colors = blueWhiteRed(50), 
               textMatrix = textMatrix, setStdMargins = FALSE, 
               cex.text = 0.5, zlim = c(-1,1),
               main = paste("Module-trait relationships"))
dev.off()

##MM
modNames = substring(names(MEs_col), 3)
geneModuleMembership = as.data.frame(cor(count, MEs, method  = "spearman"))
MMPvalue = as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
names(geneModuleMembership) = paste("MM", modNames, sep="")
names(MMPvalue) = paste("p.MM", modNames, sep = "")

##GS(score)
traitNames = names(dat)
geneTraitSignificance = as.data.frame(cor(count, dat,method  = "spearman"))
GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples))
names(geneTraitSignificance) = paste("GS.", traitNames, sep="")
names(GSPvalue) = paste("p.GS.", traitNames, sep = "")


module = "red"
column = match(module, modNames)
moduleGenes_red <- names(net$colors)[which(moduleColors == module)]
write.csv(moduleGenes_red, "06_red.csv",row.names = T)
pdf("07_red.pdf",height = 5,width = 6)
#par(mfrow =c(1,2))
verboseScatterplot(abs(geneModuleMembership[moduleGenes_red, column]),
                   abs(geneTraitSignificance[moduleGenes_red,1 ]),
                   xlab =paste("ModuleMembership in", module,"module"),
                   ylab ="GenesignificanceforScore",
                   main =paste("Modulemembershipvs.genesignificance\n"),
                   cex.main = 1.2, cex.lab = 1.2, cex.axis= 1.2,col= module)

dev.off()



moduleGenes <- c(moduleGenes_turquoise)
write.csv(moduleGenes, "08_moduleGenes.csv",row.names = T)


##DEGs and Modulegenes
deg <- read.csv("E:/YQNC-10602-1/01_DEG/DEG.csv",header = T,row.names = 1,check.names = F)
gene <- read.csv("E:/YQNC-10602-1/03_wgcna/08_moduleGenes.csv",header = T,row.names = 1,check.names = F)

library(ggvenn)
x <- list(DEGs=rownames(deg),ModuleGenes=gene$x)
pdf("E:/YQNC-10602-1/03_wgcna/09_venn.pdf",height = 6,width = 6)
ggvenn(x,show_percentage = TRUE, stroke_linetype = 2,set_name_size = 5, stroke_size = 1,
       fill_color = c("#BDC78A", "#ACBFC6"),text_size=5)
dev.off()
####
intergene <- intersect(rownames(deg),gene$x)
write.csv(intergene,file = "E:/YQNC-10602-1/03_wgcna/10_genes.csv")




##kegg/go----
setwd("E:/YQNC-10602-1/04_enrichment")
rm(list = ls())
source('GO_KEGG.R')
gene <- read.csv("E:/YQNC-10602-1/03_wgcna/10_genes.csv",header = T,row.names = 1,check.names = F)
gene <-gene$x
rdf <- enrich(gene)



## risk model----

setwd("E:/YQNC-10602-1/05_model")
rm(list = ls())
library(survival)
library(glmnet)
library(rms)
library(ggplot2)
library(survminer)
library(plyr)
library(timeROC)
library(tinyarray)
library(caret)
library(openxlsx)
library(survivalROC)
library(BiocGenerics)
library(pheatmap)
library(table1)


### train data prepare
genelist <- read.csv("E:/YQNC-10602-1/03_wgcna/10_genes.csv",row.names = 1,header = T,check.names = F)
geneexpr <- read.csv("E:/YQNC-10602-1/01_DEG/mRNA_exprset_vst.csv",header = T,row.names = 1,check.names = F)


geneexpr.filt <- geneexpr[, substr(colnames(geneexpr), 14, 16) == "01A"]
gene.a <- geneexpr.filt[genelist$x, ]
gene.a1 <- as.data.frame(t(gene.a))


survival <- read.csv("E:/YQNC-10602-1/00_rawdata/tcga_xena/survival_CRC.csv", header = T,check.names = F)
survival <- survival[substr(survival$sample,14,16) == "01A",]

#colnames(survival)[1] <- "id.small"
time <- data.frame(id.small = survival$sample, fustat = survival$OS,
                   futime = survival$OS.time)
time$futime <- ifelse(time$futime > 0, time$futime, NA)
time <- na.omit(time)


sample_long <- row.names(gene.a1)
gene.a1$id.small <- sample_long
colnames(gene.a1)
expr.time <- merge(time, gene.a1, by = "id.small")
rownames(expr.time) <- expr.time$id.small
expr.time <- expr.time[,-1]
expr_OS_TCGA <-expr.time
colnames(expr_OS_TCGA) <- gsub(pattern = "\\-", replacement = "_",
                               colnames(expr_OS_TCGA))

### test data prepare
geneexpr <- read.csv("E:/YQNC-10602-1/00_rawdata/geo/GSE87211/expr.csv",header = T,row.names = 1,check.names = F)

gene.a <- geneexpr[genelist$x, ]
gene.a <- na.omit(gene.a)
gene.a1 <- as.data.frame(t(gene.a))


clinicalall <- read.csv("E:/YQNC-10602-1/00_rawdata/geo/GSE87211/clinical.csv",header = T,row.names = 1, check.names = F)
time <- data.frame(id.small = rownames(clinicalall), fustat = clinicalall$OS,
                   futime = clinicalall$OS.time)
time$futime <- ifelse(time$futime > 0, time$futime, NA)
time <- na.omit(time)

sample_long <- row.names(gene.a1)
gene.a1$id.small <- sample_long
colnames(gene.a1)
expr.time <- merge(time, gene.a1, by = "id.small")
rownames(expr.time) <- expr.time$id.small
expr.time <- expr.time[,-1]
survival_GEO <-expr.time
colnames(survival_GEO) <- gsub(pattern = "\\-", replacement = "_",
                               colnames(survival_GEO))

gene1 <- colnames(expr_OS_TCGA)[-(1:2)]
gene2 <- colnames(survival_GEO)[-(1:2)]
gene <- intersect(colnames(expr_OS_TCGA)[-(1:2)],colnames(survival_GEO)[-(1:2)])

expr_OS_TCGA <- expr_OS_TCGA[,c("futime","fustat",gene)]

survival_GEO <- survival_GEO[,c("futime","fustat",gene)]

write.csv(expr_OS_TCGA,file = "expr_OS_TCGA.csv")
write.csv(survival_GEO,file = "survival_GEO.csv")



set.seed(1993)
trainRowNumbers <- createDataPartition(expr_OS_TCGA$fustat, p=0.7, list=FALSE)
train_data <- expr_OS_TCGA[trainRowNumbers,]
valid_data <- expr_OS_TCGA[-trainRowNumbers,]

pFilter = 0.01
cox_train <- train_data
outTab=data.frame()
for(i in colnames(cox_train[,3:ncol(cox_train)])){
  cox <- coxph(Surv(futime, fustat) ~ cox_train[,i], data = cox_train)
  coxSummary = summary(cox)
  coxP=coxSummary$coefficients[,"Pr(>|z|)"]
  outTab=rbind(outTab,
               cbind(id=i,
                     z=coxSummary$coefficients[,"z"],
                     HR=coxSummary$conf.int[,"exp(coef)"],
                     HR.95L=coxSummary$conf.int[,"lower .95"],
                     HR.95H=coxSummary$conf.int[,"upper .95"],
                     pvalue=coxSummary$coefficients[,"Pr(>|z|)"])
  )
}
outTab = outTab[is.na(outTab$pvalue)==FALSE,]
outTab=outTab[order(as.numeric(as.vector(outTab$pvalue))),]

sigTab=outTab[as.numeric(as.vector(outTab$pvalue)) < pFilter,]
sigGenes=c("futime","fustat")
sigGenes=c(sigGenes,as.vector(sigTab[,1]))
uniSigExp=cox_train[,sigGenes]
write.csv(sigTab,file = "01_univariateCox_Result.csv")
#PH
fml <- as.formula(paste0('Surv(futime,fustat)~',paste0(colnames(uniSigExp)[-c(1:2)],collapse = '+')))
f <- coxph(fml, data=uniSigExp,id = rownames(uniSigExp))
# summary(cox)
cox.zph.fit <- cox.zph(f)
pdf("02_univariateCox_Result_PH.pdf",height = 10,width = 16)
ggcoxzph(cox.zph.fit)
dev.off()

ph_res <- as.data.frame(cox.zph.fit$table)
ph_genes <- subset(rownames(ph_res),ph_res$p > 0.05)
if('GLOBAL' %in% ph_genes){
  ph_genes <- ph_genes[-length(ph_genes)]
}else{
  ph_genes <- ph_genes
}
ph_genes2 <- c(c("futime","fustat"),as.vector(ph_genes))

uniSigExp = uniSigExp[,ph_genes2]
write.csv(ph_res,file = "03_univariateCox_Result_PH.csv")
write.csv(uniSigExp,file = "04_univariateCox_Result_expr.csv")

#

rownames(sigTab) <- sigTab[,1]
sigTab <- sigTab[,-1]
univariateCox_Result <- sigTab[ph_genes,]

univariateCox_Result[1:5] = lapply(univariateCox_Result[1:5], FUN = function(y){as.numeric(y)})
str(univariateCox_Result)
p.value <- signif(univariateCox_Result[,5], digits=2)
Coefficient<-signif(univariateCox_Result[,1], digits=2)
HR <-signif(univariateCox_Result[,2], digits=2);#exp(beta)
HR.confint.lower <- signif(univariateCox_Result[,3], digits=2)
HR.confint.upper <- signif(univariateCox_Result[,4], digits=2)
HR.combine <- paste0(HR, " (",
                     HR.confint.lower, "-", HR.confint.upper, ")")

rescox.temp.1<-cbind(HR, HR.confint.lower,HR.confint.upper,HR.combine,p.value)
names(rescox.temp.1)<-c("HR", "HR.confint.lower", "HR.confint.upper",'HR.combine',
                        "p.value")
rownames(rescox.temp.1) <- rownames(univariateCox_Result)
write.csv(rescox.temp.1,file = "05_univariateCox_plotdata.csv")


univOut_sig.plot.univar <- rescox.temp.1
gene <- rownames(univOut_sig.plot.univar)
hr <- univOut_sig.plot.univar[,1]
hrLow <- univOut_sig.plot.univar[,2]
hrHigh <- univOut_sig.plot.univar[,3]
Hazard.ratio <- univOut_sig.plot.univar[,4]
pVal <- univOut_sig.plot.univar[,5]


pdf("06_univOut_sig.plot.pdf",height = 8,width = 10)
n <- nrow(univOut_sig.plot.univar)
nRow <- n+2
ylim <- c(1,nRow)
layout(matrix(c(1,2),nc=2),width=c(3,2.5))
xlim = c(0,4)
par(mar=c(4,2.5,2,1))
layout(matrix(c(1,1,1,2,2,2), 1, 6, byrow = TRUE))
plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,xlab="",ylab="")
text.cex=1.5
text(0,n:1,gene,adj=0,cex=text.cex)
text(1.5+0.2,n:1,pVal,adj=1,cex=text.cex);text(1.5+0.2,n+1,'pvalue',cex=text.cex,font=2,adj=1)
text(3,n:1,Hazard.ratio,adj=1,cex=text.cex);text(3,n+1,'Hazard ratio',cex=text.cex,font=2,adj=1,)
highlim <- max(as.numeric(hrHigh))+0.1
par(mar=c(4,1,2,1),mgp=c(2,0.5,0))
xlim = c(max(c(0,min(as.numeric(hrLow))))-0.4,highlim)
plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,ylab="",xaxs="i",xlab="Hazard ratio",cex.lab=2)
arrows(as.numeric(hrLow),n:1,as.numeric(hrHigh),n:1,angle=90,code=3,length=0.05,col="darkblue",lwd=2.5)
abline(v=1,col="black",lty=2,lwd=2)

boxcolor = ifelse(as.numeric(hr) > 1, 'red', 'green')

points(as.numeric(hr), n:1, pch = 15, col = boxcolor, cex=1.3)
axis(1, lwd = 1.5,cex.axis=text.cex,cex.lab=1.5)
dev.off()


##lasso
cox.data <- uniSigExp
colnames(cox.data)[1:2] <- c("futime", "fustat")
cox.data$futime <- as.numeric(cox.data$futime)
cox.data$fustat <- as.numeric(cox.data$fustat)
str(cox.data)
x = as.matrix(cox.data[, colnames(cox.data)[-(1:2)]])
y = data.matrix(Surv(cox.data$futime,cox.data$fustat))
set.seed(68)
cvfit <- cv.glmnet(x, y, family = "cox", maxit = 1000)
fit.train <- cvfit$glmnet.fit

coef <- coef(cvfit, s = cvfit$lambda.min)


pdf(file = '07_lasso.Binomial.Deviance.pdf',height = 9,width = 9)
plot(cvfit, xlab = "Log Lambda", cex.lab = 2.4) + text(x = log(cvfit$lambda.min),
                                                       y = 11.7, paste("Lambda.min\n", round(cvfit$lambda.min, 3)), cex = 2, adj = 0.5) +
  text(x = log(cvfit$lambda.1se), y = 12, paste("Lambda.lse\n", round(cvfit$lambda.1se,3)), cex = 2)
dev.off()

pdf(file = '08_lasso.coefficients.venalty.pdf',height = 9,width = 9)
par(mgp = c(4, 1, 0), mai = c(2, 2, 1, 1))

plot(fit.train, xvar = "lambda", cex.lab = 3) + abline(v = c(log(cvfit$lambda.min),
                                                             log(cvfit$lambda.1se)), lty = 2) +
  text(x = log(cvfit$lambda.min), y = 0.1, paste("Lambda.min\n",
                                                 round(cvfit$lambda.min, 3)), cex = 1.6, adj = 0.9) +
  text(x = log(cvfit$lambda.1se),
       y = -0.1, paste("Lambda.lse\n", round(cvfit$lambda.1se, 3)), cex = 1.6, adj = 0.9)
dev.off()

##
index <- which(as.numeric(coef) != 0)
actCoef <- coef[index]
lassoGene <-  row.names(coef)[index]
lassoGene <- data.frame(gene=lassoGene,coefficient=actCoef)
write.csv(lassoGene,file = "09_lassoGene_coef.csv",row.names = F)

lassoGene <- c("fustat", "futime", lassoGene$gene)
cox.data <- cox.data[, lassoGene]

if (ncol(cox.data) < 3) next
cox.data.step <- na.omit(cox.data[, c("futime", "fustat", colnames(cox.data)[-(1:2)])])


multi_rt = cox.data.step
multiCox <- coxph(Surv(futime, fustat) ~ ., data = multi_rt)
multiCox = step(multiCox,direction = "both")

multiCoxSum = summary(multiCox)

multioutTab=data.frame()
multioutTab=cbind(
  coef=multiCoxSum$coefficients[,"coef"],
  HR=multiCoxSum$conf.int[,"exp(coef)"],
  HR.95L=multiCoxSum$conf.int[,"lower .95"],
  HR.95H=multiCoxSum$conf.int[,"upper .95"],
  pvalue=multiCoxSum$coefficients[,"Pr(>|z|)"])
multioutTab = as.data.frame(cbind(id=row.names(multioutTab),multioutTab))


mutilTab = multioutTab
mutilGenes=c("futime","fustat")
mutilGenes=c(mutilGenes,as.vector(mutilTab[,1]))
multiExp <- multi_rt[,mutilGenes]
mutifml <- as.formula(paste0('Surv(futime,fustat)~',paste0(colnames(multiExp)[-(1:2)],collapse = '+')))
mutif <- coxph(mutifml, data=multiExp,id = rownames(multiExp))
multiCox <- mutif

write.csv(mutilTab,file = "10_multiCox_Result.csv")
write.csv(multiExp,file = "11_multiCox_expr.csv") 


##
multiCox_Result <- read.csv("10_multiCox_Result.csv",header = T,row.names = 1,check.names = F)
multiCox_Result <- multiCox_Result[,-1]
str(multiCox_Result)
p.value <- signif(multiCox_Result[,5], digits=2)
Coefficient<-signif(multiCox_Result[,1], digits=2)
HR <-signif(multiCox_Result[,2], digits=2);#exp(beta)
HR.confint.lower <- signif(multiCox_Result[,3], digits=2)
HR.confint.upper <- signif(multiCox_Result[,4], digits=2)
HR.combine <- paste0(HR, " (",
                     HR.confint.lower, "-", HR.confint.upper, ")")

rescox.temp.1<-cbind(HR, HR.confint.lower,HR.confint.upper,HR.combine,p.value)
names(rescox.temp.1)<-c("HR", "HR.confint.lower", "HR.confint.upper",'HR.combine',
                        "p.value")
rownames(rescox.temp.1) <- rownames(multiCox_Result)
write.csv(rescox.temp.1,file = "12_multiCox_plotdata.csv")

#
multiOut_sig.plot.multivar <- rescox.temp.1
gene <- rownames(multiOut_sig.plot.multivar)
hr <- multiOut_sig.plot.multivar[,1]
hrLow <- multiOut_sig.plot.multivar[,2]
hrHigh <- multiOut_sig.plot.multivar[,3]
Hazard.ratio <- multiOut_sig.plot.multivar[,4]
pVal <- multiOut_sig.plot.multivar[,5]


pdf("13_multiCox_sig.plot.pdf",height = 4,width = 8)
n <- nrow(multiOut_sig.plot.multivar)
nRow <- n+1
ylim <- c(1,nRow)
layout(matrix(c(1,2),nc=2),width=c(3,2.5))
xlim = c(0,3)
par(mar=c(4,2.5,2,1))
layout(matrix(c(1,1,1,2,2,2), 1, 6, byrow = TRUE))
plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,xlab="",ylab="")
text.cex=1.3
text(0,n:1,gene,adj=0,cex=text.cex)
text(1.5+0.2,n:1,pVal,adj=1,cex=text.cex);text(1.5+0.2,n+1,'pvalue',cex=text.cex,font=2,adj=1)
text(3,n:1,Hazard.ratio,adj=1,cex=text.cex);text(3,n+1,'Hazard ratio',cex=text.cex,font=2,adj=1,)
highlim <- max(as.numeric(hrHigh))+0.1
par(mar=c(4,1,2,1),mgp=c(2,0.5,0))
xlim = c(max(c(0,min(as.numeric(hrLow))))-0.4,highlim)
plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,ylab="",xaxs="i",xlab="Hazard ratio",cex.lab=2)
arrows(as.numeric(hrLow),n:1,as.numeric(hrHigh),n:1,angle=90,code=3,length=0.05,col="darkblue",lwd=2.5)
abline(v=1,col="black",lty=2,lwd=2)
boxcolor = ifelse(as.numeric(hr) > 1, 'red', 'green')
points(as.numeric(hr), n:1, pch = 15, col = boxcolor, cex=1.3)
axis(1, lwd = 1.5,cex.axis=text.cex,cex.lab=1.5)
dev.off()



riskScore=predict(multiCox,type="risk",newdata=multiExp)
cox.data.plot <- cbind(multiExp,riskScore)
cox.data.plot$futime <- as.numeric(as.character(cox.data.plot$futime))
cox.data.plot$riskScore <- as.numeric(cox.data.plot$riskScore)
cox.data.plot <- cox.data.plot[order(cox.data.plot$riskScore),]

write.csv(cox.data.plot, file = "14_risk.train.csv", quote = F)

##
risk.train = cox.data.plot
risk.train$futime=risk.train$futime/365

##KM curve
bestthreshold.surv <- surv_cutpoint(risk.train,time = "futime",
                                    event = "fustat",
                                    'riskScore',
                                    minprop = 0.30,
                                    progressbar = TRUE)
bestthreshold.train <- bestthreshold.surv$cutpoint$cutpoint# 1.14909
group <- ifelse(risk.train$riskScore > bestthreshold.train, 'high','low')

diff_train=survdiff(Surv(futime, fustat) ~group,data = risk.train)
pValue=1-pchisq(diff_train$chisq,df=1)
pValue=round(pValue,6)
fit_train <- survfit(Surv(futime, fustat) ~ group, data = risk.train)
summary(fit_train)
risk.train.group <- cbind(risk.train,group)
risk.train.group <- data.frame(id=row.names(risk.train.group),risk.train.group)
write.csv(risk.train.group,"15_risk.train.group.csv",row.names = F)

##
pdf(file="16_survival.coefficient.train.pdf",height = 9,width = 9)
ggsurvplot(fit_train,
           conf.int=TRUE,
           pval=TRUE,
           risk.table=TRUE,
           xlab="time (years)",
           #legend.labs=legend.labs,
           legend.title="Risk",
           #linetype = lty,
           palette = c( "red", "blue"),
           title="Kaplan-Meier Curve for Survival",
           risk.table.height=.15) %>% print()
dev.off()

#ROC
ROC_plot_training <-timeROC(T=risk.train$futime,                  
                            delta=risk.train$fustat,
                            marker=risk.train$riskScore,             
                            cause=1,                                    
                            weighting = "marginal",                    
                            times = c(1,2,3,4,5),                          
                            ROC=TRUE,
                            iid=TRUE)
print(ROC_plot_training)

##timeROC
pdf(file="17_train.ROC.pdf",height = 9,width = 9)
plot(ROC_plot_training,
     time=1, col="#FA8072", lty=1,lwd=2,cex.main=1.3, cex.lab=1.2, cex.axis=1.2, font=1.2)   
plot(ROC_plot_training,
     time=2, col="#63B8FF", add=TRUE, lty=1,lwd=2,cex.main=1.3, cex.lab=1.2, cex.axis=1.2, font=1.2)   
plot(ROC_plot_training,
     time=3, col="#FFC1C1", add=TRUE, lty=1,lwd=2,cex.main=1.3, cex.lab=1.2, cex.axis=1.2, font=1.2)
legend("bottomright",
       c(paste0("1 years"," (AUC=",sprintf("%.3f",ROC_plot_training[["AUC"]][1]),")"),
         paste0("2 years"," (AUC=",sprintf("%.3f",ROC_plot_training[["AUC"]][2]),")"),
         paste0("3 years"," (AUC=",sprintf("%.3f",ROC_plot_training[["AUC"]][3]),")")),
       col=c("#FA8072","#63B8FF","#FFC1C1"), 
       lty=1,  
       lwd=2,  
       bty = "n" 
)
dev.off()


#valid
heatmap_valid <- valid_data[,mutilGenes]
riskScore_valid = predict(multiCox,type="risk",newdata=heatmap_valid)
cox.data.plot.valid <- cbind(heatmap_valid,riskScore = riskScore_valid)
cox.data.plot.valid$futime <- as.numeric(as.character(cox.data.plot.valid$futime))
cox.data.plot.valid$riskScore <- as.numeric(cox.data.plot.valid$riskScore)
cox.data.plot.valid <- cox.data.plot.valid[order(cox.data.plot.valid$riskScore),]
write.csv(cox.data.plot.valid, file = "18_risk.valid.csv", quote = F)


risk.valid = cox.data.plot.valid
risk.valid$futime=risk.valid$futime/365

##KM curve
bestthreshold.surv.valid <- surv_cutpoint(risk.valid,time = "futime",
                                          event = "fustat",
                                          'riskScore',
                                          minprop = 0.30,
                                          progressbar = TRUE)
bestthreshold.valid <- bestthreshold.surv.valid$cutpoint$cutpoint# 1.142021
group.valid <- ifelse(risk.valid$riskScore > bestthreshold.valid, 'high','low')

diff_valid = survdiff(Surv(futime, fustat) ~ group.valid,data = risk.valid)
pValue_valid = 1-pchisq(diff_valid$chisq,df=1)
pValue_valid = round(pValue_valid,6)
fit_valid <- survfit(Surv(futime, fustat) ~ group.valid, data = risk.valid)
summary(fit_train)
risk.valid.group <- cbind(risk.valid,group.valid)
risk.valid.group <- data.frame(id=row.names(risk.valid.group),risk.valid.group)
colnames(risk.valid.group)[7] <- "group"
write.csv(risk.valid.group,"19_risk.valid.group.csv",quote = F)

##
pdf(file="20_survival.coefficient.valid.pdf",height = 9,width = 9)
ggsurvplot(fit_valid,
           conf.int=TRUE,
           pval=TRUE,
           risk.table=TRUE,
           xlab="time (years)",
           #legend.labs=legend.labs,
           legend.title="Risk",
           #linetype = lty,
           palette = c( "red", "blue"),
           title="Kaplan-Meier Curve for Survival",
           risk.table.height=.15) %>% print()
dev.off()

##ROC curve
ROC_plot_valid <-timeROC(T=risk.valid$futime,
                         delta=risk.valid$fustat,
                         marker=risk.valid$riskScore,
                         cause=1,
                         weighting = "marginal",
                         times = c(1,2,3,4,5),
                         ROC=TRUE,
                         iid=TRUE)

print(ROC_plot_valid)

## timeROC
pdf(file="21_valid.ROC.pdf",height = 9,width = 9)
plot(ROC_plot_valid,
     time=1, col="#FA8072", lty=1,lwd=2,cex.main=1.3, cex.lab=1.2, cex.axis=1.2, font=1.2,title = " ")
plot(ROC_plot_valid,
     time=2, col="#63B8FF", add=TRUE, lty=1,lwd=2,cex.main=1.3, cex.lab=1.2, cex.axis=1.2, font=1.2)
plot(ROC_plot_valid,
     time=3, col="#FFC1C1", add=TRUE, lty=1,lwd=2,cex.main=1.3, cex.lab=1.2, cex.axis=1.2, font=1.2)
legend("bottomright",
       c(paste0("1 years"," (AUC=",sprintf("%.3f",ROC_plot_valid[["AUC"]][1]),")"),
         paste0("2 years"," (AUC=",sprintf("%.3f",ROC_plot_valid[["AUC"]][2]),")"),
         paste0("3 years"," (AUC=",sprintf("%.3f",ROC_plot_valid[["AUC"]][3]),")")),
       col=c("#FA8072","#63B8FF","#FFC1C1"),
       lty=1,
       lwd=2,
       bty = "n"
)
dev.off()


###test
heatmap_test <- survival_GEO[,mutilGenes]
riskScore_test = predict(multiCox,type="risk",newdata=heatmap_test)
cox.data.plot.test <- cbind(heatmap_test,riskScore = riskScore_test)
cox.data.plot.test$futime <- as.numeric(as.character(cox.data.plot.test$futime))
cox.data.plot.test$riskScore <- as.numeric(cox.data.plot.test$riskScore)
cox.data.plot.test <- cox.data.plot.test[order(cox.data.plot.test$riskScore),]
write.csv(cox.data.plot.test, file = "22_risk.test.csv", quote = F)

risk.test = cox.data.plot.test
risk.test$futime=risk.test$futime/12
risk.test[1:2] <- as.data.frame(lapply(risk.test[1:2],as.numeric))

##KM curve
bestthreshold.surv.test <- surv_cutpoint(risk.test,time = "futime",
                                         event = "fustat",
                                         'riskScore',
                                         minprop = 0.30,
                                         progressbar = TRUE)

bestthreshold.test <- bestthreshold.surv.test$cutpoint$cutpoint #0.9652549
group.test <- ifelse(risk.test$riskScore > bestthreshold.test, 'high','low')


diff_test = survdiff(Surv(futime, fustat) ~ group.test,data = risk.test)
pValue_test = 1-pchisq(diff_test$chisq,df=1)

pValue_test = round(pValue_test,6)
fit_test <- survfit(Surv(futime, fustat) ~ group.test, data = risk.test)
summary(fit_test)
risk.test.group <- cbind(risk.test,group.test)
risk.test.group <- data.frame(id=row.names(risk.test.group),risk.test.group)
colnames(risk.test.group)[7] <- "group"
write.csv(risk.test.group,"23_risk.test.group.csv",quote = F)

##
pdf(file="24_survival.coefficient.test.pdf",height = 9,width = 9)
ggsurvplot(fit_test,
           conf.int=TRUE,
           pval=TRUE,
           risk.table=TRUE,
           xlab="time (years)",
           #legend.labs=legend.labs,
           legend.title="Risk",
           #linetype = lty,
           palette = c( "red", "blue"),
           title="Kaplan-Meier Curve for Survival",
           risk.table.height=.15) %>% print()
dev.off()

##ROC curve
ROC_plot_test <- timeROC(T = risk.test$futime,
                         delta = risk.test$fustat,
                         marker = risk.test$riskScore,
                         cause = 1,#dead=1
                         weighting = "marginal",
                         times = c(1, 2, 3,4,5),
                         ROC = TRUE,iid = TRUE)
print(ROC_plot_test)

## timeROC
pdf(file="25_test.ROC.pdf",height = 8,width = 8)
plot(ROC_plot_test,
     time=1, col="#FA8072", lty=1,lwd=2,cex.main=1.3, cex.lab=1.2, cex.axis=1.2, font=1.2,title="")
plot(ROC_plot_test,
     time=2, col="#63B8FF", add=TRUE, lty=1,lwd=2,cex.main=1.3, cex.lab=1.2, cex.axis=1.2, font=1.2)    
plot(ROC_plot_test,
     time=3, col="#FFC1C1", add=TRUE, lty=1,lwd=2,cex.main=1.3, cex.lab=1.2, cex.axis=1.2, font=1.2)
legend("bottomright",
       c(paste0("1 years"," (AUC=",sprintf("%.3f",ROC_plot_test[["AUC"]][1]),")"),
         paste0("2 years"," (AUC=",sprintf("%.3f",ROC_plot_test[["AUC"]][2]),")"),
         paste0("3 years"," (AUC=",sprintf("%.3f",ROC_plot_test[["AUC"]][3]),")")),
       col=c("#FA8072","#63B8FF","#FFC1C1"), 
       lty=1,  
       lwd=2,  
       bty = "n" 
)
dev.off()


##risk curve

#risk.train <- read.csv("11_risk.train.group.csv",header = T,row.names = 1,check.names = F)
loc_train = match(c("futime", "fustat", "riskScore"), colnames(risk.train))
datalast_train = risk.train[, loc_train]
datalast_train = data.frame(datalast_train)
#datalast_train$futime = datalast_train$futime/365

pdf(file='26_train.Risk.pdf',height = 12,width = 12)
par(mfrow = c(2, 1))
par(mar = c(2, 4.5, 1, 1))
col = c()
col[sort(datalast_train$riskScore) <= bestthreshold.train] = "blue"
col[sort(datalast_train$riskScore) > bestthreshold.train] = "red"
plot(sort(datalast_train$riskScore), axes = F, xlab = NA, ylab = "Risk Score", col = col,
     mgp = c(2.5, 1, 0), cex.lab = 2)
box(lwd = 2)
abline(v = length(which(sort(datalast_train$riskScore) <= bestthreshold.train)) +
         0.5, lty = "dashed")
abline(h = bestthreshold.train, lty = "dashed")
text(60, bestthreshold.train + 0.5, paste0("threshold = ", round(bestthreshold.train,
                                                                 3)), cex = 1.5, font = 2)
axis(2, seq(0, max(datalast_train$riskScore), 1), cex.axis = 2)
axis(1, seq(0, nrow(datalast_train), 20), cex.axis = 2)
legend("topleft", c("High risk", "Low risk"), pch = 16:16, col = c("red", "blue"),
       cex = 1.25)
# graph2
datalastSORT = datalast_train[order(datalast_train[, "riskScore"]), ]
col = c()
col[datalastSORT[, "fustat"] == 1] = "red"
col[datalastSORT[, "fustat"] == 0] = "blue"
par(mar = c(2, 4.5, 1, 1))
plot(datalastSORT[, "futime"], col = col, pch = 16, axes = F, xlab = NA, mgp = c(2.5,
                                                                                 1, 0), cex.lab = 1.8, ylab = "Following up (years)")
box(lwd = 2)
abline(v = length(which(sort(datalast_train$riskScore) <= bestthreshold.train)) +
         0.5, lty = "dashed")
axis(2, seq(0, max(datalastSORT[, "futime"]), 2), cex.axis = 2)
axis(1, seq(0, nrow(datalast_train), 20), cex.axis = 2)
legend("topleft", c("Dead", "Alive"), pch = 16:16, col = c("red", "blue"),
       cex = 1.25)
dev.off()

###
#risk.valid <- read.csv("14_risk.valid.group.csv",header = T,row.names = 1,check.names = F)
loc_valid = match(c("futime", "fustat", "riskScore"), colnames(risk.valid))
datalast_valid = risk.valid[, loc_valid]
datalast_valid = data.frame(datalast_valid)
#datalast_train$futime = datalast_train$futime/365

pdf(file='27_valid.Risk.pdf',height = 12,width = 12)
par(mfrow = c(2, 1))
par(mar = c(2, 4.5, 1, 1))
col = c()
col[sort(datalast_valid$riskScore) <= bestthreshold.valid] = "blue"
col[sort(datalast_valid$riskScore) > bestthreshold.valid] = "red"
plot(sort(datalast_valid$riskScore), axes = F, xlab = NA, ylab = "Risk Score", col = col,
     mgp = c(2.5, 1, 0), cex.lab = 2)
box(lwd = 2)
abline(v = length(which(sort(datalast_valid$riskScore) <= bestthreshold.valid)) +
         0.5, lty = "dashed")
abline(h = bestthreshold.valid, lty = "dashed")
text(40, bestthreshold.valid + 1, paste0("threshold = ", round(bestthreshold.valid,
                                                               3)), cex = 1.5, font = 2)
axis(2, seq(0, max(datalast_valid$riskScore), 1), cex.axis = 2)
axis(1, seq(0, nrow(datalast_valid), 20), cex.axis = 2)
legend("topleft", c("High risk", "Low risk"), pch = 16:16, col = c("red", "blue"),
       cex = 1.25)
# graph2
datalastSORT = datalast_valid[order(datalast_valid[, "riskScore"]), ]
col = c()
col[datalastSORT[, "fustat"] == 1] = "red"
col[datalastSORT[, "fustat"] == 0] = "blue"
par(mar = c(2, 4.5, 1, 1))
plot(datalastSORT[, "futime"], col = col, pch = 16, axes = F, xlab = NA, mgp = c(2.5,
                                                                                 1, 0), cex.lab = 1.8, ylab = "Following up (years)")
box(lwd = 2)
abline(v = length(which(sort(datalast_valid$riskScore) <= bestthreshold.valid)) +
         0.5, lty = "dashed")
axis(2, seq(0, max(datalastSORT[, "futime"]), 2), cex.axis = 2)
axis(1, seq(0, nrow(datalast_valid), 20), cex.axis = 2)
legend("topleft", c("Dead", "Alive"), pch = 16:16, col = c("red", "blue"),
       cex = 1.25)
dev.off()


###

loc_test = match(c("futime", "fustat", "riskScore"), colnames(risk.test))
datalast_test = risk.test[, loc_test]
datalast_test = data.frame(datalast_test)


pdf(file='28_test.Risk.pdf',height = 12,width = 12)
par(mfrow = c(2, 1))
par(mar = c(2, 4.5, 1, 1))
col = c()
col[sort(datalast_test$riskScore) <= bestthreshold.test] = "blue"
col[sort(datalast_test$riskScore) > bestthreshold.test] = "red"
plot(sort(datalast_test$riskScore), axes = F, xlab = NA, ylab = "Risk Score", col = col,
     mgp = c(2.5, 1, 0), cex.lab = 2)
box(lwd = 2)
abline(v = length(which(sort(datalast_test$riskScore) <= bestthreshold.test)) +
         0.5, lty = "dashed")
abline(h = bestthreshold.test, lty = "dashed")
text(30, bestthreshold.test + 1.5, paste0("threshold = ", round(bestthreshold.test,
                                                                3)), cex = 1.5, font = 2)
axis(2, seq(0, max(datalast_test$riskScore), 1), cex.axis = 2)
axis(1, seq(0, nrow(datalast_test), 50), cex.axis = 2)
legend("topleft", c("High risk", "Low risk"), pch = 16:16, col = c("red", "blue"),
       cex = 1.25)
# graph2
datalastSORT = datalast_test[order(datalast_test[, "riskScore"]), ]
col = c()
col[datalastSORT[, "fustat"] == 1] = "red"
col[datalastSORT[, "fustat"] == 0] = "blue"
par(mar = c(2, 4.5, 1, 1))
plot(datalastSORT[, "futime"], col = col, pch = 16, axes = F, xlab = NA, mgp = c(2.5,
                                                                                 1, 0), cex.lab = 1.8, ylab = "Following up (years)")
box(lwd = 2)
abline(v = length(which(sort(datalast_test$riskScore) <= bestthreshold.test)) +
         0.5, lty = "dashed")
axis(2, seq(0, max(datalastSORT[, "futime"]), 3), cex.axis = 2)
axis(1, seq(0, nrow(datalast_test), 50), cex.axis = 2)
legend("topleft", c("Dead", "Alive"), pch = 16:16, col = c("red", "blue"),
       cex = 1.25)
dev.off()

##heatmap of gene in train
library(pheatmap)
library(ComplexHeatmap)
gene = match(c("TINAG", "EPHB2", "FCN3"), colnames(risk.train))
gene_expr <- t(risk.train[, gene]) %>% as.data.frame()
annotation_col = data.frame(Risk_Level = factor(c(rep("Low",271),rep("High",138))))
rownames(annotation_col) = colnames(gene_expr)
annotation_col$Risk_Level <- as.factor(annotation_col$Risk_Level)
ann_colors = list(Risk_Level = c(High="chocolate1",Low="royalblue1"))

table(risk.train.group$group)

pdf(file = '29_train_heatmap.pdf',width = 6,height = 4)
pheatmap(gene_expr, 
         color = colorRampPalette(colors = c("blue","white","red"))(100),
         scale = "row",fontsize_row=11,show_colnames = F,cluster_cols = F,
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         name = "expression"
)
dev.off()


##heatmap of gene in valid
risk.valid <- read.csv("18_risk.valid.csv",header = T,row.names = 1,check.names = F)
library(pheatmap)
library(ComplexHeatmap)
gene = match(c("TINAG", "EPHB2", "FCN3"), colnames(risk.valid))
gene_expr <- t(risk.valid[, gene]) %>% as.data.frame()
table(risk.valid.group$group.valid)
annotation_col = data.frame(Risk_Level = factor(c(rep("Low",77),rep("High",98))))
rownames(annotation_col) = colnames(gene_expr)
annotation_col$Risk_Level <- as.factor(annotation_col$Risk_Level)
ann_colors = list(Risk_Level = c(High="chocolate1",Low="royalblue1"))


pdf(file = '30_valid_heatmap.pdf',width = 6,height = 4)
pheatmap(as.matrix(gene_expr), 
         color = colorRampPalette(colors = c("blue","white","red"))(100),
         scale = "row",fontsize_row=11,show_colnames = F,cluster_cols = F,
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         name = "expression"
)
dev.off()



##heatmap of gene in test

library(pheatmap)
library(ComplexHeatmap)
gene = match(c("TINAG", "EPHB2", "FCN3"), colnames(risk.test))
gene_expr <- t(risk.test[, gene]) %>% as.data.frame()
table(risk.test.group$group.test)
annotation_col = data.frame(Risk_Level = factor(c(rep("Low",108),rep("High",82))))
rownames(annotation_col) = colnames(gene_expr)
annotation_col$Risk_Level <- as.factor(annotation_col$Risk_Level)
ann_colors = list(Risk_Level = c(High="chocolate1",Low="royalblue1"))



pdf(file = '31_test_heatmap.pdf',width = 6,height = 4)
pheatmap(as.matrix(gene_expr), 
         color = colorRampPalette(colors = c("blue","white","red"))(100),
         scale = "row",fontsize_row=11,show_colnames = F,cluster_cols = F,
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         name = "expression"
)
dev.off()





























##prognosis model----
setwd("E:/YQNC-10602-1/06_prognosis")
rm(list = ls())
library(survival)
pFilter = 0.05  
outTab = data.frame()
univariate_rt = read.csv("01_input.csv", header = T,row.names = 1,check.names = F)
univariate_rt[1:9] <- as.data.frame(lapply(univariate_rt[1:9],as.numeric))
str(univariate_rt)


##单因素
for (i in colnames(univariate_rt[, 3:ncol(univariate_rt)])) {
  univar_cox_duli_ <- coxph(Surv(futime, fustat) ~ univariate_rt[, i], data = univariate_rt)
  univar_cox_duli = summary(univar_cox_duli_)
  test.ph <- cox.zph(univar_cox_duli_)
  outTab = rbind(outTab, cbind(variable = i, coef = univar_cox_duli$coefficients[,"coef"], 
                               HR = univar_cox_duli$conf.int[, "exp(coef)"], 
                               HR.95L = univar_cox_duli$conf.int[,"lower .95"], 
                               HR.95H = univar_cox_duli$conf.int[, "upper .95"], 
                               pvalue = univar_cox_duli$coefficients[,"Pr(>|z|)"],
                               PH=as.numeric(test.ph$table[ ,"p"][2])))
}

outTab = outTab[is.na(outTab$pvalue) == FALSE, ]
outTab = outTab[order(as.numeric(as.vector(outTab$pvalue))), ]
write.csv(outTab, file = "02_univariateCox.Result.csv", row.names = F,
          quote = F)
# 
#sigTab = outTab[as.numeric(as.vector(outTab$pvalue)) < pFilter]
sigTab <-subset(outTab,outTab$pvalue < pFilter & outTab$PH >0.05 )
write.csv(sigTab, file = "03_uniCoxResult.Sig.csv", row.names = F, quote = F)

sigclini = c("futime", "fustat")
sigclini = c(sigclini, as.vector(sigTab[, 1]))
uniSigExp = univariate_rt[, sigclini]
uniSigExp = cbind(id = row.names(uniSigExp), uniSigExp)
write.csv(uniSigExp, file = "04_uniSigExp.csv", row.names = F, quote = F)

##
univariateCox_Result <- read.csv("02_univariateCox.Result.csv",header=T,row.names=1,check.names=F)
p.value<-signif(univariateCox_Result[,5], digits=2)
Coefficient<-signif(univariateCox_Result[,1], digits=2);#coeficient beta
HR <-signif(univariateCox_Result[,2], digits=2);#exp(beta)
HR.confint.lower <- signif(univariateCox_Result[,3], digits=2)
HR.confint.upper <- signif(univariateCox_Result[,4], digits=2)
HR.combine <- paste0(HR, " (",
                     HR.confint.lower, "-", HR.confint.upper, ")")
rescox.temp.1<-cbind(HR, HR.confint.lower,HR.confint.upper,HR.combine,p.value)
names(rescox.temp.1)<-c("HR", "HR.confint.lower", "HR.confint.upper",'HR.combine',
                        "p.value")
rownames(rescox.temp.1) <- rownames(univariateCox_Result)

univOut_sig.plot.univar <- rescox.temp.1
gene <- rownames(univOut_sig.plot.univar)
hr <- univOut_sig.plot.univar[,1]
hrLow <- univOut_sig.plot.univar[,2]
hrHigh <- univOut_sig.plot.univar[,3]
Hazard.ratio <- univOut_sig.plot.univar[,4]
pVal <- univOut_sig.plot.univar[,5]


pdf("05_univOut_sig.plot.pdf",height = 4,width = 10)
n <- nrow(univOut_sig.plot.univar)
nRow <- n+2
ylim <- c(1,nRow)
layout(matrix(c(1,2),nc=2),width=c(3,2.5))
xlim = c(0,4)
par(mar=c(4,2.5,2,1))
layout(matrix(c(1,1,1,2,2,2), 1, 6, byrow = TRUE))
plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,xlab="",ylab="")
text.cex=1.5
text(0,n:1,gene,adj=0,cex=text.cex)
text(1.5+0.2,n:1,pVal,adj=1,cex=text.cex);text(1.5+0.2,n+1,'pvalue',cex=text.cex,font=2,adj=1)
text(3,n:1,Hazard.ratio,adj=1,cex=text.cex);text(3,n+1,'Hazard ratio',cex=text.cex,font=2,adj=1,)
highlim <- max(as.numeric(hrHigh))+0.5
par(mar=c(4,1,2,1),mgp=c(2,0.5,0))
xlim = c(max(c(0,min(as.numeric(hrLow))))-2,highlim)
plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,ylab="",xaxs="i",xlab="Hazard ratio",cex.lab=2)
arrows(as.numeric(hrLow),n:1,as.numeric(hrHigh),n:1,angle=90,code=3,length=0.05,col="darkblue",lwd=2.5)
abline(v=1,col="black",lty=2,lwd=2)

boxcolor = ifelse(as.numeric(hr) > 1, '#EF8879', '#CFEAFF')

points(as.numeric(hr), n:1, pch = 15, col = boxcolor, cex=1.3)
axis(1, lwd = 1.5,cex.axis=text.cex,cex.lab=1.5)
dev.off()




# ##多因素
# multi_rt = uniSigExp[,-1]
# multiCox <- coxph(Surv(futime, fustat) ~ ., data = multi_rt)
# multiCox = step(multiCox,direction = "both")
# 
# multiCoxSum = summary(multiCox)
# 
# multioutTab=data.frame()
# multioutTab=cbind(
#   coef=multiCoxSum$coefficients[,"coef"],
#   HR=multiCoxSum$conf.int[,"exp(coef)"],
#   HR.95L=multiCoxSum$conf.int[,"lower .95"],
#   HR.95H=multiCoxSum$conf.int[,"upper .95"],
#   pvalue=multiCoxSum$coefficients[,"Pr(>|z|)"])
# multioutTab = as.data.frame(cbind(id=row.names(multioutTab),multioutTab))
# 
# #输出多因素显著的结果
# mutilTab = multioutTab[as.numeric(as.vector(multioutTab$pvalue)) < pFilter,]
# mutilGenes=c("futime","fustat")
# mutilGenes=c(mutilGenes,as.vector(mutilTab[,1]))
# multiExp <- multi_rt[,mutilGenes]
# 
# write.csv(mutilTab,file = "06_multiCox_Result.csv")
# write.csv(multiExp,file = "07_multiCox_expr.csv") 
# 
# 
# ##
# multiCox_Result <- read.csv("06_multiCox_Result.csv",header = T,row.names = 1,check.names = F)
# multiCox_Result <- multiCox_Result[,-1]
# str(multiCox_Result)
# p.value <- signif(multiCox_Result[,5], digits=2)
# Coefficient<-signif(multiCox_Result[,1], digits=2)
# HR <-signif(multiCox_Result[,2], digits=2);#exp(beta)
# HR.confint.lower <- signif(multiCox_Result[,3], digits=2)
# HR.confint.upper <- signif(multiCox_Result[,4], digits=2)
# HR.combine <- paste0(HR, " (",
#                      HR.confint.lower, "-", HR.confint.upper, ")")
# 
# rescox.temp.1<-cbind(HR, HR.confint.lower,HR.confint.upper,HR.combine,p.value)
# names(rescox.temp.1)<-c("HR", "HR.confint.lower", "HR.confint.upper",'HR.combine',
#                         "p.value")
# rownames(rescox.temp.1) <- rownames(multiCox_Result)
# write.csv(rescox.temp.1,file = "08_multiCox_plotdata.csv")
# 
# #
# multiOut_sig.plot.multivar <- rescox.temp.1
# gene <- rownames(multiOut_sig.plot.multivar)
# hr <- multiOut_sig.plot.multivar[,1]
# hrLow <- multiOut_sig.plot.multivar[,2]
# hrHigh <- multiOut_sig.plot.multivar[,3]
# Hazard.ratio <- multiOut_sig.plot.multivar[,4]
# pVal <- multiOut_sig.plot.multivar[,5]
# 
# 
# pdf("09_multiCox_sig.plot.pdf",height = 4,width = 8)
# n <- nrow(multiOut_sig.plot.multivar)
# nRow <- n+1
# ylim <- c(1,nRow)
# layout(matrix(c(1,2),nc=2),width=c(3,2.5))
# xlim = c(0,3)
# par(mar=c(4,2.5,2,1))
# layout(matrix(c(1,1,1,2,2,2), 1, 6, byrow = TRUE))
# plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,xlab="",ylab="")
# text.cex=1.3
# text(0,n:1,gene,adj=0,cex=text.cex)
# text(1.5+0.2,n:1,pVal,adj=1,cex=text.cex);text(1.5+0.2,n+1,'pvalue',cex=text.cex,font=2,adj=1)
# text(3,n:1,Hazard.ratio,adj=1,cex=text.cex);text(3,n+1,'Hazard ratio',cex=text.cex,font=2,adj=1,)
# highlim <- max(as.numeric(hrHigh))+0.1
# par(mar=c(4,1,2,1),mgp=c(2,0.5,0))
# xlim = c(max(c(0,min(as.numeric(hrLow))))-0.4,highlim)
# plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,ylab="",xaxs="i",xlab="Hazard ratio",cex.lab=2)
# arrows(as.numeric(hrLow),n:1,as.numeric(hrHigh),n:1,angle=90,code=3,length=0.05,col="darkblue",lwd=2.5)
# abline(v=1,col="black",lty=2,lwd=2)
# boxcolor = ifelse(as.numeric(hr) > 1, 'red', 'green')
# points(as.numeric(hr), n:1, pch = 15, col = boxcolor, cex=1.3)
# axis(1, lwd = 1.5,cex.axis=text.cex,cex.lab=1.5)
# dev.off()

##nomogramph
library(survival)
library(regplot)
library(rms)

nomogram.data <- read.csv("06_gene_data.csv",row.names = 1,header = T,check.names = F)
colnames(nomogram.data)
fit.cox <- coxph(formula = Surv(futime,fustat) ~TINAG+EPHB2+FCN3, data = nomogram.data)

regplot(fit.cox,
        observation = nomogram.data[75,],
        points = TRUE, #If FALSE the regression scores of each βx contribution are shown. Otherwise contributions are represented by a 0-100 "points" scale.
        plots = c("density", #可选"no plot" "density" "boxes" "ecdf" "bars" "boxplot" "violin" "bean" "spikes"
                  "boxes"), #可选"no plot" "boxes" "bars" "spikes"
        failtime = c(365,730,1095), #预测3年和5年的死亡风险，此处单位是day
        subticks = TRUE,title = "Nomogram",
        # clickable=TRUE, #可以用鼠标点击
        prfail = TRUE, #cox回归中需要TRUE
        showP = T, #是否展示统计学差异
        droplines = F,#观测2示例计分是否画线
        rank="range", #rank="range" is by the range of the βx's, and rank="sd" is by the standard deviation of the βx's. 
        interval="confidence") #展示观测的可信区间

dev.off()

##
pbc= nomogram.data
dd <- datadist(pbc)
options(datadist="dd")
options(na.action="na.delete")

f1<- cph(formula = Surv(futime,fustat) ~ TINAG+EPHB2+FCN3,data=pbc,
         x=T,y=T,surv = T,na.action=na.delete,time.inc = 365) 
cal1 <- calibrate(f1, cmethod="KM", method="boot",u=365,m=120,B=100) 

f2<- cph(formula = Surv(futime,fustat) ~ TINAG+EPHB2+FCN3,data=pbc,
         x=T,y=T,surv = T,na.action=na.delete,time.inc = 365*2) 
cal2 <- calibrate(f2, cmethod="KM", method="boot",u=365*2,m=120,B=100) 


f3 <- cph(formula = Surv(futime,fustat) ~ TINAG+EPHB2+FCN3,data=pbc,
          x=T,y=T,surv = T,na.action=na.delete,time.inc = 1095) 
cal3 <- calibrate(f3, cmethod="KM", method="boot",u=1095,m=120,B=100)


# f5 <- cph(formula = Surv(futime,fustat) ~ TINAG+EPHB2+FCN3,data=pbc,
#           x=T,y=T,surv = T,na.action=na.delete,time.inc = 1825) 
# cal5 <- calibrate(f5, cmethod="KM", method="boot",u=1825,m=120,B=100)


##计算斜率
library(stringr)
caldat <- data.frame(summary(cal1))
cal1rate <- lm(str_sub(caldat[caldat$Var2 == " KM.corrected","Freq"], -8, -1) ~ str_sub(caldat[caldat$Var2 == "mean.predicted","Freq"], -8, -1))[["coefficients"]][["(Intercept)"]]
caldat <- data.frame(summary(cal2))
cal2rate <- lm(str_sub(caldat[caldat$Var2 == " KM.corrected","Freq"], -8, -1) ~ str_sub(caldat[caldat$Var2 == "mean.predicted","Freq"], -8, -1))[["coefficients"]][["(Intercept)"]]
caldat <- data.frame(summary(cal3))
cal3rate <- lm(str_sub(caldat[caldat$Var2 == " KM.corrected","Freq"], -8, -3)[1:6] ~ str_sub(caldat[caldat$Var2 == "mean.predicted","Freq"], -8, -3)[1:6])[["coefficients"]][["(Intercept)"]]
# caldat <- data.frame(summary(cal5))
# cal5rate <- lm( str_sub(caldat[caldat$Var2 == " KM.corrected","Freq"], -8, -3)[1:6] ~ str_sub(caldat[caldat$Var2 == "mean.predicted","Freq"], -10, -3)[1:6])[["coefficients"]][["(Intercept)"]]

cal1rate
cal2rate
cal3rate

rate <- data.frame(cal1rate = cal1rate,
                   cal2rate = cal2rate,
                   cal3rate = cal3rate)
write.csv(rate, file = paste0("08_calibration_rate.csv"))


##"#E64B35", "#4DBBD5" ,"#fed976",
pdf("09_calibration.pdf",width = 8,height = 8)

plot(cal1,lwd = 4,lty = 0,errbar.col = c("#E64B35"),
     #bty = "l", #只画左边和下边框
     xlim = c(0,1),ylim= c(0,1),
     xlab = "Nomogram-prediced OS (%)",ylab = "Observed OS (%)",
     col = c("#E64B35"),
     cex.lab=1.2,cex.axis=1, cex.main=1, cex.sub=0.5)
lines(cal1[,c('mean.predicted',"KM")],
      type = 'b', lwd = 1, col = c("#E64B35"), pch = 10)
mtext("")


plot(cal3,lwd = 4,lty = 0,errbar.col = c("#4DBBD5"),
     xlim = c(0,1),ylim= c(0,1),col = c("#4DBBD5"),add = T)
lines(cal3[,c('mean.predicted',"KM")],
      type = 'b', lwd = 1, col = c("#4DBBD5"), pch = 16)

plot(cal2,lwd = 4,lty = 0,errbar.col = c("#fed976"),
     xlim = c(0,1),ylim= c(0,1),col = c("#fed976"),add = T)
lines(cal2[,c('mean.predicted',"KM")],
      type = 'b', lwd = 1, col = c("#fed976"), pch = 16)

legend("bottomright", #图例的位置
       legend = c("1-year","2-year","3-year"), #图例文字
       col =c("#E64B35","#4DBBD5",'#fed976'), #图例线的颜色，与文字对应
       lwd = 2,#图例中线的粗细
       cex = 1.2,#图例字体大小
       bty = "")#不显示图例边框
dev.off()

##roc
library(cmprsk)
library(pROC)
source('E:/note/stdca.R')


Srv = Surv(pbc$futime, pbc$fustat)

#下面每两行计算1种cox模型的系数，后面将画图对比

coxmod1 = coxph(Srv ~ TINAG+EPHB2+FCN3, data=pbc)
pbc$Nomogram = c(1 - (summary(survfit(coxmod1,newdata=pbc), times=365*1)$surv))

coxmod2 = coxph(Srv ~ TINAG, data=pbc)
pbc$TINAG = c(1 - (summary(survfit(coxmod2, newdata=pbc), times=365*1)$surv))

coxmod3 = coxph(Srv ~ EPHB2, data=pbc)
pbc$EPHB2 = c(1 - (summary(survfit(coxmod3,newdata=pbc), times=365*1)$surv))

coxmod3 = coxph(Srv ~ FCN3, data=pbc)
pbc$FCN3 = c(1 - (summary(survfit(coxmod3,newdata=pbc), times=365*1)$surv))



###Nomogram-roc

cox.data.plot = pbc
train <- c()

for(i in c(1)){
  roc_test <- survivalROC(Stime = cox.data.plot$futime,
                          status = cox.data.plot$fustat,
                          marker = cox.data.plot$Nomogram,
                          predict.time = 365*i,method = 'KM')
  # predict.time = 365*i,span = 0.25*NROW(cox.data.plot)^(-0.20))#先明确时间为天数还是月数
  train <- c(train,roc_test$AUC)
  
  pdf(file="12_Nomogram-ROC.pdf",height = 6,width = 6)
  
  plot(roc_test$FP, roc_test$TP, type="l", xlim=c(0,1), ylim=c(0,1),col='OrangeRed',
       xlab="False positive rate", ylab="True positive rate",
       main="Nomogram ROC curve",
       lwd = 3, cex.main=1.3, cex.lab=1.2, cex.axis=1.2, font=1.2)
  abline(0,1)
  aucText=c()
  # rocCol <- c("#E64B35", "#4DBBD5" ,"#fed976", "#F39B7F","#00A087","#3C5488","#91D1C2")
  rocCol <- c('OrangeRed','DarkTurquoise','Gold','Green','LightSlateBlue')
  aucText=c(aucText,paste0("1 year"," (AUC=",sprintf("%.3f",roc_test$AUC),")"))
  j =0
  for (i in c(2,3)){
    roc1=survivalROC(Stime=cox.data.plot$futime, status=cox.data.plot$fustat,
                     marker = cox.data.plot$Nomogram,
                     predict.time = 365*i,method = 'KM')
    # predict.time =365*i,span = 0.25*NROW(cox.data.plot)^(-0.20))
    j=j+1
    aucText=c(aucText,paste0(i," years"," (AUC=",sprintf("%.3f",roc1$AUC),")"))
    lines(roc1$FP, roc1$TP, type="l", xlim=c(0,1), ylim=c(0,1),col=rocCol[j+1],lwd = 3)
  }
  legend("bottomright", aucText,lwd=3,bty="n",col=rocCol,cex = 1)
  abline(0,1,lty = 2)
  dev.off()
}  















###GSEA----
setwd("E:/YQNC-10602-1/07_gsea")
rm(list = ls())
library(DESeq2)
library(data.table)
library(tidyverse)

expr <- fread("E:/YQNC-10602-1/00_rawdata/tcga_xena/CRC_count.csv") %>% as.data.frame()
rownames(expr) <- expr[,1]
expr <- expr[,-1]
expr <- t(expr)
Group <- read.csv("E:/YQNC-10602-1/05_model/15_risk.train.group.csv",header = T,row.names = 1,check.names = F)
Group <- data.frame(row.names = rownames(Group),group=Group$group)
data <- t(expr[rownames(Group),])
table(Group$group)
##
condition <- factor(c(rep("low",271),rep("high",138)), levels = c("low","high"))

colData <- data.frame(row.names=colnames(data), condition)
dds <- DESeqDataSetFromMatrix(round(data), colData, design= ~ condition)
dds <- DESeq(dds)

res = results(dds, contrast=c("condition", "low", "high"))
res = res[order(res$padj),]
summary(res)
head(res)
write.csv(res,file="risk_DESeq2_results.csv")

##GSEA
library(corrplot)
library(org.Hs.eg.db)
library(clusterProfiler)
library(enrichplot)
library("psych")
library(RColorBrewer)
library(GseaVis)
library(msigdbr)
#install.packages("ggplot2")
library(ggplot2)

DEGs <- read.csv("risk_DESeq2_results.csv",row.names = 1,check.names = F)

DEGs <- DEGs[order(DEGs$log2FoldChange,decreasing = T),]
entrezIDs <- mget(rownames(DEGs), org.Hs.egSYMBOL2EG, ifnotfound=NA)    
entrezIDs <- as.character(entrezIDs)

out=cbind(DEGs,entrezID=entrezIDs)
out = out[,c(2,7)]
out <- cbind(symbol = rownames(out),out)
write.csv(out,file="risk_id.csv",quote=F,row.names = F)  

GSEA_data <- read.csv("risk_id.csv",header = T)
GSEA_data <- na.omit(GSEA_data)
gene <- GSEA_data$log2FoldChange
names(gene) <- GSEA_data$entrezID
gene = sort(gene, decreasing = TRUE)
kegg_gmt <- read.gmt("01_c2.cp.kegg.v7.5.1.entrez.gmt")

gsea <- GSEA(gene,
             TERM2GENE = kegg_gmt) 
gsea <- setReadable(gsea, 'org.Hs.eg.db', 'ENTREZID')
head(gsea)[1:10]
write.csv(as.data.frame(gsea),file = "gsea_kegg_result.csv",quote = F)



pdf('gsea_result.pdf',width=12,height=8,onefile=FALSE,family = "Times")
g1 <- as.data.frame(gsea)
num2=10
col_gsea1<-pal_simpsons()(16)
p <- gseaplot2(gsea,geneSetID = rownames(g1)[1:num2],
               title = "",#标题
               color = col_gsea1[1:num2],#颜色
               base_size = 14,#基础大小
               rel_heights = c(1, 0.2, 0.4),#小图相对高度
               subplots = 1:3,#展示小图
               pvalue_table = FALSE,#p值表格
               ES_geom = "line"#line or dot
)
p[[1]] <- p[[1]]+theme(legend.position = "right",legend.direction = "vertical")
p
dev.off()





##drug sensitivity----
setwd("E:/YQNC-10602-1/08_drug sensitivity")
library(pRRophetic)  
####https://www.jianshu.com/p/404802218668
trace(calcPhenotype,edit = T)
trace(summarizeGenesByMean,edit = T)

library(data.table)
library(gtools)
library(reshape2)
library(ggpubr)
library(cowplot)
rm(list=ls())

##load data
expr <- fread("E:/YQNC-10602-1/01_DEG/mRNA_exprset_vst.csv",stringsAsFactors = F,check.names = F) %>% as.data.frame()
rownames(expr) <- expr[,1]
expr <- expr[,-1]
Group <- read.csv("E:/YQNC-10602-1/05_model/15_risk.train.group.csv",header = T,row.names = 1,check.names = F)
table(Group$group)
dat <- expr[,row.names(Group)]
GCP.drug <- read.table("E:/note/drug.txt")
GCP.drug <- GCP.drug$V1

jco <- c("#EABF00", "#2874C5", "red")
GCPinfo <- GCP.IC50 <- GCP.expr <- cvOut <- predictedPtype <- predictedBoxdat <- list() # 初始化列表
plotp <- list()

for (drug in GCP.drug) {
  set.seed(1248103) # 因为预测过程默认10-fold CV，所以设置种子以便结果可重复
  cat(drug," starts!\n") # 提示当前药物已开始分析
  
  # 预测IC50值，采用默认参数，详细可参考??pRRopheticPredict参数列表
  predictedPtype[[drug]] <- pRRopheticPredict(testMatrix = as.matrix(dat[,rownames(Group)]),
                                              drug = drug,
                                              tissueType = "allSolidTumors",
                                              selection = 1) # 1表示若有重复基因取均值处理
  
  if(!all(names(predictedPtype[[drug]])==rownames(Group))) {stop("Name mismatched!\n")} # 若名字不匹配则报错退出
  
  predictedBoxdat[[drug]] <- data.frame("est.ic50"=predictedPtype[[drug]],
                                        "group"=ifelse(Group$group == "low","Low","High"), #根据我们的分组文件进行修改，high=High_risk_group，low=Low_risk_group
                                        row.names = names(predictedPtype[[drug]])) 
  predictedBoxdat[[drug]]$group <- factor(predictedBoxdat[[drug]]$group,levels = c("Low","High"),ordered = T) # 把类改成因子变量
  
  # 绘图
  p <- ggplot(data = predictedBoxdat[[drug]], aes(x=group, y=est.ic50))
  p <- p + geom_boxplot(aes(fill = group)) + 
    scale_fill_manual(values = jco[1:length(unique(Group$group))]) + #自定义box的配色
    theme(legend.position="none") + # 倾斜字体
    theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 12),plot.title = element_text(size = 12, hjust = 0.5)) + 
    xlab("") + ylab("Estimated IC50") + 
    ggtitle(drug) # 补上title
  
  plotp[[drug]] <- p # 保存在列表里供合并图片用
  cat(drug," has been finished!\n") # 提示当前药物已分析结束
}

#导出数据
drugIC50 <- data.frame()
a <- predictedBoxdat[["A.443654"]]
drugIC50 <- a
for (drug in GCP.drug) {
  a <- predictedBoxdat[[drug]]
  drugIC50 <- cbind(drugIC50,a$est.ic50)
}
drugIC50 <- drugIC50[,-1]
colnames(drugIC50)[2:length(drugIC50)] <- GCP.drug
write.csv(drugIC50,"drugIC50.csv")



for (drug in GCP.drug) {
  p <- ggplot(data = predictedBoxdat[[drug]], aes(x=group, y=est.ic50))
  p <- p + geom_boxplot(aes(fill = group)) + 
    scale_fill_manual(values = jco[1:length(unique(Group$group))]) + #自定义box的配色
    theme(legend.position="none") + # 倾斜字体
    theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 12),plot.title = element_text(size = 12, hjust = 0.5)) + 
    xlab("") + ylab("Estimated IC50") + 
    theme_bw()+
    stat_compare_means(label = "p.signif", method = "wilcox.test",label.x = 1.5)
  ggtitle(drug) 
  pdf(file=paste0("E:/YQNC-10602-1/08_drug sensitivity/boxplot/",drug,"_boxplot.pdf"),width = 6,height = 6)
  print(p)
  dev.off()
}



##检验组间差异
p <- vector()
for (drug in GCP.drug) {
  tmp <- wilcox.test(as.numeric(predictedBoxdat[[drug]][which(predictedBoxdat[[drug]]$group %in% "High"),"est.ic50"]),
                     as.numeric(predictedBoxdat[[drug]][which(predictedBoxdat[[drug]]$group %in% "Low"),"est.ic50"]))$p.value
  p <- append(p,tmp) # 两组样本秩和检验p值
}
names(p) <- GCP.drug
print(p)
write.csv(p,"output_pvalue.csv")


##药物敏感性与风险评分
risk <- as.data.frame(Group[,6],row.names = rownames(Group))
colnames(risk) <- "riskScore"
p <- read.csv("output_pvalue.csv",header = T,row.names = 1,check.names = F)
p1 <- subset(rownames(p),p$x < 0.01)
drugIC50 <- read.csv("drugIC50.csv",header = T,row.names = 1,check.names = F)
drugIC <- drugIC50[,-1]
drugIC <- drugIC[,p1]

library(psych)
dd <- corr.test(risk,drugIC,use="complete",method = 'spearman')

dr <- dd$r
dp <- dd$p

write.csv(dr,file = "risk_drugIC_cor.csv")
write.csv(dp,file = "risk_drugIC_p.csv")

cor <- t(dr) %>% as.data.frame()
colnames(cor) <- "correlation"
p <- t(dp) %>% as.data.frame()
colnames(p) <- "pvalue"
dat = cbind(cor,p$pvalue)
colnames(dat)[2] <- "pvalue"
dat$Drug <- rownames(dat)

# 对相关系数和p值转换为分类变量
dat$cor1 <- cut(abs(dat$correlation),# 绝对值
                breaks = c(0, 0.3, 0.5, 0.7, 0.9, 1),
                labels = c("< 0.3","0.3 - 0.5","0.5 - 0.7","0.7 - 0.9","> 0.9"),
                right=FALSE) # right=FALSE表示表示区间为左闭右开
dat$pvalue1 <- cut(dat$pvalue,
                   breaks = c(0, 0.001, 0.01, 0.05, 1),
                   labels = c("< 0.001","< 0.01","< 0.05","> 0.05"),
                   right=FALSE) 
# 排序
dat = dat[order(dat$correlation),]
#dat <- subset(dat,abs(dat$correlation) >0.3)
pdf(paste0("correlation.pdf"),height = 16,width = 8)
p = ggplot(dat, aes(x = correlation, y = Drug, color = pvalue1)) +
  scale_color_manual(name="pvalue",
                     values = c("#E69F00", "#56B4E9", "#009E73", "gray"))+
  geom_segment(aes(x = 0, y = Drug, xend = correlation, yend = Drug),size = 1) +
  geom_point(aes(size = cor1))+
  theme_bw()+
  labs(size = "Cor")+
  #ggtitle(i)+
  theme(plot.title = element_text(hjust = 0.5))
print(p)
dev.off()




##Immune infiltration----
setwd("E:/YQNC-10602-1/11_Immune infiltration")
rm(list = ls())
library(IOBR)
##load data
expr <- fread("E:/YQNC-10602-1/01_DEG/mRNA_exprset_vst.csv",stringsAsFactors = F,check.names = F) %>% as.data.frame()
rownames(expr) <- expr[,1]
expr <- expr[,-1]
Group <- read.csv("E:/YQNC-10602-1/05_model/15_risk.train.group.csv",header = T,row.names = 1,check.names = F)
table(Group$group)
dat1 <- expr[,row.names(Group)]

# MCPcounter
im_mcpcounter <- deconvo_tme(eset = dat1,
                             method = "mcpcounter"
)

# quanTIseq
im_quantiseq <- deconvo_tme(eset = dat1,
                            method = "quantiseq",
                            scale_mrna = T
)

# EPIC
im_epic <- deconvo_tme(eset = dat1,
                       method = "epic",
                       arrays = F
)
write.csv(im_mcpcounter,"im_mcpcounter.csv",row.names = F)
write.csv(im_quantiseq,"im_quantiseq.csv",row.names = F)
write.csv(im_epic,"im_epic.csv",row.names = F)

##heatmap
library(pheatmap)
mcpcounter <- t(im_mcpcounter[,-1])
colnames(mcpcounter) <- im_mcpcounter$ID
str(mcpcounter)
pdf(file="im_mcpcounter_pheatmap.pdf",width=10,height=8,onefile=FALSE)
annotation_col=data.frame(Group=rep(c("low(n=271)","high(n=138)"),c(271,138)))
annColors <- list(Group = c("low(n=271)" = "#DC0000FF","high(n=138)" ="#00A087FF"))
rownames(annotation_col)=colnames(mcpcounter)
pheatmap(as.matrix(mcpcounter),
         annotation_col = annotation_col,
         annotation_colors = annColors,
         color = colorRampPalette(c("navy", "white", "firebrick3"))(1000),
         cluster_rows=TRUE,
         show_rownames=TRUE,
         fontsize_row=10,
         show_colnames=FALSE,
         scale="row",
         cluster_cols=FALSE,
         main="MCPcounter",
         name = "immune score")
dev.off()


##
quantiseq <- t(im_quantiseq[,-1]) %>% as.data.frame()
colnames(quantiseq) <- im_quantiseq$ID
str(quantiseq)
pdf(file="im_quantiseq_pheatmap.pdf",width=10,height=8,onefile=FALSE)
annotation_col=data.frame(Group=rep(c("low(n=271)","high(n=138)"),c(271,138)))
annColors <- list(Group = c("low(n=271)" = "#DC0000FF","high(n=138)" ="#00A087FF"))
rownames(annotation_col)=colnames(quantiseq)
pheatmap(as.matrix(quantiseq),
         annotation_col = annotation_col,
         annotation_colors = annColors,
         color = colorRampPalette(c("navy", "white", "firebrick3"))(1000),
         cluster_rows=FALSE,
         show_rownames=TRUE,
         fontsize_row=10,
         show_colnames=FALSE,
         scale="row",
         cluster_cols=FALSE,
         main="quanTIseq",
         name = "immune score")
dev.off()


# EPIC
epic <- t(im_epic[,-1])
colnames(epic) <- im_epic$ID
str(epic)
pdf(file="im_epic_pheatmap.pdf",width=10,height=8,onefile=FALSE)
annotation_col=data.frame(Group=rep(c("low(n=271)","high(n=138)"),c(271,138)))
annColors <- list(Group = c("low(n=271)" = "#DC0000FF","high(n=138)" ="#00A087FF"))
rownames(annotation_col)=colnames(epic)
pheatmap(as.matrix(epic),
         annotation_col = annotation_col,
         annotation_colors = annColors,
         color = colorRampPalette(c("navy", "white", "firebrick3"))(1000),
         cluster_rows=TRUE,
         show_rownames=TRUE,
         fontsize_row=10,
         show_colnames=FALSE,
         scale="row",
         cluster_cols=FALSE,
         main="EPIC",
         name = "immune score")
dev.off()


##boxplot
library(ggpubr)
library(ggplot2)

# MCPcounter
result1 = as.data.frame(t(mcpcounter))
result1 <- merge(Group,result1,by="row.names")
row.names(result1) <- result1[,1]
re1 = result1[,-c(1:7)]
re2 = re1[,-1]       
mypalette <- colorRampPalette(brewer.pal(8,"Set1"))
dat_cell <- re2 %>% as.data.frame() %>%rownames_to_column("Sample") %>%gather(key = Cell_type,value = Proportion,-Sample)
dat_group = gather(re1,Cell_type,Proportion,-group )
dat = cbind(dat_cell,dat_group$group)
colnames(dat)[4] <- "group"

e1 <- ggplot(data = dat, aes(x = Cell_type, y = Proportion,fill = group))+
  geom_violin(position = position_dodge(width = 1),scale = "width",lwd=0.8,alpha=0.85)+
  geom_boxplot(position = position_dodge(1),width=.4,lwd=0.8,alpha=1)+
  #, outlier.shape = NA,outlier.shape = 21)+
  geom_point(aes(col=group),shape=16,size=2,alpha=0.6,
             position = position_jitterdodge(jitter.width = 0.8,
                                             jitter.height = 0,
                                             dodge.width = 1)) +
  stat_summary(fun = "mean",geom = "point",shape = 16, 
               size = 2, color = "white",position =position_dodge(1)) +
  scale_fill_manual(values = c("#849871","#ddc5b2"))+
  scale_color_manual(values = c("#849871","#ddc5b2"))+
  theme_bw()+
  stat_compare_means(#comparisons = list( c("NR","R")),
    method = "wilcox.test", size=5,
    aes( label = paste0("p : ", after_stat(p.signif)),)
  )+
  facet_wrap(.~Cell_type,scales = "free",nrow = 2)+
  theme(strip.text.x = element_text(size=9,color="black"))+labs(x="",y="")+
  scale_y_continuous(expand = expansion(mult = c(0,0.1)))+
  ggtitle("MCPcounter")+theme(plot.title = element_text(hjust = 0.5))
e1
ggsave('im_mcpcounter_boxplot.pdf', plot = e1,width=16,height = 10)


# quanTIseq
result1 = as.data.frame(t(quantiseq))
result1 <- merge(Group,result1,by="row.names")
row.names(result1) <- result1[,1]
re1 = result1[,-c(1:7)]
re2 = re1[,-1]       
mypalette <- colorRampPalette(brewer.pal(8,"Set1"))
dat_cell <- re2 %>% as.data.frame() %>%rownames_to_column("Sample") %>%gather(key = Cell_type,value = Proportion,-Sample)
dat_group = gather(re1,Cell_type,Proportion,-group )
dat = cbind(dat_cell,dat_group$group)
colnames(dat)[4] <- "group"

e1 <- ggplot(data = dat, aes(x = Cell_type, y = Proportion,fill = group))+
  geom_violin(position = position_dodge(width = 1),scale = "width",lwd=0.8,alpha=0.85)+
  geom_boxplot(position = position_dodge(1),width=.4,lwd=0.8,alpha=1)+
  #, outlier.shape = NA,outlier.shape = 21)+
  geom_point(aes(col=group),shape=16,size=2,alpha=0.6,
             position = position_jitterdodge(jitter.width = 0.8,
                                             jitter.height = 0,
                                             dodge.width = 1)) +
  stat_summary(fun = "mean",geom = "point",shape = 16, 
               size = 2, color = "white",position =position_dodge(1)) +
  scale_fill_manual(values = c("#849871","#ddc5b2"))+
  scale_color_manual(values = c("#849871","#ddc5b2"))+
  theme_bw()+
  stat_compare_means(#comparisons = list( c("NR","R")),
    method = "wilcox.test", size=5,
    aes( label = paste0("p : ", after_stat(p.signif)),)
  )+
  facet_wrap(.~Cell_type,scales = "free",nrow = 2)+
  theme(strip.text.x = element_text(size=9,color="black"))+labs(x="",y="")+
  scale_y_continuous(expand = expansion(mult = c(0,0.1)))+
  ggtitle("quanTIseq")+theme(plot.title = element_text(hjust = 0.5))
e1
ggsave('im_quantiseq_boxplot.pdf', plot = e1,width=16,height = 10)


# EPIC
result1 = as.data.frame(t(epic))
result1 <- merge(Group,result1,by="row.names")
row.names(result1) <- result1[,1]
re1 = result1[,-c(1:7)]
re2 = re1[,-1]       
mypalette <- colorRampPalette(brewer.pal(8,"Set1"))
dat_cell <- re2 %>% as.data.frame() %>%rownames_to_column("Sample") %>%gather(key = Cell_type,value = Proportion,-Sample)
dat_group = gather(re1,Cell_type,Proportion,-group )
dat = cbind(dat_cell,dat_group$group)
colnames(dat)[4] <- "group"

e1 <- ggplot(data = dat, aes(x = Cell_type, y = Proportion,fill = group))+
  geom_violin(position = position_dodge(width = 1),scale = "width",lwd=0.8,alpha=0.85)+
  geom_boxplot(position = position_dodge(1),width=.4,lwd=0.8,alpha=1)+
  #, outlier.shape = NA,outlier.shape = 21)+
  geom_point(aes(col=group),shape=16,size=2,alpha=0.6,
             position = position_jitterdodge(jitter.width = 0.8,
                                             jitter.height = 0,
                                             dodge.width = 1)) +
  stat_summary(fun = "mean",geom = "point",shape = 16, 
               size = 2, color = "white",position =position_dodge(1)) +
  scale_fill_manual(values = c("#849871","#ddc5b2"))+
  scale_color_manual(values = c("#849871","#ddc5b2"))+
  theme_bw()+
  stat_compare_means(#comparisons = list( c("NR","R")),
    method = "wilcox.test", size=5,
    aes( label = paste0("p : ", after_stat(p.signif)),)
  )+
  facet_wrap(.~Cell_type,scales = "free",nrow = 2)+
  theme(strip.text.x = element_text(size=9,color="black"))+labs(x="",y="")+
  scale_y_continuous(expand = expansion(mult = c(0,0.1)))+
  ggtitle("EPIC")+theme(plot.title = element_text(hjust = 0.5))
e1
ggsave('im_epic_boxplot.pdf', plot = e1,width=16,height = 10)

##cor between riskscore and differential immune cells
de_mcpcounter <- rownames(mcpcounter)
de_quantiseq <- c("B_cells_quantiseq","Macrophages_M1_quantiseq","NK_cells_quantiseq",
                  "Other_quantiseq","T_cells_CD4_quantiseq","T_cells_CD8_quantiseq","Tregs_quantiseq")
de_epic <- c("Bcells_EPIC","CAFs_EPIC","CD4_Tcells_EPIC","CD8_Tcells_EPIC","Endothelial_EPIC","Macrophages_EPIC","otherCells_EPIC")

de_mcpcounter <- mcpcounter[de_mcpcounter,]
de_quantiseq <- quantiseq[de_quantiseq,]
de_epic <- epic[de_epic,]
de_cell <- rbind(de_mcpcounter,de_quantiseq,de_epic)

risk <- as.data.frame(Group[,6],row.names = rownames(Group))
colnames(risk) <- "riskScore"


library(psych)
dd <- corr.test(risk,t(de_cell),use="complete",method = 'spearman')

dr <- dd$r
dp <- dd$p

write.csv(dr,file = "risk_cell_cor.csv")
write.csv(dp,file = "risk_cell_p.csv")

##
cor <- dr %>% as.data.frame() %>%rownames_to_column("riskScore") %>%gather(key = Cell_type,value = cor,-riskScore)
p <- dp %>% as.data.frame() %>%rownames_to_column("riskScore") %>%gather(key = Cell_type,value = pvalue,-riskScore)
cor_p = cbind(cor,p$pvalue)
colnames(cor_p)[4] <- "pvalue"

pdf("Correlation.pdf",height = 6,width = 6)
ggplot(cor_p,aes(x=cor,y=Cell_type,color=-log10(pvalue))) +
  geom_point() + theme_bw() +
  scale_colour_gradient(low="green",high="red") + 
  labs(x="Correlation",y="Cell_type",
       colour=expression(-log[10]("pvalue")),size="Gene number") 
dev.off()

# 
# ##ssgsea
# setwd("E:/YQNC-10602-1/11_Immune infiltration/ssgsea")
# library(data.table)
# library(dplyr)
# library(RColorBrewer)
# library(tidyr)
# library(radiant.data)
# library(aplot)
# library(cowplot)
# library(pheatmap)
# library(ggpubr)
# library(ggplot2)
# library(GSEABase)
# library(GSVA) #ssGSEA scores
# rm(list = ls())
# 
# ##load data
# expr <- fread("E:/YQNC-10602-1/01_DEG/mRNA_exprset_vst.csv",stringsAsFactors = F,check.names = F) %>% as.data.frame()
# rownames(expr) <- expr[,1]
# expr <- t(expr[,-1])
# Group <- read.csv("E:/YQNC-10602-1/05_model/15_risk.train.group.csv",header = T,row.names = 1,check.names = F)
# expr1 <- merge(Group,expr,by="row.names")
# expr1 <- expr1[order(expr1$group),]
# rownames(expr1) <- expr1[,1]
# expr1 <-  expr1[,-c(1:8)]
# expr2 <- t(expr1)
# #bg cell
# gmtFile="mmc3.gmt"
# 
# 
# geneSet=getGmt(gmtFile,
#                geneIdType=SymbolIdentifier())
# ssgseaScore=gsva(as.matrix(expr2), geneSet, method='ssgsea', kcdf='Gaussian', abs.ranking=TRUE)
# 
# range(ssgseaScore)
# ssgseaOut <- as.data.frame(t(ssgseaScore))
# ssgseaOut <- merge(Group,ssgseaOut,by="row.names")
# rownames(ssgseaOut) <- ssgseaOut[,1]
# result1 <- ssgseaOut[,-c(1:7)]
# write.csv(result1,"ssgseaOut.csv")
# 
# ###
# re1 <- result1[order(result1[,1],decreasing = T),]
# table(re1$group)
# re2 <- re1[,-1]
# dat_cell <- re2 %>% as.data.frame() %>%rownames_to_column("Sample") %>%gather(key = Cell_type,value = Proportion,-Sample)
# dat_group = gather(re1,Cell_type,Proportion,-group )
# dat = cbind(dat_cell,dat_group$group)
# colnames(dat)[4] <- "group"
# 
# 
# ##heatmap
# ssgseaOut <- as.data.frame(t(re1))
# ssgseaOut <- ssgseaOut[-1,]
# str(ssgseaOut)
# ssgseaOut[1:ncol(ssgseaOut)] <- as.data.frame(lapply(ssgseaOut[1:ncol(ssgseaOut)],as.numeric))
# 
# 
# library(pheatmap)
# pdf(file="immunecell_pheatmap.pdf",width=10,height=8,onefile=FALSE)
# annotation_col=data.frame(Group=rep(c("low","high"),c(280,129)))
# annColors <- list(Group = c("high" = "#849871","low" ="#ddc5b2"))
# rownames(annotation_col)=colnames(ssgseaOut)
# pheatmap(as.matrix(ssgseaOut),
#          annotation_col = annotation_col,
#          annotation_colors = annColors,
#          color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
#          cluster_rows=TRUE,
#          show_rownames=TRUE,
#          fontsize_row=10,
#          show_colnames=FALSE,
#          scale="row",
#          cluster_cols=FALSE,
#          main="")
# dev.off()
# 
# ##difference of immune cell
# library(ggpubr)
# library(ggplot2)
# box=dat
# 
# e1 <- ggplot(data = box, aes(x = Cell_type, y = Proportion,fill = group))+
#   geom_violin(position = position_dodge(width = 1),scale = "width",lwd=0.8,alpha=0.85)+
#   geom_boxplot(position = position_dodge(1),width=.4,lwd=0.8,alpha=1)+
#   #, outlier.shape = NA,outlier.shape = 21)+
#   geom_point(aes(col=group),shape=16,size=2,alpha=0.6,
#              position = position_jitterdodge(jitter.width = 0.8,
#                                              jitter.height = 0,
#                                              dodge.width = 1)) +
#   stat_summary(fun = "mean",geom = "point",shape = 16, 
#                size = 2, color = "white",position =position_dodge(1)) +
#   scale_fill_manual(values =  c("#849871","#ddc5b2"))+
#   scale_color_manual(values = c("#849871","#ddc5b2"))+
#   theme_bw()+
#   stat_compare_means(#comparisons = list( c("NR","R")),
#     method = "wilcox.test", size=5,
#     aes( label = paste0("p : ", after_stat(p.signif)),)
#   )+
#   facet_wrap(.~Cell_type,scales = "free",nrow = 5)+
#   theme(strip.text.x = element_text(size=9,color="black"))+labs(x="",y="")+
#   scale_y_continuous(expand = expansion(mult = c(0,0.1)))
# e1
# ggsave('box_ImmuneGeme.pdf', plot = e1,width=16,height = 10)
# 
# 
# ##cor between riskscore and differential immune cells
# DEcell <- c("Activated CD4 T cell", "Activated CD8 T cell", "Activated dendritic cell", 
#             "Effector memeory CD4 T cell","Monocyte","Natural killer cell","Neutrophil",
#             "Plasmacytoid dendritic cell","Type 17 T helper cell")
# 
# de_cell <- ssgseaOut[DEcell,]
# 
# risk <- as.data.frame(Group[,6],row.names = rownames(Group))
# colnames(risk) <- "riskScore"
# 
# 
# library(psych)
# dd <- corr.test(risk,t(de_cell),use="complete",method = 'spearman')
# 
# dr <- dd$r
# dp <- dd$p
# 
# write.csv(dr,file = "risk_cell_cor.csv")
# write.csv(dp,file = "risk_cell_p.csv")
# 
# ##
# cor <- dr %>% as.data.frame() %>%rownames_to_column("riskScore") %>%gather(key = Cell_type,value = cor,-riskScore)
# p <- dp %>% as.data.frame() %>%rownames_to_column("riskScore") %>%gather(key = Cell_type,value = pvalue,-riskScore)
# cor_p = cbind(cor,p$pvalue)
# colnames(cor_p)[4] <- "pvalue"
# 
# pdf("Correlation.pdf",height = 6,width = 6)
# ggplot(cor_p,aes(x=cor,y=Cell_type,color=-log10(pvalue))) +
#   geom_point() + theme_bw() +
#   scale_colour_gradient(low="green",high="red") + 
#   labs(x="Correlation",y="Cell_type",
#        colour=expression(-log[10]("pvalue")),size="Gene number") 
# dev.off()
# 
# 
# 
# ##CIBERSORT
# setwd("E:/YQNC-10602-1/11_Immune infiltration/CIBERSORT")
# library(RColorBrewer)
# library(tidyr)
# # install.packages("radiant.data")
# library(radiant.data)
# library(aplot)
# library(cowplot)
# library(dplyr)
# # install.packages("e1071")
# library(e1071)
# rm(list = ls())
# source('Cibersort_source.R')
# 
# ##load data
# expr <- fread("E:/YQNC-10602-1/01_DEG/mRNA_exprset_vst.csv",stringsAsFactors = F,check.names = F) %>% as.data.frame()
# rownames(expr) <- expr[,1]
# expr <- t(expr[,-1])
# Group <- read.csv("E:/YQNC-10602-1/05_model/15_risk.train.group.csv",header = T,row.names = 1,check.names = F)
# expr1 <- merge(Group,expr,by="row.names")
# expr1 <- expr1[order(expr1$group),]
# rownames(expr1) <- expr1[,1]
# expr1 <-  expr1[,-c(1:8)]
# expr2 <- t(expr1)
# write.table(expr2,file = "expr.txt",sep = "\t")
# 
# result <- CIBERSORT('LM22.txt','expr.txt', perm = 100, QN = T) 
# 
# ##
# result <- read.table("CIBERSORT-Results.txt",sep = "\t",header = T,row.names = 1,check.names = F)
# result1 = as.data.frame(result)
# result1 <- merge(Group,result1,by="row.names")
# row.names(result1) <- result1[,1]
# result1 = result1[,-c(1:7)]
# re1 = subset(result1,result1$`P-value`<0.05)
# re1 = re1[,-(24:26)] 
# re1 <- re1[order(re1[,1],decreasing = T),]
# table(re1$group)
# re2 = re1[,-1]       
# mypalette <- colorRampPalette(brewer.pal(8,"Set1"))
# dat_cell <- re2 %>% as.data.frame() %>%rownames_to_column("Sample") %>%gather(key = Cell_type,value = Proportion,-Sample)
# dat_group = gather(re1,Cell_type,Proportion,-group )
# dat = cbind(dat_cell,dat_group$group)
# colnames(dat)[4] <- "group"
# 
# #duijitu
# p1 <- ggplot(dat,aes(Sample,Proportion,fill = Cell_type)) +
#   geom_bar(stat = "identity") +
#   labs(fill = "Cell Type",x = "",y = "Estiamted Proportion") +
#   theme_bw() +
#   theme(axis.text.x = element_blank(),
#         axis.ticks.x = element_blank(),
#         legend.position = "bottom") +
#   scale_y_continuous(expand = c(0.01,0)) +
#   scale_fill_manual(values = mypalette(28))
# p1
# #
# Var1 = re1$group 
# Var2=c(1:length(row.names(re1))) 
# annotation_col<- data.frame(Var1 = re1$group,
#                             Var2=c(1:length(row.names(re1))),
#                             value=1)
# p2 <- ggplot(dat, aes(Var2, Var1),size=0.5)+
#   geom_raster(aes(Var2,value,fill = Var1), data= annotation_col)+ 
#   labs(x = "", y = "")+
#   theme_void()+
#   theme(legend.position = "top", legend.title = element_blank())+
#   scale_x_discrete(name="")+
#   scale_fill_manual(labels=c("low(n=49)","high(n=30)"),
#                     values =c("#00A087FF","#DC0000FF"))+
#   theme(plot.margin = margin(0, 0, 0, 0, "cm"))
# p2
# pdf('histogram_ImmuneGeme.pdf',height = 6,width = 10)
# plot_grid(p2,p1,
#           rel_heights = c(0.08,1),
#           label_x=0,
#           label_y=1,
#           align = 'v',ncol = 1,greedy = F)
# dev.off()
# 
# 
# 
# ##
# library(ggpubr)
# library(ggplot2)
# box=dat
# 
# e1 <- ggplot(data = box, aes(x = Cell_type, y = Proportion,fill = group))+
#   geom_violin(position = position_dodge(width = 1),scale = "width",lwd=0.8,alpha=0.85)+
#   geom_boxplot(position = position_dodge(1),width=.4,lwd=0.8,alpha=1)+
#   #, outlier.shape = NA,outlier.shape = 21)+
#   geom_point(aes(col=group),shape=16,size=2,alpha=0.6,
#              position = position_jitterdodge(jitter.width = 0.8,
#                                              jitter.height = 0,
#                                              dodge.width = 1)) +
#   stat_summary(fun = "mean",geom = "point",shape = 16, 
#                size = 2, color = "white",position =position_dodge(1)) +
#   scale_fill_manual(values =  c("#849871","#ddc5b2"))+
#   scale_color_manual(values = c("#849871","#ddc5b2"))+
#   theme_bw()+
#   stat_compare_means(#comparisons = list( c("NR","R")),
#     method = "wilcox.test", size=5,
#     aes( label = paste0("p : ", after_stat(p.signif)),)
#   )+
#   facet_wrap(.~Cell_type,scales = "free",nrow = 5)+
#   theme(strip.text.x = element_text(size=9,color="black"))+labs(x="",y="")+
#   scale_y_continuous(expand = expansion(mult = c(0,0.1)))
# e1
# ggsave('box_ImmuneGeme.pdf', plot = e1,width=16,height = 10)
# 
# 
# ##cor between riskscore and differential immune cells
# DEcell <- c("Mast cells activated", "Mast cells resting")
# 
# de_cell <- re2[,DEcell]
# 
# group <- Group[rownames(de_cell),]
# risk <- as.data.frame(group[,6],row.names = rownames(de_cell))
# colnames(risk) <- "riskScore"
# 
# 
# library(psych)
# dd <- corr.test(risk,de_cell,use="complete",method = 'spearman')
# 
# dr <- dd$r
# dp <- dd$p
# 
# write.csv(dr,file = "risk_cell_cor.csv")
# write.csv(dp,file = "risk_cell_p.csv")
# 
# ##
# cor <- dr %>% as.data.frame() %>%rownames_to_column("riskScore") %>%gather(key = Cell_type,value = cor,-riskScore)
# p <- dp %>% as.data.frame() %>%rownames_to_column("riskScore") %>%gather(key = Cell_type,value = pvalue,-riskScore)
# cor_p = cbind(cor,p$pvalue)
# colnames(cor_p)[4] <- "pvalue"
# 
# pdf("Correlation.pdf",height = 6,width = 6)
# ggplot(cor_p,aes(x=cor,y=Cell_type,color=-log10(pvalue))) +
#   geom_point() + theme_bw() +
#   scale_colour_gradient(low="green",high="red") + 
#   labs(x="Correlation",y="Cell_type",
#        colour=expression(-log[10]("pvalue")),size="Gene number") 
# dev.off()







##Tumor Immunophenotype----
setwd("E:/YQNC-10602-1/10_Tumor Immunophenotype")
rm(list = ls())
options(stringsAsFactors = F)
library(tidyverse)
library(msigdbr)  #install.packages("msigdbr")
library(GSVA) 
library(GSEABase)
library(pheatmap)
library(limma)
library(BiocParallel)
library(ggthemes)
#install.packages("ggprism")
library(ggprism)
library(Biobase)
#library(multtest)
library(ggpubr)
library(openxlsx)
library(data.table)
library(tidyverse)


##load data
expr <- fread("E:/YQNC-10602-1/01_DEG/mRNA_exprset_vst.csv",stringsAsFactors = F,check.names = F) %>% as.data.frame()
rownames(expr) <- expr[,1]
expr <- expr[,-1]
Group <- read.csv("E:/YQNC-10602-1/05_model/15_risk.train.group.csv",header = T,row.names = 1,check.names = F)
table(Group$group)
dat1 <- expr[,row.names(Group)]
dat <- as.matrix(dat1)

geneset <- openxlsx::read.xlsx("01_TIP.xlsx")

for (i in c(1:7)) {
  tmp <- geneset[geneset$Steps == i,]
  df <- data.frame(Score=tmp$GeneSymbol)
  gsva_mat <- gsva(expr=dat, method="ssgsea",
                   gset.idx.list=df, 
                   kcdf="Gaussian" ,#"Gaussian" for logCPM,logRPKM,logTPM, "Poisson" for counts
                   verbose=T, 
                   parallel.sz = parallel::detectCores())
  write.csv(gsva_mat,paste0("Steps",i,"_gsva_matrix.csv"))
  score <- data.frame(t(gsva_mat))
  score$group <- Group[,7]
  pdf(paste0("Steps",i,"score_boxplot.pdf"),height = 6,width = 6)
  theme_set(theme_bw())
  p1 <- ggplot(data = score,aes(x=group,y=Score,color=group))+geom_boxplot()+
    geom_point(position = "jitter")+stat_compare_means(method = "wilcox.test")+
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))+
    theme(axis.title = element_text(size = 14))+
    theme(axis.text = element_text(size = 12))+
    ggtitle(paste0("Steps",i))+theme(plot.title = element_text(hjust = 0.5)) 
  print(p1)
  dev.off()
}

##Clinical Characteristic----
setwd("E:/YQNC-10602-1/09_Clinical Characteristic")
rm(list = ls())

##ratio
cli <- read.csv("clinical_CRC.csv",header = T,row.names = 1,check.names = F)
Group <- read.csv("E:/YQNC-10602-1/05_model/15_risk.train.group.csv",header = T,row.names = 1,check.names = F)
cli1 <- merge(Group,cli,by="row.names")
rownames(cli1) <- cli1[,1]
cli3 <- cli1[,-c(1:7)]
cli3$Age = ifelse(cli3$Age > 60, ">60", "<=60")
# cli3[which(cli3$Stage == "stage i"),4] <- "stage i-stage ii"
# cli3[which(cli3$Stage == "stage ii"),4] <- "stage i-stage ii"
# cli3[which(cli3$Stage == "stage iii"),4] <- "stage iii-stage iv"
# cli3[which(cli3$Stage == "stage iv"),4] <- "stage iii-stage iv"
# 
# cli3[which(cli3$T == "T1"),5] <- "T1-T2"
# cli3[which(cli3$T == "T2"),5] <- "T1-T2"
# cli3[which(cli3$T == "T3"),5] <- "T3-T4"
# cli3[which(cli3$T == "T4"),5] <- "T3-T4"
# 
# cli3[which(cli3$N == "N1"),7] <- "N1-N2"
# cli3[which(cli3$N == "N2"),7] <- "N1-N2"


mytable1 <- xtabs(~Age+group,data=cli3)
chisq.test(mytable1, correct = T)##卡方检验

##卡方检验可视化
library(ggplot2)
library(ggstatsplot)
ggbarstats(cli3,
           x = Age,
           y = group)


mytable2 <- xtabs(~Sex+group,data=cli3)
chisq.test(mytable2, correct = F)##卡方检验


mytable3 <- xtabs(~Stage+group,data=cli3)
chisq.test(mytable3, correct = F)##卡方检验


mytable4 <- xtabs(~T+group,data=cli3)
fisher.test(mytable4)##卡方检验

mytable5 <- xtabs(~M+group,data=cli3)
chisq.test(mytable5, correct = F)##卡方检验

mytable6 <- xtabs(~N+group,data=cli3)
chisq.test(mytable6, correct = F)##卡方检验


ratio <- prop.table(table(cli3[,2], cli3[,1]),margin = 2)
ratio <- data.frame(ratio)
colnames(ratio) <- c("Age","Group","Percent")

##
for (i in colnames(cli3)[2:7]) {
  ratio <- prop.table(table(cli3[,i], cli3[,1]),margin = 2)#计算各组样本不同细胞群比例
  ratio <- data.frame(ratio)
  colnames(ratio) <- c(i,"Group","Percent")
  str(ratio)
  pdf(paste0(i,"_percent_barplot.pdf"),height = 6,width = 6)
  p1 <- ggplot(data = ratio,aes(x=Group,y=Percent,fill=get(i)))+
    geom_bar(stat = "identity",width = 0.5,colour='black') +
    # stat_compare_means(comparisons = list( c("low","high")),method = "wilcox.test", size=5,
    #                    aes( label = paste0("p : ", after_stat(p.signif)),),
    #                    label.x = 1.5, label.y = 1)+
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))+
    theme(axis.title = element_text(size = 14))+
    theme(axis.text = element_text(size = 12))+
    labs(fill = i)
  print(p1)
  dev.off()
}

##
cli2 <- cli1[,-c(1:6,8)]
cli2$Age = ifelse(cli2$Age > 60, ">60", "<=60")
cli2$Sex <- factor(cli2$Sex)
cli2$Stage <- factor(cli2$Stage)
cli2$T <- factor(cli2$T)
cli2$M <- factor(cli2$M)
cli2$N <- factor(cli2$N)
colnames(cli2)

##
pdf(paste0("Stage_compare_boxplot.pdf"),height = 6,width = 6)
my_comparisons <- list( c("stage i", "stage ii"), c("stage i", "stage iii"), c("stage i", "stage iv"),
                        c("stage ii","stage iii"),c("stage ii","stage iv"),c("stage iii","stage iv"))

ggboxplot(cli2, x = "Stage", y = "riskScore",
          color = "Stage", palette = "jco")+ 
  stat_compare_means(comparisons = my_comparisons)+ 
  stat_compare_means(label.y = 13)   
dev.off()

##
pdf(paste0("T_compare_boxplot.pdf"),height = 6,width = 6)
my_comparisons <- list( c("T1", "T2"), c("T1", "T3"), c("T1", "T4"),
                        c("T2","T3"),c("T2","T4"),c("T3","T4"))

ggboxplot(cli2, x = "T", y = "riskScore",
          color = "T", palette = "jco")+ 
  stat_compare_means(comparisons = my_comparisons)+ 
  stat_compare_means(label.y = 13)   
dev.off()

##
pdf(paste0("Sex_compare_boxplot.pdf"),height = 6,width = 6)
my_comparisons <- list( c("female", "male"))

ggboxplot(cli2, x = "Sex", y = "riskScore",
          color = "Sex", palette = "jco")+ 
  stat_compare_means(comparisons = my_comparisons)+ 
  stat_compare_means(label.y = 8)   
dev.off()


##
pdf(paste0("Age_compare_boxplot.pdf"),height = 6,width = 6)
my_comparisons <- list( c("<=60", ">60"))

ggboxplot(cli2, x = "Age", y = "riskScore",
          color = "Age", palette = "jco")+ 
  stat_compare_means(comparisons = my_comparisons)+ 
  stat_compare_means(label.y = 8)   
dev.off()


##
pdf(paste0("M_compare_boxplot.pdf"),height = 6,width = 6)
my_comparisons <- list( c("M0", "M1"))

ggboxplot(cli2, x = "M", y = "riskScore",
          color = "M", palette = "jco")+ 
  stat_compare_means(comparisons = my_comparisons)+ 
  stat_compare_means(label.y = 8)   
dev.off()


##
pdf(paste0("N_compare_boxplot.pdf"),height = 6,width = 6)
my_comparisons <- list( c("N0", "N1"),c("N0","N2"),c("N1","N2"))

ggboxplot(cli2, x = "N", y = "riskScore",
          color = "N", palette = "jco")+ 
  stat_compare_means(comparisons = my_comparisons)+ 
  stat_compare_means(label.y = 10)   
dev.off()




##Correlation----
setwd("E:/YQNC-10602-1/12_depmap")
rm(list = ls())
for (i in c("TINAG", "EPHB2", "FCN3")) {
  print(i)
  count <- openxlsx::read.xlsx(paste0("E:/YQNC-10602-1/12_depmap/",i, "_cor.xlsx"),rowNames = T)
  cor <- count %>% as.data.frame() %>%rownames_to_column("gene") %>%gather(key = related_gene,value = Correlation,-gene)
  cor <- cor[order(cor$Correlation),]
  cor$related_gene <- factor(cor$related_gene)
  pdf(paste0(i,"_Correlation.pdf"),height = 16,width = 8)
  p = ggplot(cor, aes(x = Correlation, y = related_gene, color = Correlation)) +
    geom_segment(aes(x = 0, y = related_gene, xend = Correlation, yend = related_gene),size = 1) +
    geom_point(aes(size = Correlation))+
    theme_bw()+
    theme(axis.title = element_text(size = 14))+
    theme(axis.text = element_text(size = 12))+
    labs(size = "Correlation")+
    ggtitle(paste0(i," Correlation Based on DepMap"))+theme(plot.title = element_text(hjust = 0.5))
  print(p)
  dev.off()
}






##expression----
####train
rm(list = ls())
setwd("E:/YQNC-10602-1/13_expression")
library(tidyr)
library(ggpubr)
library(tidyverse)
library(ggplot2)
library(ggsci)
library(limma)

expr <- read.csv("E:/YQNC-10602-1/01_DEG/mRNA_exprset_vst.csv",header = T,row.names = 1,check.names = F)
expr <- t(expr)
intergene <- c("TINAG", "EPHB2", "FCN3")
#intergene <- intergene$symbol
intergene_expr <- expr[,intergene]

write.csv(intergene_expr,file = "expr_train.csv")

data <- data.frame(intergene_expr,"group"=rep(c("tumor","normal"),c(584,48)))
mydata<-data %>% 
  gather(key="gene",value="Expression",na.rm = T,-group)

str(mydata)
#mydata$Expression <- as.numeric(mydata$Expression)

P<-mydata%>% 
  ggplot(aes(x = gene, y = Expression, fill = group)) +
  geom_boxplot(alpha=0.7) +
  scale_fill_manual(values=c("blue","red"))+
  scale_y_continuous(name = "Expression value")+
  scale_x_discrete(name = "gene") +
  ggtitle(" ") +
  theme_bw() +
  theme(plot.margin=unit(rep(3,4),'lines'),
        plot.title = element_text(size = 14,hjust=0.5),
        text = element_text(size = 16),
        axis.text.x=element_text(face = "bold",size = 12,angle=90),
        axis.title.y=element_text(face = "bold",size = 14),
        axis.title.x=element_text(face = "bold",size = 14),
        axis.text.y = element_text(face = "bold",size = 12))
pdf(file="expr_train_boxplot.pdf",width=10,height=6,onefile=F)
p<-P+stat_compare_means(label = "p.signif", method = "wilcox.test")
print(p)
dev.off()
