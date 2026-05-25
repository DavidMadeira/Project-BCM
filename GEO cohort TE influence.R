#Working directory
#setwd("C:/Users/comics/Desktop/Dataset")
setwd("C:/Users/Utilizador/Desktop/Projeto")
#############################Packages###########################################

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("limma")
BiocManager::install("edgeR")

if(!require('tuple', quietly = TRUE)) 
  install.packages('tuple')

##################Criar dataframe a partir do csv###############################

counts <- read.csv("Counts_Unique_Align_Filtered_Intergenic_TE_Genes.csv",sep = ",",header = TRUE,row.names = 1)
survival <- read.csv("Sup_Table_1.csv",sep = ",",header = TRUE)
bridge <- read.csv("Sample_Info_Processed.csv",sep = ",",header = TRUE,row.names = 1)
tamanho_TE <- read.table("Human_TEIndividual.bed",sep = "\t",header = FALSE)
colnames(tamanho_TE)<-c("Chr","Start","Finish","TE","Affected_Gene","Strand")
rownames(tamanho_TE)<-(tamanho_TE$TE)

tamanho_gene <- read.table("human.gencode.v44.genes.annotation.bed",sep = "\t",header = FALSE)
colnames(tamanho_gene)<-c("Chr","Start","Finish","ENSG","Gene","Type","Strand")

##############################Expressão#########################################

counts_TE<-counts[which(substr(rownames(counts),1,3)=="TE_"),]
mediana_TE <- apply(counts_TE, 1, median, na.rm = TRUE)
counts_TE<-counts_TE[which(mediana_TE>0),]

counts_Gene<-counts[which(substr(rownames(counts),1,3)!="TE_"),]
mediana_Gene <- apply(counts_Gene, 1, median, na.rm = TRUE)
counts_Gene<-counts_Gene[which(mediana_Gene>0),]


#Normalizar
#TE
TELength<- tamanho_TE[rownames(counts_TE),"Finish"] - tamanho_TE[rownames(counts_TE),"Start"]
rpks_TE <- (counts_TE) / TELength *100

#Genes
genes<-rownames(counts_Gene)
geneLength<- tamanho_gene[,"Finish"] - tamanho_gene[,"Start"]
names(geneLength)<-tamanho_gene[,"Gene"]
ordered_length <- geneLength[match(genes, names(geneLength))]
rpks_Gene <- (counts_Gene) / ordered_length *100

#Protein coding
pc_genes<-tamanho_gene[tamanho_gene$Type=="protein_coding","Gene"] #miRNA
counts_pc <- counts_Gene[rownames(counts_Gene) %in% pc_genes,]
pc_genes<-rownames(counts_pc)
pcLength<- tamanho_gene[match(pc_genes,tamanho_gene$Gene),"Finish"] - tamanho_gene[match(pc_genes,tamanho_gene$Gene),"Start"]
rpks_pc_gene <- (counts_pc) / pcLength *100


#TPM e LogTPM
TPMs_TE <- apply(rpks_TE, 1, function(x) x*1e6/(sum(x)))   #1 applies function to lines
logTPMs_TE <- log2(TPMs_TE+1)

TPMs_Gene <- apply(rpks_Gene, 1, function(x) x*1e6/(sum(x)))
logTPMs_Gene <- log2(TPMs_Gene+1)

TPMs_pc_gene <- apply(rpks_pc_gene, 1, function(x) x*1e6/(sum(x)))
logTPMs_pc_gene <- log2(TPMs_pc_gene+1)


counts_MiRNA <- counts_pc #mudar texto linha 52
logTPMs_MiRNA <- logTPMs_pc_gene

save(counts_Gene,counts_TE,logTPMs_Gene,logTPMs_TE,counts_pc,logTPMs_pc_gene,counts_MiRNA,logTPMs_MiRNA,survival,bridge,file = "Processed_TE_Data.Rdata")
###################################PCA##########################################

pca_results <- prcomp(logTPMs_TE, scale = TRUE)
pca<-fviz_pca_var(pca_results,geom= c("point","text"))
ggsave("Imagens/PCA.png",plot = pca,height = 6,width = 6)

##############################Tumour vs Non-Tumour##############################

library(limma)
library(edgeR)

load("Processed_TE_Data.Rdata")

sampleNames <- colnames(counts_Gene) #há 2 amostras que não têm survival -> não são relevantes
names(sampleNames)<-sampleNames

sampleID<-as.character(bridge[sampleNames,"ID_Sample"])
sampleID[1:2]<-"02"
sampleID[27:28]<-"06"
sampleID[13:14]<-"04"
tumourstatus<-bridge[sampleNames,"Patient_Label"]
tumourstatus<-substr(tumourstatus,nchar(tumourstatus),nchar(tumourstatus))

data_TE <- DGEList(counts_TE)
#data_Gene <- DGEList(counts_Gene) #todos genes
data_Gene <- DGEList(counts_pc)
#data_Gene <- DGEList(counts_MiRNA)


#design matrix
design <- model.matrix(~ 0 + tumourstatus); 
colnames(design)<-c("Normal","Tumor")
rownames(design) <- colnames(data_TE)

#normalization
data_norm_TE <- voom(data_TE, design)    #usar matriz de counts ou DGEList é igual
data_model_TE <- lmFit(data_norm_TE, design)
data_norm_Gene <- voom(data_Gene, design)
data_model_Gene <- lmFit(data_norm_Gene, design)

comparisons <- makeContrasts(Tumor-Normal, levels=design) #Normal = -1, Tumor = 1
data_comparisons_TE <- contrasts.fit(data_model_TE, contrasts = comparisons)
data_final_TE <- eBayes(data_comparisons_TE)
data_comparisons_Gene <- contrasts.fit(data_model_Gene, contrasts = comparisons)
data_final_Gene <- eBayes(data_comparisons_Gene)

#Differential expressed genes
LogFCTE <- topTable(data_final_TE, n="inf", adjust.method="fdr",p.value = 1, lfc = 0)
LogFCgene <- topTable(data_final_Gene, n="inf", adjust.method="fdr",p.value = 1, lfc = 0)
DETE <- topTable(data_final_TE, n="inf", adjust.method="fdr",p.value = 0.05, lfc = 3)
DEG <- topTable(data_final_Gene, n="inf", adjust.method="fdr",p.value = 0.05, lfc = 3)

LogFCMiRNA <- LogFCgene
DEMiRNA <- DEG

save(LogFCTE,LogFCgene,DETE,DEG,LogFCMiRNA,DEMiRNA,file = "DE_Data.Rdata")

########################Volcano Plot############################################

library(ggplot2)
library(ggrepel)

load("DE_Data.Rdata")

VolcanoPlot <- function(logFC_df, DEgenes_df, output_path, top_n = 10, plot_title = "") {
  
  # Create the plot data frame
  plot_df <- logFC_df
  plot_df$Gene <- rownames(logFC_df)
  
  # Assign regulation status
  plot_df$Regulation <- ifelse(rownames(logFC_df) %in% rownames(DEgenes_df),
                               ifelse(logFC_df$logFC > 0, "Up", "Down"),
                               "Not Sig")
  
  # Compute -log10(FDR) for y-axis
  plot_df$negLogadj.P.Val <- -log10(plot_df$adj.P.Val)
  
  # Label top up- and down-regulated genes based on significance
  sig_genes <- subset(plot_df, Regulation %in% c("Up", "Down"))
  top_up <- head(sig_genes[order(sig_genes$adj.P.Val), "Gene"], top_n)
  top_down <- head(sig_genes[order(sig_genes$adj.P.Val), "Gene"], top_n)
  label_genes <- c(top_up, top_down)
  
  plot_df$Label <- ifelse(plot_df$Gene %in% label_genes, plot_df$Gene, NA)
  
  # Generate the volcano plot
  p <- ggplot(plot_df, aes(x = logFC, y = negLogadj.P.Val)) +
    geom_point(aes(color = Regulation), alpha = 0.6, size = 1,shape =17) +
    scale_color_manual(values = c("Up" = "#DC143C", "Down" = "#4682B4", "Not Sig" = "gray")) +
    geom_vline(xintercept = c(-3, 3), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    geom_text_repel(aes(label = Label),
                    min.segment.length = 0,
                    max.overlaps = Inf,
                    box.padding = 0.5,
                    #xlim = c(NA, Inf),
                    #ylim = c(-Inf, Inf),
                    size = 5,
                    fontface = "bold",
                    color = "black") +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = 0.1)) +
    coord_cartesian(clip = "off") +
    labs(x = expression("Log"[2]*" Fold Change"),
         y = expression("-Log"[10]*" (adj. p-Value)"),
         title = plot_title) +
    theme_minimal(base_size = 18) +
    theme(legend.title = element_blank(),
          axis.title.x = element_text(size = 20),
          axis.title.y = element_text(size = 20))
  
  # Save the plot
  ggsave(output_path, plot = p, width = 12, height = 10, dpi = 600)
}

#C:/Users/comics/Desktop/Dataset/
#C:/Users/Utilizador/OneDrive/Ambiente de Trabalho/Dataset/
VolcanoPlot(LogFCTE,DETE,"C:/Users/Utilizador/Desktop/Projeto/Imagens/volcanoTE.png",top_n = 20,plot_title = "")
VolcanoPlot(LogFCgene,DEG,"C:/Users/Utilizador/Desktop/Projeto/Imagens/volcanopcgene.png",top_n = 20,plot_title = "")
VolcanoPlot(LogFCMiRNA,DEMiRNA,"C:/Users/Utilizador/Desktop/Projeto/Imagens/volcanoMiRNA.png",top_n = 20,plot_title = "")

#####################Heatmap corelação gene/TE##################################

library(tidyverse)

load("Processed_TE_Data.Rdata")
load("DE_Data.Rdata")

topDETE <- head(DETE[order(DETE$adj.P.Val),], 20) 
expDETE<- as.data.frame(logTPMs_TE[,rownames(topDETE)])
#expDETE<- as.data.frame(logTPMs_TE[rownames(DETE),]) #c85


topDEG <- head(DEG[order(DEG$adj.P.Val),], 20)
#expDEG<- as.data.frame(logTPMs_Gene[rownames(topDEG),])
expDEG<- as.data.frame(logTPMs_pc_gene[,rownames(topDEG)])
#expDEG<- as.data.frame(logTPMs_MiRNA[rownames(topDEG),])

#expDEG<- as.data.frame(logTPMs_pc_gene[rownames(DEG),]) #c85


cor_matrix <- cor(expDEG, expDETE)
cor_pval <- matrix(NA,nrow = nrow(expDEG),ncol = nrow(expDETE),dimnames = list(rownames(expDEG),rownames(expDETE)))
for (gene in rownames(expDEG)) {
  for (TE in rownames(expDETE)) {
    cor_pval[gene, TE] <- cor.test(t(expDEG[gene, ]),t(expDETE[TE,]))$p.value #escolher o metodo
  }
}

#ajustar pvalue
cor_pvalue <- matrix(p.adjust(cor_pval, method = "fdr"),nrow = nrow(cor_pval),dimnames = dimnames(cor_pval))

#long versions
correlation <- as.data.frame(cor_matrix) %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    -gene,
    names_to = "TE",
    values_to = "cor")

pvalue <- as.data.frame(cor_pvalue) %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    -gene,
    names_to = "TE",
    values_to = "pvalue")



gene_order <- hclust(dist(cor_matrix))$order
TE_order <- hclust(dist(t(cor_matrix)))$order

plot <- left_join(correlation, pvalue,by = c("gene", "TE"))
plot <- mutate(plot,sig = case_when(pvalue < 0.001 ~ "***",pvalue < 0.01  ~ "**",pvalue < 0.05  ~ "*",TRUE~ ""))

#plotc85<-plot[abs(plot$cor)>0.85 & plot$pvalue < 0.05,]
#c85<-unique(plotc85$gene)

plot$gene <- factor(plot$gene,levels = rownames(cor_matrix)[gene_order])
plot$TE <- factor(plot$TE,levels = colnames(cor_matrix)[TE_order])


heatmap<-ggplot(plot, aes(x = TE, y = gene, fill = cor)) +
  geom_tile() +
  labs(x="",y="")+
  geom_text(aes(label = sig), size = 3) + #asteriscos
  scale_fill_gradient2(low="#4682B4",mid = "white", high="#DC143C") +
  theme_minimal()+
  theme(
    axis.text.x = element_text(angle = 90),
    panel.grid = element_blank() 
  )+
  coord_cartesian(expand = TRUE)

ggsave("Imagens/heatmap_TEPCgene.png",plot = heatmap)

save(correlation,pvalue,file = "CorrelacaoLOGFC1.Rdata")
###########################Análise Survival#####################################

library(survival)
library(survminer)

load("Processed_TE_Data.Rdata")
# Nome pacientes
sampleNames <- rownames(logTPMs_TE)[1:28] #há 2 amostras que não têm survival;
names(sampleNames)<-sampleNames

sampleID<-as.character(bridge[sampleNames,"ID_Sample"])
sampleID[1:2]<-"02"
sampleID[27:28]<-"06"
sampleID[13:14]<-"04"
names(sampleID)<-sampleNames
tumourstatus<-bridge[sampleNames,"Patient_Label"]
tumourstatus<-substr(tumourstatus,nchar(tumourstatus),nchar(tumourstatus))
names(tumourstatus)<-sampleNames
tsampleNames<-names(tumourstatus[which(tumourstatus=="T")])
tsampleID<-sampleID[names(tumourstatus[which(tumourstatus=="T")])]


# Classificar expressão do TE
geneExpLevels <- as.numeric(logTPMs_TE[tsampleNames,"TE_MER34C2_dup90"])
geneExpStatus <- ifelse(geneExpLevels > median(geneExpLevels), "High", "Low")

# Survival data
time <- apply(survival[match(tsampleID,substr(survival$ID.Tumour.Sample,1,2)),"Survival..days.",drop=FALSE],1,function(x) as.numeric(x))/365
#há 2 amostras que não têm survival;  ID tumour = ID non tumour
vitalStatus <- ifelse(survival[match(tsampleID,substr(survival$ID.Tumour.Sample,1,2)),"Status"]=="Alive",0,1)

#Criar survival object
data <- data.frame("time"=time, "status"=vitalStatus, "group"=geneExpStatus)
surv_data <- Surv(data$time, data$status)

#Curva para todas as amostras (igual para todos os genes)
surv_fit <- survfit(surv_data ~ 1, data=data)
surv_global <- ggsurvplot(surv_fit, conf.int = T,risk.table = TRUE, xlab = "Time (years)", censor = T,title = "",data=data,legend.title="",palette = c("#DC143C"))
ggsave("Imagens/SurvivalGlobalTE.svg",surv_global)

#Curva para 2 grupos de expressão diferentes
surv_fit_groups <- survfit(surv_data ~ group, data=data)
surv_plot<-ggsurvplot(surv_fit_groups, conf.int = T,risk.table = TRUE, xlab = "Time (years)", censor = T,data=data,title = "TE_AluSq2_dup5402", pval=T,legend.title="",palette = c("#DC143C","#4682B4"))


g_to_save <- ggsave_workaround(surv_plot)
ggsave("Imagens/TE_AluSq2_dup5402_Survival.svg",g_to_save,height = 5.5)



#Comparar grupos (statistics)
surv_groups <- survdiff(surv_data ~ group, data=data)
surv_groups


##########################Análise para todos genes##############################

library(survival)
library(survminer)

load("Processed_TE_Data.Rdata")
# Nome pacientes
sampleNames <- rownames(logTPMs_TE)[1:28] #há 2 amostras que não têm survival;
names(sampleNames)<-sampleNames

sampleID<-as.character(bridge[sampleNames,"ID_Sample"])
sampleID[1:2]<-"02"
sampleID[27:28]<-"06"
sampleID[13:14]<-"04"
names(sampleID)<-sampleNames
tumourstatus<-bridge[sampleNames,"Patient_Label"]
tumourstatus<-substr(tumourstatus,nchar(tumourstatus),nchar(tumourstatus))
names(tumourstatus)<-sampleNames
tsampleNames<-names(tumourstatus[which(tumourstatus=="T")])
tsampleID<-sampleID[names(tumourstatus[which(tumourstatus=="T")])]

time <- apply(survival[match(tsampleID,substr(survival$ID.Tumour.Sample,1,2)),"Survival..days.",drop=FALSE],1,function(x) as.numeric(x))/365
#há 2 amostras que não têm survival;  ID tumour = ID non tumour
vitalStatus <- ifelse(survival[match(tsampleID,substr(survival$ID.Tumour.Sample,1,2)),"Status"]=="Alive",0,1)


finalResults_TE <- matrix(data=0, nrow = ncol(logTPMs_TE), ncol=6, dimnames=list(colnames(logTPMs_TE), c("Survival_chisqPValue", "Survival_adjPValue","Worst_Prognostic","FisherPValue","FisherOddsRatio","Fisher_adjPValue")))
finalResults_gene <- matrix(data=0, nrow = ncol(logTPMs_Gene), ncol=6, dimnames=list(colnames(logTPMs_Gene), c("Survival_chisqPValue", "Survival_adjPValue","Worst_Prognostic","FisherPValue","FisherOddsRatio","Fisher_adjPValue")))

for (TE in colnames(logTPMs_TE)){ #all TE
#Análise sobrevivência
  geneExpLevels <- as.numeric(logTPMs_TE[tsampleNames,TE])
  if (median(geneExpLevels)>0) {
    geneExpStatus <- ifelse(geneExpLevels >= median(geneExpLevels), "High", "Low")
    data <- data.frame("time"=time, "status"=vitalStatus, "group"=geneExpStatus)
    surv_data <- Surv(data$time, data$status)
    surv_test <- try(survdiff(surv_data ~ group, data=data), silent=T)
    if(any(grepl("Error", surv_test)) == F){
      pValue <- pchisq(surv_test$chisq, length(surv_test$n)-1, lower.tail = FALSE)
      worstProg<- ((surv_test$obs - surv_test$exp)^2)/surv_test$exp
      worstProg_group <- ifelse(which.max(worstProg)==1,"High","Low")
    }
  #Relação entre vivo/morto e expressão
      survivaltime<-survival[match(tsampleID,substr(survival$ID.Tumour.Sample,1,2)),"Survival..days."]
      survivalstatus <- ifelse(survivaltime > median(survivaltime), "Long Lived", "Short Lived")
      data_fisher <- data.frame(geneExpStatus, vitalStatus,survivalstatus)
      contTable <- table(data_fisher$geneExpStatus, data_fisher$survivalstatus)
      fisher_result <- fisher.test(contTable)
  #Resultados    
      finalResults_TE[TE,c(1,3,4,5)] <- c(pValue,worstProg_group,fisher_result$p.value,fisher_result$estimate)
  }
}

for (gene in colnames(logTPMs_Gene)){ #all genes
  #Análise sobrevivência
  geneExpLevels <- as.numeric(logTPMs_Gene[tsampleNames,gene])
  geneExpStatus <- ifelse(geneExpLevels > median(geneExpLevels), "High", "Low")
  data <- data.frame("time"=time, "status"=vitalStatus, "group"=geneExpStatus)
  surv_data <- Surv(data$time, data$status)
  surv_test <- try(survdiff(surv_data ~ group, data=data), silent=T)
  if(any(grepl("Error", surv_test)) == F){
    pValue <- pchisq(surv_test$chisq, length(surv_test$n)-1, lower.tail = FALSE)
    worstProg<- ((surv_test$obs - surv_test$exp)^2)/surv_test$exp
    worstProg_group <- ifelse(which.max(worstProg)==1,"High","Low")
  }
  #Relação entre vivo/morto e expressão
  survivaltime<-survival[match(tsampleID,substr(survival$ID.Tumour.Sample,1,2)),"Survival..days."]
  survivalstatus <- ifelse(survivaltime > median(survivaltime), "Long Lived", "Short Lived")
  data_fisher <- data.frame(geneExpStatus, vitalStatus,survivalstatus)
  contTable <- table(data_fisher$geneExpStatus, data_fisher$survivalstatus)
  fisher_result <- fisher.test(contTable)
  #Resultados    
  finalResults_gene[gene,c(1,3,4,5)] <- c(pValue,worstProg_group,fisher_result$p.value,fisher_result$estimate)
} 

#ajustar o valor do p-value
finalResults_TE[,"Survival_adjPValue"] <- p.adjust(finalResults_TE[,"Survival_chisqPValue"], method="fdr")
finalResults_TE[,"Fisher_adjPValue"] <- p.adjust(finalResults_TE[,"FisherPValue"], method="fdr")
finalResults_gene[,"Survival_adjPValue"] <- p.adjust(finalResults_gene[,"Survival_chisqPValue"], method="fdr")
finalResults_gene[,"Fisher_adjPValue"] <- p.adjust(finalResults_gene[,"FisherPValue"], method="fdr")


finalResults_significants_TE<- as.data.frame (finalResults_TE)
finalRes_sign_surv <- finalResults_significants_TE[which(finalResults_significants_TE$Survival_adjPValue>0),]
finalRes_sign_surv <- finalRes_sign_surv[which(finalRes_sign_surv$Survival_adjPValue<0.05),]
finalRes_sign_fisher <- finalResults_significants_TE[which(finalResults_significants_TE$Fisher_adjPValue>0),]
finalRes_sign_fisher <- finalRes_sign_fisher[which(finalRes_sign_fisher$Fisher_adjPValue<0.05),]


finalResults_significants_gene<- as.data.frame (finalResults_gene)
finalResults_significants_gene <- finalResults_significants_gene[which(finalResults_significants_gene$Survival_adjPValue>0),]
finalResults_significants_gene <- finalResults_significants_gene[which(finalResults_significants_gene$Survival_adjPValue<0.05),]

save(sampleNames,vitalStatus,time,finalResults_TE, finalResults_gene,finalRes_sign_surv,finalRes_sign_fisher, file = "TE_Final_Results.Rdata")


##########################Localização###########################################

library(writexl)

load("TE_Final_Results.Rdata")


excel<-tamanho_TE[rownames(topDETE),c("Chr","Start","Finish","Strand")]
genes<-rownames(topDEG)
excel2<-tamanho_gene[tamanho_gene$Gene%in%genes,]

excel <- cbind("Symbol"=rownames(excel), excel)
write_xlsx(excel,"TE.xlsx")
write_xlsx(excel2,"pc_gene.xlsx")
#write_xlsx(excel2,"MiRNA.xlsx")

Results_Excel <- cbind("TE"=rownames(finalRes_sign_surv), finalRes_sign_surv)
Results_Excel<-Results_Excel[order(Results_Excel$Survival_adjPValue),]
write_xlsx(Results_Excel,"Significant_TEs_surv.xlsx",)

Results_Excel2 <- cbind("TE"=rownames(finalRes_sign_fisher), finalRes_sign_fisher)
Results_Excel2<-Results_Excel[order(Results_Excel$Fisher_adjPValue),]
write_xlsx(Results_Excel2,"Significant_TEs_Fisher.xlsx",)
