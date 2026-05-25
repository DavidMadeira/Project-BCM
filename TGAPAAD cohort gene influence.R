#Working directory
setwd("C:/Users/comics/Desktop/Dataset")
setwd("C:/Users/Utilizador/Desktop/Projeto")

#extrai e cria pasta
untar("paad_tcga_gdc.tar.gz")

#############################Packages###########################################

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("biomaRt")

if(!require('tuple', quietly = TRUE)) 
  install.packages('tuple')

library(BiocManager)

##################Criar dataframe a partir do txt###############################

exp_data <- read.table("paad_tcga_gdc/data_mrna_seq_tpm.txt",sep = "\t",header = TRUE)
clinical_data <- read.table("paad_tcga_gdc_clinical_data.tsv",sep = "\t",header = TRUE)
cells <- read.table("TCIA-CellTypeFractionsData.tsv",sep = "\t",header = FALSE)


exp_data<- exp_data[,-c(match(".06",substr(colnames(exp_data),13,15)))] #elimina metastase

clinical_data<-clinical_data[-c(116),] #elimina a metastase
row.names(clinical_data)<- gsub("-",".",clinical_data[,2])
clinical_data<-clinical_data[,-c(2)] #elimina coluna patient ID

colnames(cells)<-(c("Patient","Disease","Cell Type","quanTIseq","Cibersort"))
cells<-cells[which(as.numeric(rownames(cells))%%2==0 & cells$`Cell Type`!="Dendritic cells"|cells$`Cell Type`=="Dendritic cells"),]
cells[,1]<- gsub("-",".",cells[,1])

##############################Expressão#########################################

library(biomaRt)

ensembl <- useEnsembl(
  biomart = "genes",
  dataset = "hsapiens_gene_ensembl")

###########################todos os genes#######################################

mapping <- getBM(
  attributes = c("entrezgene_id","hgnc_symbol"),
  filters = "entrezgene_id",
  values = exp_data$Entrez_Gene_Id,
  mart = ensembl)

HGNC_Symbol <- list() #entrez id para HGNC_Symbol symbol

for (id in exp_data$Entrez_Gene_Id){
  line <- match(id,mapping$entrezgene_id)
  if (mapping$hgnc_symbol[line]=="" | is.na(mapping$hgnc_symbol[line] == TRUE)){
    HGNC_Symbol <- append(HGNC_Symbol,paste("EI",id,sep="_")) #Se não tem HGNC fica EI_XXXX
  } else {
    HGNC_Symbol <- append(HGNC_Symbol,mapping$hgnc_symbol[line])
  }
}

.rowNamesDF(exp_data, make.names=TRUE) <- HGNC_Symbol #proprio mapping tem ids repetidos e hgnc repetidos
logTPM <- as.matrix(log2(exp_data + 1)) #Acaba com o problema de log2(0)
                                        #transformar em matriz resolve desformatação seguinte
logTPM <-logTPM[,-c(1)] #Elimina a coluna do Entrez_Id

######################só genes codificam proteinas##############################

pc_genes <- getBM(
  attributes = c("ensembl_gene_id",
                 "entrezgene_id",
                 "hgnc_symbol",
                 "chromosome_name",
                 "start_position",
                 "end_position",
                 "gene_biotype"),
  filters = "biotype",
  values = "protein_coding",
  mart = ensembl)

HGNC_Symbol <- list() #entrez id para HGNC_Symbol symbol
exp_pc_genes <-data.frame()

for (id in exp_data$Entrez_Gene_Id){
  if (is.na(match(id,pc_genes$entrezgene_id))==F){ #Se der match
    line <- match(id,pc_genes$entrezgene_id)
    exp_pc_genes<-rbind(exp_pc_genes,exp_data[exp_data$Entrez_Gene_Id==id,])
    
    if (pc_genes$hgnc_symbol[line]=="" | is.na(pc_genes$hgnc_symbol[line] == TRUE)){
      HGNC_Symbol <- append(HGNC_Symbol,paste("EI",id,sep="_")) #Se não tem HGNC fica EI_XXXX
    } else {
      HGNC_Symbol <- append(HGNC_Symbol,pc_genes$hgnc_symbol[line])
    }
  }
}

.rowNamesDF(exp_pc_genes, make.names=TRUE) <- HGNC_Symbol
exp_pc_genes <- exp_pc_genes[, -c(1)] #Elimina a coluna do Entrez_Id
logTPM_pc_genes <- as.matrix(log2(exp_pc_genes + 1))

################genes não codificantes proteinas(escolher)######################

non_pc_genes <- getBM(
  attributes = c("ensembl_gene_id",
                 "entrezgene_id",
                 "hgnc_symbol",
                 "chromosome_name",
                 "start_position",
                 "end_position",
                 "gene_biotype"),
  filters = "biotype",
  values = "MiRNA", #LncRNA,MiRNA
  mart = ensembl)

HGNC_Symbol <- list() #entrez id para HGNC_Symbol symbol
exp_non_pc_genes <-data.frame()

for (id in exp_data$Entrez_Gene_Id){
  if (is.na(match(id,non_pc_genes$entrezgene_id))==F){
    line <- match(id,non_pc_genes$entrezgene_id)
    exp_non_pc_genes<-rbind(exp_non_pc_genes,exp_data[exp_data$Entrez_Gene_Id==id,])
    
    if (non_pc_genes$hgnc_symbol[line]=="" | is.na(non_pc_genes$hgnc_symbol[line] == TRUE)){
      HGNC_Symbol <- append(HGNC_Symbol,paste("EI",id,sep="_")) #Se não tem HGNC fica EI_XXXX
    } else {
      HGNC_Symbol <- append(HGNC_Symbol,non_pc_genes$hgnc_symbol[line])
    }
  }
}

.rowNamesDF(exp_non_pc_genes, make.names=TRUE) <- HGNC_Symbol
exp_non_pc_genes <- exp_non_pc_genes[, -c(1)] #Elimina a coluna do Entrez_Id
logTPM_non_pc_genes <- as.matrix(log2(exp_non_pc_genes + 1))

save(clinical_data,logTPM,logTPM_pc_genes,logTPM_non_pc_genes,cells,file = "Processed_Exp_Data.Rdata")

###########################Análise Survival#####################################

library(survival)
library(survminer)
ggsave_workaround <- function(g){survminer:::.build_ggsurvplot(x = g,
                                                               surv.plot.height = NULL,
                                                               ncensor.plot.height = NULL)}

load("Processed_Exp_Data.Rdata")
# Nome pacientes
sampleNames <- colnames(logTPM)
patientsIDs <- substring(sampleNames, 1,12)

# Survival information
time <- apply(clinical_data[patientsIDs,"Overall.Survival..Months.",drop=FALSE], 1, function(x) as.numeric(x))/12
vitalStatus <- as.numeric(substr(clinical_data[patientsIDs,"Overall.Survival.Status"],1,1))

# Classificar expressão de um gene
gene <- "MYEOV"  #escolher gene

geneExpLevels <- logTPM_pc_genes[gene,sampleNames]
geneExpStatus <- ifelse(geneExpLevels > median(geneExpLevels), "High", "Low")

#Criar survival object
data <- data.frame("time"=time, "status"=vitalStatus, "group"=geneExpStatus)
surv_data <- Surv(data$time, data$status)

#Curva para todas as amostras (igual para todos os genes)
surv_fit <- survfit(surv_data ~ 1, data=data) 
surv_global<-ggsurvplot(surv_fit, conf.int = T,risk.table = TRUE, xlab = "Time (years)", censor = T,title = "",data=data,legend.title="",palette = c("#DC143C"))
ggsave("Imagens/SurvivalGlobal.svg",surv_global)

#Curva para 2 grupos de expressão diferentes
surv_fit_groups <- survfit(surv_data ~ group, data=data)
surv_plot <- ggsurvplot(surv_fit_groups, conf.int = T,risk.table = TRUE, xlab = "Time (years)", censor = T,data=data,title = gene, pval=0.011,legend.title="",palette = c("#DC143C","#4682B4"))


g_to_save <- ggsave_workaround(surv_plot)
ggsave(paste(gene,"Survival.svg",sep = ""),g_to_save,height = 5.5)


#Comparar grupos (statistics)
surv_groups <- survdiff(surv_data ~ group, data=data)
surv_groups

###########################Nível Expressão ~ Stage##############################

library(survival)
library(survminer)

# Nome pacientes
sampleNames <- colnames(logTPM)
patientsIDs <- substring(sampleNames, 1,12)

# Classificar  expressão de um gene | mesmo que na survival
geneExpLevels <- logTPM["DUXB",sampleNames]
geneExpStatus <- ifelse(geneExpLevels > median(geneExpLevels), "High", "Low")

#Estadio do tumor
tumorStage <- gsub("A","",clinical_data[patientsIDs,"AJCC.Pathologic.Stage"])
tumorStage <- gsub("B","",tumorStage)

table(tumorStage) #Muita descrepancia de resultados

##########################Análise para todos genes##############################

library(survival)
library(survminer)

load("Processed_Exp_Data.Rdata")
# Nome pacientes
sampleNames <- colnames(logTPM)
patientsIDs <- substring(sampleNames, 1,12)

#Info pacientes
tumorStage <- gsub("A","",clinical_data[patientsIDs,"AJCC.Pathologic.Stage"])
tumorStage <- gsub("B","",tumorStage)
names(tumorStage)<-patientsIDs

patientsIDs_Stage2 <- names(tumorStage[which(tumorStage == "Stage II")]) #filtra só pacientes com cancro em stage II (+proeminente)
patient_sex <- (clinical_data[patientsIDs_Stage2,"Sex"])

time <- apply(clinical_data[patientsIDs,"Overall.Survival..Months.",drop=FALSE], 1, function(x) as.numeric(x))/12
vitalStatus <- as.numeric(substr(clinical_data[patientsIDs,"Overall.Survival.Status"],1,1))

finalResults <- matrix(data=0, nrow = nrow(logTPM), ncol=6, dimnames=list(rownames(logTPM), c("Survival_chisqPValue", "Survival_adjPValue","Worst_Prognostic","Sex_FisherPValue","Sex_FisherOddsRatio","Sex_adjPValue")))
finalResults_pc_genes <- matrix(data=0, nrow = nrow(logTPM_pc_genes), ncol=6, dimnames=list(rownames(logTPM_pc_genes), c("Survival_chisqPValue", "Survival_adjPValue","Worst_Prognostic","Sex_FisherPValue","Sex_FisherOddsRatio","Sex_adjPValue")))
finalResults_non_pc_genes <- matrix(data=0, nrow = nrow(logTPM_non_pc_genes), ncol=6, dimnames=list(rownames(logTPM_non_pc_genes), c("Survival_chisqPValue", "Survival_adjPValue","Worst_Prognostic","Sex_FisherPValue","Sex_FisherOddsRatio","Sex_adjPValue")))

for (gene_name in rownames(logTPM)){ #all genes
#Análise sobrevivência
  geneExpLevels <- logTPM[gene_name,sampleNames]
  if (median(geneExpLevels)>0){
    geneExpStatus <- ifelse(geneExpLevels > median(geneExpLevels), "High", "Low")
    data <- data.frame("time"=time, "status"=vitalStatus, "group"=geneExpStatus)
    surv_data <- Surv(data$time, data$status)
    surv_test <- try(survdiff(surv_data ~ group, data=data), silent=T)
    if(any(grepl("Error", surv_test)) == F){
      pValue <- pchisq(surv_test$chisq, length(surv_test$n)-1, lower.tail = FALSE)
      worstProg<- ((surv_test$obs - surv_test$exp)^2)/surv_test$exp
      worstProg_group <- ifelse(which.max(worstProg)==1,"High","Low")
    }
#Relação entre sexo e expressão
    names(geneExpLevels)<-patientsIDs
    geneExpLevels_Stage2<-geneExpLevels[patientsIDs_Stage2]
    geneExpStatus_Stage2 <- ifelse(geneExpLevels_Stage2 > median(geneExpLevels_Stage2), "High", "Low")
    data_stage2 <- data.frame(geneExpStatus_Stage2, patient_sex)
    contTable <- table(data_stage2$geneExpStatus, data_stage2$patient_sex)
    fisher_result <- fisher.test(contTable)
#Resultados    
    finalResults[gene_name,c(1,3,4,5)] <- c(pValue,worstProg_group,fisher_result$p.value,fisher_result$estimate)
      } else {
    finalResults <- finalResults[-c(match(gene_name,rownames(finalResults))),]
  }
}

for (gene_name in rownames(logTPM_pc_genes)){
  #Análise sobrevivência
  geneExpLevels <- logTPM_pc_genes[gene_name,sampleNames]
  if (median(geneExpLevels)>0){
    geneExpStatus <- ifelse(geneExpLevels > median(geneExpLevels), "High", "Low")
    data <- data.frame("time"=time, "status"=vitalStatus, "group"=geneExpStatus)
    surv_data <- Surv(data$time, data$status)
    surv_test <- try(survdiff(surv_data ~ group, data=data), silent=T)
    if(any(grepl("Error", surv_test)) == F){
      pValue <- pchisq(surv_test$chisq, length(surv_test$n)-1, lower.tail = FALSE)
      worstProg<- ((surv_test$obs - surv_test$exp)^2)/surv_test$exp
      worstProg_group <- ifelse(which.max(worstProg)==1,"High","Low")
    }
    #Relação entre sexo e expressão
    names(geneExpLevels)<-patientsIDs
    geneExpLevels_Stage2<-geneExpLevels[patientsIDs_Stage2]
    geneExpStatus_Stage2 <- ifelse(geneExpLevels_Stage2 > median(geneExpLevels_Stage2), "High", "Low")
    data_stage2 <- data.frame(geneExpStatus_Stage2, patient_sex)
    contTable <- table(data_stage2$geneExpStatus, data_stage2$patient_sex)
    fisher_result <- fisher.test(contTable)
    #Resultados    
    finalResults_pc_genes[gene_name,c(1,3,4,5)] <- c(pValue,worstProg_group,fisher_result$p.value,fisher_result$estimate)
  } else {
    finalResults_pc_genes <- finalResults_pc_genes[-c(match(gene_name,rownames(finalResults_pc_genes))),]
  }
} #Protein coding genes

for (gene_name in rownames(logTPM_non_pc_genes)){
  #Análise sobrevivência
  geneExpLevels <- logTPM_non_pc_genes[gene_name,sampleNames]
  if (median(geneExpLevels)>0){
    geneExpStatus <- ifelse(geneExpLevels > median(geneExpLevels), "High", "Low")
    data <- data.frame("time"=time, "status"=vitalStatus, "group"=geneExpStatus)
    surv_data <- Surv(data$time, data$status)
    surv_test <- try(survdiff(surv_data ~ group, data=data), silent=T)
    if(any(grepl("Error", surv_test)) == F){
      pValue <- pchisq(surv_test$chisq, length(surv_test$n)-1, lower.tail = FALSE)
      worstProg<- ((surv_test$obs - surv_test$exp)^2)/surv_test$exp
      worstProg_group <- ifelse(which.max(worstProg)==1,"High","Low")
    }
    #Relação entre sexo e expressão
    names(geneExpLevels)<-patientsIDs
    geneExpLevels_Stage2<-geneExpLevels[patientsIDs_Stage2]
    geneExpStatus_Stage2 <- ifelse(geneExpLevels_Stage2 > median(geneExpLevels_Stage2), "High", "Low")
    data_stage2 <- data.frame(geneExpStatus_Stage2, patient_sex)
    contTable <- table(data_stage2$geneExpStatus, data_stage2$patient_sex)
    fisher_result <- fisher.test(contTable)
    #Resultados    
    finalResults_non_pc_genes[gene_name,c(1,3,4,5)] <- c(pValue,worstProg_group,fisher_result$p.value,fisher_result$estimate)
  } else {
    finalResults_non_pc_genes <- finalResults_non_pc_genes[-c(match(gene_name,rownames(finalResults_non_pc_genes))),]
  }
} #Non protein coding genes

#ajustar o valor do p-value
finalResults[,"Survival_adjPValue"] <- p.adjust(finalResults[,"Survival_chisqPValue"], method="fdr")
finalResults[,"Sex_adjPValue"] <- p.adjust(finalResults[,"Sex_FisherPValue"], method="fdr")
finalResults_pc_genes[,"Survival_adjPValue"] <- p.adjust(finalResults_pc_genes[,"Survival_chisqPValue"], method="fdr")
finalResults_pc_genes[,"Sex_adjPValue"] <- p.adjust(finalResults_pc_genes[,"Sex_FisherPValue"], method="fdr")
finalResults_non_pc_genes[,"Survival_adjPValue"] <- p.adjust(finalResults_non_pc_genes[,"Survival_chisqPValue"], method="fdr")
finalResults_non_pc_genes[,"Sex_adjPValue"] <- p.adjust(finalResults_non_pc_genes[,"Sex_FisherPValue"], method="fdr")

save(sampleNames,vitalStatus,time,finalResults, finalResults_pc_genes,finalResults_non_pc_genes,file = "Survival_Final_Results.Rdata")
write(patientsIDs,"patientsIDs.txt") #get patients id to get TCIA data

############################Genes Significativos################################

library(survival)
library(survminer)


load("Processed_Exp_Data.Rdata")
load("Survival_Final_Results.Rdata")

finalResults_significant<-data.frame()
genes_sign<-list()

##Dados com pvalue de sobrevivencia significativos  ####Use only 1 of the 3
for (gene in rownames(finalResults)){
  if (as.numeric(finalResults[gene,"Survival_adjPValue"])<0.05) {
    finalResults_significant <- rbind(finalResults_significant,(finalResults[gene,]))
    genes_sign<-append(genes_sign,gene)
  }
} #All genes

for (gene in rownames(finalResults_pc_genes)){
  if (as.numeric(finalResults_pc_genes[gene,"Survival_adjPValue"])<0.05) {
    finalResults_significant <- rbind(finalResults_significant,(finalResults_pc_genes[gene,]))
    genes_sign<-append(genes_sign,gene)
  }
} #Protein coding genes

for (gene in rownames(finalResults_non_pc_genes)){
  if (as.numeric(finalResults_non_pc_genes[gene,"Survival_adjPValue"])<0.05) {
    finalResults_significant <- rbind(finalResults_significant,(finalResults_non_pc_genes[gene,]))
    genes_sign<-append(genes_sign,gene)
  }
} #Non protein coding genes
##

colnames(finalResults_significant)<-colnames(finalResults)
row.names(finalResults_significant)<-genes_sign

fRes_sig_pc_genes<-finalResults_significant
fRes_sig_MiRNA<-finalResults_significant

save(finalResults_significant,fRes_sig_pc_genes,fRes_sig_MiRNA,file = "Survival_Final_Results_Significant.Rdata")

################Fazer plots dos significativos e guarda num pdf#################

library(writexl)

pdf("Significant_Genes.pdf")
pdf("Significant_PC_Genes.pdf")
pdf("Significant_Non_PC_Genes.pdf")

for (gene_name in row.names(finalResults_significant)) {
  geneExpLevels <- logTPM_pc_genes[gene_name,sampleNames]
#  geneExpLevels <- logTPM_non_pc_genes[gene_name,sampleNames]
  geneExpStatus <- ifelse(geneExpLevels > median(geneExpLevels), "High", "Low")
  data <- data.frame("time"=time, "status"=vitalStatus, "group"=geneExpStatus)
  surv_data <- Surv(data$time, data$status)
  surv_fit_groups <- survfit(surv_data ~ group, data=data)
  print(ggsurvplot(
    surv_fit_groups,
    conf.int = F,
    risk.table = TRUE,  #Nº de individuos
    xlab = "Time (years)",
    censor = T,
    data = data,
    title = gene_name,
    palette = c("#DC143C","#4682B4"),
    pval=T,
    legend.title=""))
}

dev.off()

#guarda no excel
Results_Excel <- cbind("HGNC"=rownames(fRes_sig_pc_genes), fRes_sig_pc_genes) #switch "...pc_genes" for "...MiRNA
Results_Excel<-Results_Excel[order(Results_Excel$Survival_adjPValue),]
write_xlsx(Results_Excel,"Significant_Genes.xlsx",)
write_xlsx(Results_Excel,"Significant_PC_Genes.xlsx",)
write_xlsx(Results_Excel,"Significant_Non_PC_Genes.xlsx",)


#Diferença significativa intersexo
which(finalResults_significant[,"Sex_adjPValue"]<0.05)

##############################Minimos p-Values##################################

sign_low <- finalResults_significant[which(finalResults_significant$Worst_Prognostic=="Low"),]
sign_high <- finalResults_significant[which(finalResults_significant$Worst_Prognostic=="High"),]

sign_low[which.min(sign_low$Survival_adjPValue),]
sign_high[which.min(sign_high$Survival_adjPValue),]

sign_low[which.min(sign_low$Survival_chisqPValue),]
sign_high[which.min(sign_high$Survival_chisqPValue),]

#########################Heatmap genes~cell type################################

library(ggplot2)
library(tidyverse)

load("Processed_Exp_Data.Rdata")
load("Survival_Final_Results_Significant.Rdata")

exp_significant <- data.frame()
for (gene in rownames(fRes_sig_pc_genes)){ #finalResults_significant
#for (gene in c85){ #c85 comes from the TE influence
    
  exp_significant<-rbind(exp_significant,logTPM_pc_genes[gene,])
#  exp_significant<-rbind(exp_significant,logTPM_non_pc_genes[gene,])
}

colnames(exp_significant)<-colnames(logTPM)
row.names(exp_significant)<-rownames(fRes_sig_pc_genes)
#row.names(exp_significant)<-c85


#Cell type fraction per patient
cell_fraction <- matrix(data=0, nrow = ncol(logTPM), ncol=10, dimnames=list(colnames(logTPM),c(unique(cells[,"Cell Type"]))))
for (patient in rownames(cell_fraction)){
  for (celltype in unique(cells$`Cell Type`)){
    cell_fraction[patient,celltype] <- cells[which(cells$Patient == substr(patient,1,12) & cells$`Cell Type` == celltype),"quanTIseq"]
  }
}

#correlation value and p-Value
cor_matrix <- cor(t(exp_significant), cell_fraction,method = "spearman")
cor_pval <- matrix(NA,nrow = nrow(exp_significant),ncol = ncol(cell_fraction),dimnames = list(rownames(exp_significant),colnames(cell_fraction)))
for (gene in rownames(exp_significant)) {
  for (celltype in colnames(cell_fraction)) {
    cor_pval[gene, celltype] <- cor.test(t(exp_significant[gene, ]),cell_fraction[, celltype],method = "spearman")$p.value #escolher o metodo
  }
}

colnames(cor_matrix)[6]<-"NK cells"
colnames(cor_pval)[6]<-"NK cells"
colnames(cor_matrix)[10]<-"Tregs"
colnames(cor_pval)[10]<-"Tregs"

#ajustar pvalue
cor_pvalue <- matrix(p.adjust(cor_pval, method = "fdr"),nrow = nrow(cor_pval),dimnames = dimnames(cor_pval))

#long versions
correlation <- as.data.frame(cor_matrix) %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    -gene,
    names_to = "cell_type",
    values_to = "cor")

pvalue <- as.data.frame(cor_pvalue) %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    -gene,
    names_to = "cell_type",
    values_to = "pvalue")

#clustering
gene_order <- hclust(dist(cor_matrix))$order
cell_order <- hclust(dist(t(cor_matrix)))$order


plot <- left_join(correlation, pvalue,by = c("gene", "cell_type"))
plot <- mutate(plot,sig = case_when(pvalue < 0.001 ~ "***",pvalue < 0.01  ~ "**",pvalue < 0.05  ~ "*",TRUE~ ""))

#Cluster no plot
plot$gene <- factor(plot$gene,levels = rownames(cor_matrix)[gene_order])
plot$cell_type <- factor(plot$cell_type,levels = colnames(cor_matrix)[cell_order])


heatmap<-ggplot(plot, aes(x = cell_type, y = gene, fill = cor)) +
  geom_tile() +
  labs(x="",y="")+
  geom_text(aes(label = sig), size = 3) + #asteriscos
  scale_fill_gradient2(low="#4682B4",mid = "white", high="#DC143C") +
  theme_minimal()+
  theme(
    axis.text.x = element_text(),
    panel.grid = element_blank() 
    )+
  coord_cartesian(expand = TRUE)

ggsave("Imagens/heatmap_pc_genesspearman.svg",plot = heatmap,width = 13,height = 12)
ggsave("Imagens/heatmap_non_pc_genes.svg",plot = heatmap,width = 13)


#########################Heatmap genes~genes####################################

library(ggplot2)
library(tidyverse)

load("Processed_Exp_Data.Rdata")
load("Survival_Final_Results_Significant.Rdata")

exp_significant <- data.frame()
for (gene in rownames(fRes_sig_pc_genes)){
   exp_significant<-rbind(exp_significant,logTPM_pc_genes[gene,])
}

colnames(exp_significant)<-colnames(logTPM)
row.names(exp_significant)<-rownames(fRes_sig_pc_genes)

exp_significant_miRNA <- data.frame()
for (gene in rownames(fRes_sig_MiRNA)){
  exp_significant_miRNA<-rbind(exp_significant_miRNA,logTPM_non_pc_genes[gene,])
}

colnames(exp_significant_miRNA)<-colnames(logTPM)
row.names(exp_significant_miRNA)<-rownames(fRes_sig_MiRNA)

#correlation value and p-Value
cor_matrix <- cor(t(exp_significant), t(exp_significant_miRNA),method = "spearman")
cor_pval <- matrix(NA,nrow = nrow(exp_significant),ncol = nrow(exp_significant_miRNA),dimnames = list(rownames(exp_significant),rownames(exp_significant_miRNA)))
for (gene in rownames(exp_significant)) {
  for (mirna in rownames(exp_significant_miRNA)) {
    cor_pval[gene, mirna] <- cor.test(t(exp_significant[gene, ]),t(exp_significant_miRNA[mirna,]))$p.value #escolher o metodo
  }
}

#ajustar pvalue
cor_pvalue <- matrix(p.adjust(cor_pval, method = "fdr"),nrow = nrow(cor_pval),dimnames = dimnames(cor_pval))

#long versions
correlation <- as.data.frame(cor_matrix) %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    -gene,
    names_to = "MiRNA",
    values_to = "cor")

pvalue <- as.data.frame(cor_pvalue) %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    -gene,
    names_to = "MiRNA",
    values_to = "pvalue")


gene_order <- hclust(dist(cor_matrix))$order
MiRNA_order <- hclust(dist(t(cor_matrix)))$order


plot <- left_join(correlation, pvalue,by = c("gene", "MiRNA"))
plot <- mutate(plot,sig = case_when(pvalue < 0.001 ~ "***",pvalue < 0.01  ~ "**",pvalue < 0.05  ~ "*",TRUE~ ""))


plot$gene <- factor(plot$gene,levels = rownames(cor_matrix)[gene_order])
plot$MiRNA <- factor(plot$MiRNA,levels = colnames(cor_matrix)[MiRNA_order])


heatmap<-ggplot(plot, aes(x = MiRNA, y = gene, fill = cor)) +
  geom_tile() +
  labs(x="",y="")+
  geom_text(aes(label = sig), size = 3) + #asteriscos
  scale_fill_gradient2(low="#4682B4",mid = "white", high="#DC143C") +
  theme_minimal()+
  theme(
    axis.text.x = element_text(),
    panel.grid = element_blank() 
  )+
  coord_cartesian(expand = TRUE)

ggsave("Imagens/heatmap_pcgenes_MiRNA.svg",plot = heatmap,width = 13,height = 12)
