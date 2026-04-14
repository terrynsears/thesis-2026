#### DE Calculation ####
library(DESeq2)
library(dplyr)

# for venns
library(VennDiagram)
library(grid)

#load in sample info
sample_info <- read.csv("C:/Users/zpl729/OneDrive - Corteva/2025 - Projects/School/abf3abf4fer4/OneDrive_1_7-24-2025/DESeq2 Analysis/sample_info_ordered.csv", row.names = 1, check.names = FALSE)
#cleaning up an outlier datapoint
sample_info <- sample_info[rownames(sample_info) != "R-f3/4-A4", , drop = FALSE]

#import reads
sample_reads <- read.csv("C:/Users/zpl729/OneDrive - Corteva/2025 - Projects/School/abf3abf4fer4/OneDrive_1_7-24-2025/DESeq2 Analysis/pivoted_cleaned.csv",row.names = 1, check.names = FALSE)
sample_reads <- round(sample_reads)
#cleaning up sample that is outlier
sample_reads <- sample_reads[, setdiff(names(sample_reads), "R-f3/4-A4"), drop = FALSE]
#checking that column names of the reads matches row name of the info - required for DEseq2
all(colnames(sample_reads) == rownames(sample_info))

#preparing data for DEseq
#setting factor levels
sample_info$Condition <- factor(sample_info$Condition)
sample_info$Batch <- factor(sample_info$Batch)
sample_info$Genotype <- factor(sample_info$Genotype)
sample_info$Tissue <- factor(sample_info$Tissue)


#DEseq2 analysis setup
#Design details:
#Condition: ABA, Control
#Batch: sets of 4 reps per sample A,B,C,D
#Genotype: 4 genotypes Col0(WT),fer4,abf3abf4,fer4abf3abf4
#Tissue: Leaf, Root
dds <- DESeqDataSetFromMatrix(countData = sample_reads,
                              colData = sample_info,
                              design = ~ Condition + Batch + Genotype + Tissue + Genotype:Condition + Genotype:Tissue + Genotype:Condition:Tissue)

#ensure correct reference levels
dds$Genotype <- relevel(dds$Genotype, ref = "Col0")
dds$Condition <- relevel(dds$Condition, ref = "Control")
dds$Tissue <- relevel(dds$Tissue, ref = "Root")
dds$Batch <- relevel(dds$Batch, ref = "A")

#run DESeq2
dds_complete <- DESeq(dds)

#shows number of genes that failed fitting, quality check
table(mcols(dds_complete)$betaConv)

#name of results to use in combination to pullout desired result data below
resultsNames(dds_complete)

#### Calculations for Genotype and Tissue under treatment ####
# Read in gene name file to add
gene_id <- read.csv("C:/Users/zpl729/OneDrive - Corteva/2025 - Projects/School/abf3abf4fer4/OneDrive_1_7-24-2025/gene_map.csv")
setwd("C:/Users/zpl729/OneDrive - Corteva/2025 - Projects/School/abf3abf4fer4/OneDrive_1_7-24-2025/DESeq2 Analysis/Results") # set working directory

#for Root
#in Col0 affect of treatment
col0_treatment_root <- results(dds_complete, name = "Condition_ABA_vs_Control")
col0_treatment_root <- as.data.frame(col0_treatment_root)
col0_treatment_root$AT <- rownames(col0_treatment_root)
col0_treatment_root <- left_join(col0_treatment_root, gene_id, by = "AT") # Join to add gene_name to data by AT
col0_treatment_root$significant <- with(col0_treatment_root, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
col0_treatment_root <- col0_treatment_root[order(col0_treatment_root$padj), ]
col0_treatment_root$direction <- ifelse(col0_treatment_root$log2FoldChange > 0, "up", "down")
write.csv(col0_treatment_root, file = "col0_treatment_root.csv")

#abf3abf4
res_abf3abf4_treatment_root <- results(dds_complete, contrast = list(c("Condition_ABA_vs_Control", "ConditionABA.Genotypeabf3abf4")))
res_abf3abf4_treatment_root <- as.data.frame(res_abf3abf4_treatment_root)
res_abf3abf4_treatment_root$AT <- rownames(res_abf3abf4_treatment_root)
res_abf3abf4_treatment_root <- left_join(res_abf3abf4_treatment_root, gene_id, by = "AT") # Join to add gene_name to data by AT
res_abf3abf4_treatment_root$significant <- with(res_abf3abf4_treatment_root, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
res_abf3abf4_treatment_root <- res_abf3abf4_treatment_root[order(res_abf3abf4_treatment_root$padj), ]
res_abf3abf4_treatment_root$direction <- ifelse(res_abf3abf4_treatment_root$log2FoldChange > 0, "up", "down")
write.csv(res_abf3abf4_treatment_root, file = "res_abf3abf4_treatment_root.csv")

#fer4
res_fer4_treatment_root <- results(dds_complete, contrast = list(c("Condition_ABA_vs_Control", "ConditionABA.Genotypefer4")))
res_fer4_treatment_root <- as.data.frame(res_fer4_treatment_root)
res_fer4_treatment_root$AT <- rownames(res_fer4_treatment_root)
res_fer4_treatment_root <- left_join(res_fer4_treatment_root, gene_id, by = "AT") # Join to add gene_name to data by AT
res_fer4_treatment_root$significant <- with(res_fer4_treatment_root, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
res_fer4_treatment_root <- res_fer4_treatment_root[order(res_fer4_treatment_root$padj), ]
res_fer4_treatment_root$direction <- ifelse(res_fer4_treatment_root$log2FoldChange > 0, "up", "down")
write.csv(res_fer4_treatment_root, file = "res_fer4_treatment_root.csv")

#fer4abf3abf4
res_fer4abf3abf4_treatment_root <- results(dds_complete, contrast = list(c("Condition_ABA_vs_Control", "ConditionABA.Genotypefer4abf3abf4")))
res_fer4abf3abf4_treatment_root <- as.data.frame(res_fer4abf3abf4_treatment_root)
res_fer4abf3abf4_treatment_root$AT <- rownames(res_fer4abf3abf4_treatment_root)
res_fer4abf3abf4_treatment_root <- left_join(res_fer4abf3abf4_treatment_root, gene_id, by = "AT") # Join to add gene_name to data by AT
res_fer4abf3abf4_treatment_root$significant <- with(res_fer4abf3abf4_treatment_root, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
res_fer4abf3abf4_treatment_root <- res_fer4abf3abf4_treatment_root[order(res_fer4abf3abf4_treatment_root$padj), ]
res_fer4abf3abf4_treatment_root$direction <- ifelse(res_fer4abf3abf4_treatment_root$log2FoldChange > 0, "up", "down")
write.csv(res_fer4abf3abf4_treatment_root, file = "res_fer4abf3abf4_treatment_root.csv")

#for Leaf
#in Col0 affect of treatment
col0_treatment_leaf <- results(dds_complete, contrast = list(c("Condition_ABA_vs_Control", "ConditionABA.GenotypeCol0.TissueLeaf")))
col0_treatment_leaf <- as.data.frame(col0_treatment_leaf)
col0_treatment_leaf$AT <- rownames(col0_treatment_leaf)
col0_treatment_leaf <- left_join(col0_treatment_leaf, gene_id, by = "AT") # Join to add gene_name to data by AT
col0_treatment_leaf$significant <- with(col0_treatment_leaf, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
col0_treatment_leaf <- col0_treatment_leaf[order(col0_treatment_leaf$padj), ]
col0_treatment_leaf$direction <- ifelse(col0_treatment_leaf$log2FoldChange > 0, "up", "down")
write.csv(col0_treatment_leaf, file = "col0_treatment_leaf.csv")

#abf3abf4
res_abf3abf4_treatment_leaf <- results(dds_complete, contrast = list(c("Condition_ABA_vs_Control",
                                                                       "ConditionABA.Genotypeabf3abf4",
                                                                       "ConditionABA.GenotypeCol0.TissueLeaf",
                                                                       "ConditionABA.Genotypeabf3abf4.TissueLeaf")))
res_abf3abf4_treatment_leaf <- as.data.frame(res_abf3abf4_treatment_leaf)
res_abf3abf4_treatment_leaf <- as.data.frame(res_abf3abf4_treatment_leaf)
res_abf3abf4_treatment_leaf$AT <- rownames(res_abf3abf4_treatment_leaf)
res_abf3abf4_treatment_leaf <- left_join(res_abf3abf4_treatment_leaf, gene_id, by = "AT") # Join to add gene_name to data by AT
res_abf3abf4_treatment_leaf$significant <- with(res_abf3abf4_treatment_leaf, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
res_abf3abf4_treatment_leaf <- res_abf3abf4_treatment_leaf[order(res_abf3abf4_treatment_leaf$padj), ]
res_abf3abf4_treatment_leaf$direction <- ifelse(res_abf3abf4_treatment_leaf$log2FoldChange > 0, "up", "down")
write.csv(res_abf3abf4_treatment_leaf, file = "res_abf3abf4_treatment_leaf.csv")

#fer4
res_fer4_treatment_leaf <- results(dds_complete, contrast = list(c("Condition_ABA_vs_Control",
                                                                   "ConditionABA.Genotypefer4",
                                                                   "ConditionABA.GenotypeCol0.TissueLeaf",
                                                                   "ConditionABA.Genotypefer4.TissueLeaf")))
res_fer4_treatment_leaf <- as.data.frame(res_fer4_treatment_leaf)
res_fer4_treatment_leaf <- as.data.frame(res_fer4_treatment_leaf)
res_fer4_treatment_leaf$AT <- rownames(res_fer4_treatment_leaf)
res_fer4_treatment_leaf <- left_join(res_fer4_treatment_leaf, gene_id, by = "AT") # Join to add gene_name to data by AT
res_fer4_treatment_leaf$significant <- with(res_fer4_treatment_leaf, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
res_fer4_treatment_leaf <- res_fer4_treatment_leaf[order(res_fer4_treatment_leaf$padj), ]
res_fer4_treatment_leaf$direction <- ifelse(res_fer4_treatment_leaf$log2FoldChange > 0, "up", "down")
write.csv(res_fer4_treatment_leaf, file = "res_fer4_treatment_leaf.csv")


#fer4abf3abf4
res_fer4abf3abf4_treatment_leaf <- results(dds_complete, contrast = list(c("Condition_ABA_vs_Control",
                                                                           "ConditionABA.Genotypefer4abf3abf4",
                                                                           "ConditionABA.GenotypeCol0.TissueLeaf",
                                                                           "ConditionABA.Genotypefer4abf3abf4.TissueLeaf")))
res_fer4abf3abf4_treatment_leaf <- as.data.frame(res_fer4abf3abf4_treatment_leaf)
res_fer4abf3abf4_treatment_leaf <- as.data.frame(res_fer4abf3abf4_treatment_leaf)
res_fer4abf3abf4_treatment_leaf$AT <- rownames(res_fer4abf3abf4_treatment_leaf)
res_fer4abf3abf4_treatment_leaf <- left_join(res_fer4abf3abf4_treatment_leaf, gene_id, by = "AT") # Join to add gene_name to data by AT
res_fer4abf3abf4_treatment_leaf$significant <- with(res_fer4abf3abf4_treatment_leaf, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
res_fer4abf3abf4_treatment_leaf <- res_fer4abf3abf4_treatment_leaf[order(res_fer4abf3abf4_treatment_leaf$padj), ]
res_fer4abf3abf4_treatment_leaf$direction <- ifelse(res_fer4abf3abf4_treatment_leaf$log2FoldChange > 0, "up", "down")
write.csv(res_fer4abf3abf4_treatment_leaf, file = "res_fer4abf3abf4_treatment_leaf.csv")

#### Comparing WT to other genotypes ####
#comparing WT to all others
#### Control ####
#fer4
#root
control_col0_v_control_fer4_root <- results(dds_complete, contrast = list(c("Genotype_fer4_vs_Col0")))
control_col0_v_control_fer4_root <- as.data.frame(control_col0_v_control_fer4_root)
control_col0_v_control_fer4_root$AT <- rownames(control_col0_v_control_fer4_root)
control_col0_v_control_fer4_root <- left_join(control_col0_v_control_fer4_root, gene_id, by = "AT") # Join to add gene_name to data by AT
control_col0_v_control_fer4_root$significant <- with(control_col0_v_control_fer4_root, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
control_col0_v_control_fer4_root <- control_col0_v_control_fer4_root[order(control_col0_v_control_fer4_root$padj), ]
control_col0_v_control_fer4_root$direction <- ifelse(control_col0_v_control_fer4_root$log2FoldChange > 0, "up", "down")
write.csv(control_col0_v_control_fer4_root, file = "control_col0_v_control_fer4_root.csv")
#leaf
control_col0_v_control_fer4_leaf <- results(dds_complete, contrast = list(c("Genotype_fer4_vs_Col0",
                                                                            "Genotypefer4.TissueLeaf")))
control_col0_v_control_fer4_leaf <- as.data.frame(control_col0_v_control_fer4_leaf)
control_col0_v_control_fer4_leaf$AT <- rownames(control_col0_v_control_fer4_leaf)
control_col0_v_control_fer4_leaf <- left_join(control_col0_v_control_fer4_leaf, gene_id, by = "AT") # Join to add gene_name to data by AT
control_col0_v_control_fer4_leaf$significant <- with(control_col0_v_control_fer4_leaf, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
control_col0_v_control_fer4_leaf <- control_col0_v_control_fer4_leaf[order(control_col0_v_control_fer4_leaf$padj), ]
control_col0_v_control_fer4_leaf$direction <- ifelse(control_col0_v_control_fer4_leaf$log2FoldChange > 0, "up", "down")
write.csv(control_col0_v_control_fer4_leaf, file = "control_col0_v_control_fer4_leaf.csv")

#abf3abf4
#root
control_col0_v_control_abf3abf4_root <- results(dds_complete, contrast = list(c("Genotype_abf3abf4_vs_Col0")))
control_col0_v_control_abf3abf4_root <- as.data.frame(control_col0_v_control_abf3abf4_root)
control_col0_v_control_abf3abf4_root$AT <- rownames(control_col0_v_control_abf3abf4_root)
control_col0_v_control_abf3abf4_root <- left_join(control_col0_v_control_abf3abf4_root, gene_id, by = "AT") # Join to add gene_name to data by AT
control_col0_v_control_abf3abf4_root$significant <- with(control_col0_v_control_abf3abf4_root, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
control_col0_v_control_abf3abf4_root <- control_col0_v_control_abf3abf4_root[order(control_col0_v_control_abf3abf4_root$padj), ]
control_col0_v_control_abf3abf4_root$direction <- ifelse(control_col0_v_control_abf3abf4_root$log2FoldChange > 0, "up", "down")
write.csv(control_col0_v_control_abf3abf4_root, file = "control_col0_v_control_abf3abf4_root.csv")
#leaf
control_col0_v_control_abf3abf4_leaf <- results(dds_complete, contrast = list(c("Genotype_abf3abf4_vs_Col0",
                                                                                "Genotypeabf3abf4.TissueLeaf")))
control_col0_v_control_abf3abf4_leaf <- as.data.frame(control_col0_v_control_abf3abf4_leaf)
control_col0_v_control_abf3abf4_leaf$AT <- rownames(control_col0_v_control_abf3abf4_leaf)
control_col0_v_control_abf3abf4_leaf <- left_join(control_col0_v_control_abf3abf4_leaf, gene_id, by = "AT") # Join to add gene_name to data by AT
control_col0_v_control_abf3abf4_leaf$significant <- with(control_col0_v_control_abf3abf4_leaf, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
control_col0_v_control_abf3abf4_leaf <- control_col0_v_control_abf3abf4_leaf[order(control_col0_v_control_abf3abf4_leaf$padj), ]
control_col0_v_control_abf3abf4_leaf$direction <- ifelse(control_col0_v_control_abf3abf4_leaf$log2FoldChange > 0, "up", "down")
write.csv(control_col0_v_control_abf3abf4_leaf, file = "control_col0_v_control_abf3abf4_leaf.csv")

#fer4abf3abf4
#root
control_col0_v_control_fer4abf3abf4_root <- results(dds_complete, contrast = list(c("Genotype_fer4abf3abf4_vs_Col0")))
control_col0_v_control_fer4abf3abf4_root <- as.data.frame(control_col0_v_control_fer4abf3abf4_root)
control_col0_v_control_fer4abf3abf4_root$AT <- rownames(control_col0_v_control_fer4abf3abf4_root)
control_col0_v_control_fer4abf3abf4_root <- left_join(control_col0_v_control_fer4abf3abf4_root, gene_id, by = "AT") # Join to add gene_name to data by AT
control_col0_v_control_fer4abf3abf4_root$significant <- with(control_col0_v_control_fer4abf3abf4_root, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
control_col0_v_control_fer4abf3abf4_root <- control_col0_v_control_fer4abf3abf4_root[order(control_col0_v_control_fer4abf3abf4_root$padj), ]
control_col0_v_control_fer4abf3abf4_root$direction <- ifelse(control_col0_v_control_fer4abf3abf4_root$log2FoldChange > 0, "up", "down")
write.csv(control_col0_v_control_fer4abf3abf4_root, file = "control_col0_v_control_fer4abf3abf4_root.csv")
#leaf
control_col0_v_control_fer4abf3abf4_leaf <- results(dds_complete, contrast = list(c("Genotype_fer4abf3abf4_vs_Col0",
                                                                                    "Genotypefer4abf3abf4.TissueLeaf")))
control_col0_v_control_fer4abf3abf4_leaf <- as.data.frame(control_col0_v_control_fer4abf3abf4_leaf)
control_col0_v_control_fer4abf3abf4_leaf$AT <- rownames(control_col0_v_control_fer4abf3abf4_leaf)
control_col0_v_control_fer4abf3abf4_leaf <- left_join(control_col0_v_control_fer4abf3abf4_leaf, gene_id, by = "AT") # Join to add gene_name to data by AT
control_col0_v_control_fer4abf3abf4_leaf$significant <- with(control_col0_v_control_fer4abf3abf4_leaf, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
control_col0_v_control_fer4abf3abf4_leaf <- control_col0_v_control_fer4abf3abf4_leaf[order(control_col0_v_control_fer4abf3abf4_leaf$padj), ]
control_col0_v_control_fer4abf3abf4_leaf$direction <- ifelse(control_col0_v_control_fer4abf3abf4_leaf$log2FoldChange > 0, "up", "down")
write.csv(control_col0_v_control_fer4abf3abf4_leaf, file = "control_col0_v_control_fer4abf3abf4_leaf.csv")


#### ABA ####
#fer4
#root
ABA_col0_v_ABA_fer4_root <- results(dds_complete, contrast = list(c("Genotype_fer4_vs_Col0",
                                                                    "ConditionABA.Genotypefer4")))
ABA_col0_v_ABA_fer4_root <- as.data.frame(ABA_col0_v_ABA_fer4_root)
ABA_col0_v_ABA_fer4_root$AT <- rownames(ABA_col0_v_ABA_fer4_root)
ABA_col0_v_ABA_fer4_root <- left_join(ABA_col0_v_ABA_fer4_root, gene_id, by = "AT") # Join to add gene_name to data by AT
ABA_col0_v_ABA_fer4_root$significant <- with(ABA_col0_v_ABA_fer4_root, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
ABA_col0_v_ABA_fer4_root <- ABA_col0_v_ABA_fer4_root[order(ABA_col0_v_ABA_fer4_root$padj), ]
ABA_col0_v_ABA_fer4_root$direction <- ifelse(ABA_col0_v_ABA_fer4_root$log2FoldChange > 0, "up", "down")
write.csv(ABA_col0_v_ABA_fer4_root, file = "ABA_col0_v_ABA_fer4_root.csv")
#leaf
ABA_col0_v_ABA_fer4_leaf <- results(dds_complete, contrast = list(c("Genotype_fer4_vs_Col0",
                                                                    "ConditionABA.Genotypefer4",
                                                                    "Genotypefer4.TissueLeaf",
                                                                    "ConditionABA.Genotypefer4.TissueLeaf")))
ABA_col0_v_ABA_fer4_leaf <- as.data.frame(ABA_col0_v_ABA_fer4_leaf)
ABA_col0_v_ABA_fer4_leaf$AT <- rownames(ABA_col0_v_ABA_fer4_leaf)
ABA_col0_v_ABA_fer4_leaf <- left_join(ABA_col0_v_ABA_fer4_leaf, gene_id, by = "AT") # Join to add gene_name to data by AT
ABA_col0_v_ABA_fer4_leaf$significant <- with(ABA_col0_v_ABA_fer4_leaf, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
ABA_col0_v_ABA_fer4_leaf <- ABA_col0_v_ABA_fer4_leaf[order(ABA_col0_v_ABA_fer4_leaf$padj), ]
ABA_col0_v_ABA_fer4_leaf$direction <- ifelse(ABA_col0_v_ABA_fer4_leaf$log2FoldChange > 0, "up", "down")
write.csv(ABA_col0_v_ABA_fer4_leaf, file = "ABA_col0_v_ABA_fer4_leaf.csv")

#abf3abf4
#root
ABA_col0_v_ABA_abf3abf4_root <- results(dds_complete, contrast = list(c("Genotype_abf3abf4_vs_Col0",
                                                                        "ConditionABA.Genotypeabf3abf4")))
ABA_col0_v_ABA_abf3abf4_root <- as.data.frame(ABA_col0_v_ABA_abf3abf4_root)
ABA_col0_v_ABA_abf3abf4_root$AT <- rownames(ABA_col0_v_ABA_abf3abf4_root)
ABA_col0_v_ABA_abf3abf4_root <- left_join(ABA_col0_v_ABA_abf3abf4_root, gene_id, by = "AT") # Join to add gene_name to data by AT
ABA_col0_v_ABA_abf3abf4_root$significant <- with(ABA_col0_v_ABA_abf3abf4_root, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
ABA_col0_v_ABA_abf3abf4_root <- ABA_col0_v_ABA_abf3abf4_root[order(ABA_col0_v_ABA_abf3abf4_root$padj), ]
ABA_col0_v_ABA_abf3abf4_root$direction <- ifelse(ABA_col0_v_ABA_abf3abf4_root$log2FoldChange > 0, "up", "down")
write.csv(ABA_col0_v_ABA_abf3abf4_root, file = "ABA_col0_v_ABA_abf3abf4_root.csv")
#leaf
ABA_col0_v_ABA_abf3abf4_leaf <- results(dds_complete, contrast = list(c("Genotype_abf3abf4_vs_Col0",
                                                                        "ConditionABA.Genotypeabf3abf4",
                                                                        "Genotypeabf3abf4.TissueLeaf",
                                                                        "ConditionABA.Genotypeabf3abf4.TissueLeaf")))
ABA_col0_v_ABA_abf3abf4_leaf <- as.data.frame(ABA_col0_v_ABA_abf3abf4_leaf)
ABA_col0_v_ABA_abf3abf4_leaf$AT <- rownames(ABA_col0_v_ABA_abf3abf4_leaf)
ABA_col0_v_ABA_abf3abf4_leaf <- left_join(ABA_col0_v_ABA_abf3abf4_leaf, gene_id, by = "AT") # Join to add gene_name to data by AT
ABA_col0_v_ABA_abf3abf4_leaf$significant <- with(ABA_col0_v_ABA_abf3abf4_leaf, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
ABA_col0_v_ABA_abf3abf4_leaf <- ABA_col0_v_ABA_abf3abf4_leaf[order(ABA_col0_v_ABA_abf3abf4_leaf$padj), ]
ABA_col0_v_ABA_abf3abf4_leaf$direction <- ifelse(ABA_col0_v_ABA_abf3abf4_leaf$log2FoldChange > 0, "up", "down")
write.csv(ABA_col0_v_ABA_abf3abf4_leaf, file = "ABA_col0_v_ABA_abf3abf4_leaf.csv")

#fer4abf3abf4
#root
ABA_col0_v_ABA_fer4abf3abf4_root <- results(dds_complete, contrast = list(c("Genotype_fer4abf3abf4_vs_Col0",
                                                                            "ConditionABA.Genotypefer4abf3abf4")))
ABA_col0_v_ABA_fer4abf3abf4_root <- as.data.frame(ABA_col0_v_ABA_fer4abf3abf4_root)
ABA_col0_v_ABA_fer4abf3abf4_root$AT <- rownames(ABA_col0_v_ABA_fer4abf3abf4_root)
ABA_col0_v_ABA_fer4abf3abf4_root <- left_join(ABA_col0_v_ABA_fer4abf3abf4_root, gene_id, by = "AT") # Join to add gene_name to data by AT
ABA_col0_v_ABA_fer4abf3abf4_root$significant <- with(ABA_col0_v_ABA_fer4abf3abf4_root, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
ABA_col0_v_ABA_fer4abf3abf4_root <- ABA_col0_v_ABA_fer4abf3abf4_root[order(ABA_col0_v_ABA_fer4abf3abf4_root$padj), ]
ABA_col0_v_ABA_fer4abf3abf4_root$direction <- ifelse(ABA_col0_v_ABA_fer4abf3abf4_root$log2FoldChange > 0, "up", "down")
write.csv(ABA_col0_v_ABA_fer4abf3abf4_root, file = "ABA_col0_v_ABA_fer4abf3abf4_root.csv")
#leaf
ABA_col0_v_ABA_fer4abf3abf4_leaf <- results(dds_complete, contrast = list(c("Genotype_fer4abf3abf4_vs_Col0",
                                                                            "ConditionABA.Genotypefer4abf3abf4",
                                                                            "Genotypefer4abf3abf4.TissueLeaf",
                                                                            "ConditionABA.Genotypefer4abf3abf4.TissueLeaf")))
ABA_col0_v_ABA_fer4abf3abf4_leaf <- as.data.frame(ABA_col0_v_ABA_fer4abf3abf4_leaf)
ABA_col0_v_ABA_fer4abf3abf4_leaf$AT <- rownames(ABA_col0_v_ABA_fer4abf3abf4_leaf)
ABA_col0_v_ABA_fer4abf3abf4_leaf <- left_join(ABA_col0_v_ABA_fer4abf3abf4_leaf, gene_id, by = "AT") # Join to add gene_name to data by AT
ABA_col0_v_ABA_fer4abf3abf4_leaf$significant <- with(ABA_col0_v_ABA_fer4abf3abf4_leaf, padj < 0.05 & abs(log2FoldChange) > 1) #mark if significant or not
ABA_col0_v_ABA_fer4abf3abf4_leaf <- ABA_col0_v_ABA_fer4abf3abf4_leaf[order(ABA_col0_v_ABA_fer4abf3abf4_leaf$padj), ]
ABA_col0_v_ABA_fer4abf3abf4_leaf$direction <- ifelse(ABA_col0_v_ABA_fer4abf3abf4_leaf$log2FoldChange > 0, "up", "down")
write.csv(ABA_col0_v_ABA_fer4abf3abf4_leaf, file = "ABA_col0_v_ABA_fer4abf3abf4_leaf.csv")

#### Up_Down_Reg_Objects ####
#control
#fer4
#root
control_col0_v_control_fer4_root_sig <- subset(control_col0_v_control_fer4_root, significant == "TRUE")
control_col0_v_control_fer4_root_up <- subset(control_col0_v_control_fer4_root_sig, log2FoldChange > 0)
control_col0_v_control_fer4_root_down <- subset(control_col0_v_control_fer4_root_sig, log2FoldChange < 0)
#leaf
control_col0_v_control_fer4_leaf_sig <- subset(control_col0_v_control_fer4_leaf, significant == "TRUE")
control_col0_v_control_fer4_leaf_up <- subset(control_col0_v_control_fer4_leaf_sig, log2FoldChange > 0)
control_col0_v_control_fer4_leaf_down <- subset(control_col0_v_control_fer4_leaf_sig, log2FoldChange < 0)
#abf3abf4
#root
control_col0_v_control_abf3abf4_root_sig <- subset(control_col0_v_control_abf3abf4_root, significant == "TRUE")
control_col0_v_control_abf3abf4_root_up <- subset(control_col0_v_control_abf3abf4_root_sig, log2FoldChange > 0)
control_col0_v_control_abf3abf4_root_down <- subset(control_col0_v_control_abf3abf4_root_sig, log2FoldChange < 0)
#leaf
control_col0_v_control_abf3abf4_leaf_sig <- subset(control_col0_v_control_abf3abf4_leaf, significant == "TRUE")
control_col0_v_control_abf3abf4_leaf_up <- subset(control_col0_v_control_abf3abf4_leaf_sig, log2FoldChange > 0)
control_col0_v_control_abf3abf4_leaf_down <- subset(control_col0_v_control_abf3abf4_leaf_sig, log2FoldChange < 0)
#fer4abf3abf4
#root
control_col0_v_control_fer4abf3abf4_root_sig <- subset(control_col0_v_control_fer4abf3abf4_root, significant == "TRUE")
control_col0_v_control_fer4abf3abf4_root_up <- subset(control_col0_v_control_fer4abf3abf4_root_sig, log2FoldChange > 0)
control_col0_v_control_fer4abf3abf4_root_down <- subset(control_col0_v_control_fer4abf3abf4_root_sig, log2FoldChange < 0)
#leaf
control_col0_v_control_fer4abf3abf4_leaf_sig <- subset(control_col0_v_control_fer4abf3abf4_leaf, significant == "TRUE")
control_col0_v_control_fer4abf3abf4_leaf_up <- subset(control_col0_v_control_fer4abf3abf4_leaf_sig, log2FoldChange > 0)
control_col0_v_control_fer4abf3abf4_leaf_down <- subset(control_col0_v_control_fer4abf3abf4_leaf_sig, log2FoldChange < 0)

#ABA
#fer4
#root
ABA_col0_v_ABA_fer4_root_sig <- subset(ABA_col0_v_ABA_fer4_root, significant == "TRUE")
ABA_col0_v_ABA_fer4_root_up <- subset(ABA_col0_v_ABA_fer4_root_sig, log2FoldChange > 0)
ABA_col0_v_ABA_fer4_root_down <- subset(ABA_col0_v_ABA_fer4_root_sig, log2FoldChange < 0)
#leaf
ABA_col0_v_ABA_fer4_leaf_sig <- subset(ABA_col0_v_ABA_fer4_leaf, significant == "TRUE")
ABA_col0_v_ABA_fer4_leaf_up <- subset(ABA_col0_v_ABA_fer4_leaf_sig, log2FoldChange > 0)
ABA_col0_v_ABA_fer4_leaf_down <- subset(ABA_col0_v_ABA_fer4_leaf_sig, log2FoldChange < 0)
#abf3abf4
#root
ABA_col0_v_ABA_abf3abf4_root_sig <- subset(ABA_col0_v_ABA_abf3abf4_root, significant == "TRUE")
ABA_col0_v_ABA_abf3abf4_root_up <- subset(ABA_col0_v_ABA_abf3abf4_root_sig, log2FoldChange > 0)
ABA_col0_v_ABA_abf3abf4_root_down <- subset(ABA_col0_v_ABA_abf3abf4_root_sig, log2FoldChange < 0)
#leaf
ABA_col0_v_ABA_abf3abf4_leaf_sig <- subset(ABA_col0_v_ABA_abf3abf4_leaf, significant == "TRUE")
ABA_col0_v_ABA_abf3abf4_leaf_up <- subset(ABA_col0_v_ABA_abf3abf4_leaf_sig, log2FoldChange > 0)
ABA_col0_v_ABA_abf3abf4_leaf_down <- subset(ABA_col0_v_ABA_abf3abf4_leaf_sig, log2FoldChange < 0)
#fer4abf3abf4
#root
ABA_col0_v_ABA_fer4abf3abf4_root_sig <- subset(ABA_col0_v_ABA_fer4abf3abf4_root, significant == "TRUE")
ABA_col0_v_ABA_fer4abf3abf4_root_up <- subset(ABA_col0_v_ABA_fer4abf3abf4_root_sig, log2FoldChange > 0)
ABA_col0_v_ABA_fer4abf3abf4_root_down <- subset(ABA_col0_v_ABA_fer4abf3abf4_root_sig, log2FoldChange < 0)
#leaf
ABA_col0_v_ABA_fer4abf3abf4_leaf_sig <- subset(ABA_col0_v_ABA_fer4abf3abf4_leaf, significant == "TRUE")
ABA_col0_v_ABA_fer4abf3abf4_leaf_up <- subset(ABA_col0_v_ABA_fer4abf3abf4_leaf_sig, log2FoldChange > 0)
ABA_col0_v_ABA_fer4abf3abf4_leaf_down <- subset(ABA_col0_v_ABA_fer4abf3abf4_leaf_sig, log2FoldChange < 0)


#### Beyond this point, the purpose is for plot generation
#### PCA ####
#preping data
vsd <- vst(dds_complete, blind = TRUE) #normilizing
pcaData <- plotPCA(vsd, intgroup = c("Condition", "Genotype", 'Tissue'), returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))

library(ggplot2)

p_root <- ggplot(pcaData, aes(PC1, PC2,
                              shape = Genotype,
                              fill = Condition,
                              color = Tissue)) +   # border color
  geom_point(size = 4, stroke = 1.5) +  # stroke = border thickness
  scale_shape_manual(values = c(
    "Col0" = 21,
    "abf3abf4" = 22,
    "fer4" = 23,
    "fer4abf3abf4" = 24
  )) +
  scale_color_manual(values = c(
    "Root" = "red",
    "Leaf" = "black"
  )) + 
  scale_fill_manual(values = c(
    "Control" = "white",
    "ABA" = "lightblue"
  )) +
  guides(
    color = guide_legend(override.aes = list(shape = 21, fill = NA)),
    fill  = guide_legend(override.aes = list(shape = 21))
  ) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA plot by Tissue (border), Condition (fill), Genotype (shape)") +
  theme_minimal(base_size = 14)
# Save the 'p_root' plot to a PNG file
ggsave(
  filename = "PCA/PCA_All_Samples.png",
  plot = p_root,
  width = 8,        # width of the plot in inches
  height = 6,       # height of the plot in inches
  dpi = 300 ,
  bg = "white"        # resolution in dots per inch (publication quality)
)

#only root data
dds_root <- dds_complete[, dds_complete$Tissue == "Root"]
# Important: Remove any genes that now have zero counts across all remaining samples
dds_root <- dds_root[rowSums(counts(dds_root)) > 0, ]
vsd_root <- vst(dds_root, blind = TRUE)

# Calculate PCA data for the ROOT subset
pcaData_root <- plotPCA(vsd_root, intgroup = c("Condition", "Genotype"), returnData = TRUE)
percentVar_root <- round(100 * attr(pcaData_root, "percentVar"))
p_root <- ggplot(pcaData_root, aes(PC1, PC2,
                                   shape = Genotype,
                                   fill = Condition)) +   # border color
  geom_point(size = 4, stroke = 1.5) +  # stroke = border thickness
  scale_shape_manual(values = c(
    "Col0" = 21,
    "abf3abf4" = 22,
    "fer4" = 23,
    "fer4abf3abf4" = 24
  )) + 
  scale_fill_manual(values = c(
    "Control" = "white",
    "ABA" = "lightblue"
  )) +
  guides(
    color = guide_legend(override.aes = list(shape = 21, fill = NA)),
    fill  = guide_legend(override.aes = list(shape = 21))
  ) +
  xlab(paste0("PC1: ", percentVar_root[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar_root[2], "% variance")) +
  ggtitle("PCA plot for Root by Condition (fill) and Genotype (shape)") +
  theme_minimal(base_size = 14)
# Save the 'p_root' plot to a PNG file
ggsave(
  filename = "PCA/PCA_Root_Samples.png",
  plot = p_root,
  width = 8,        # width of the plot in inches
  height = 6,       # height of the plot in inches
  dpi = 300,
  bg = "white"         # resolution in dots per inch (publication quality)
)


#only leaf data
dds_leaf <- dds_complete[, dds_complete$Tissue == "Leaf"]
# Important: Remove any genes that now have zero counts across all remaining samples
dds_leaf <- dds_leaf[rowSums(counts(dds_leaf)) > 0, ]
vsd_leaf <- vst(dds_leaf, blind = TRUE)

# Calculate PCA data for the ROOT subset
pcaData_leaf <- plotPCA(vsd_leaf, intgroup = c("Condition", "Genotype"), returnData = TRUE)
percentVar_leaf <- round(100 * attr(pcaData_leaf, "percentVar"))
p_root <- ggplot(pcaData_leaf, aes(PC1, PC2,
                                   shape = Genotype,
                                   fill = Condition)) +   # border color
  geom_point(size = 4, stroke = 1.5) +  # stroke = border thickness
  scale_shape_manual(values = c(
    "Col0" = 21,
    "abf3abf4" = 22,
    "fer4" = 23,
    "fer4abf3abf4" = 24
  )) + 
  scale_fill_manual(values = c(
    "Control" = "white",
    "ABA" = "lightblue"
  )) +
  guides(
    color = guide_legend(override.aes = list(shape = 21, fill = NA)),
    fill  = guide_legend(override.aes = list(shape = 21))
  ) +
  xlab(paste0("PC1: ", percentVar_leaf[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar_leaf[2], "% variance")) +
  ggtitle("PCA plot for Leaf by Condition (fill) and Genotype (shape)") +
  theme_minimal(base_size = 14)
# Save the 'p_root' plot to a PNG file
ggsave(
  filename = "PCA/PCA_Leaf_Samples.png",
  plot = p_root,
  width = 8,        # width of the plot in inches
  height = 6,       # height of the plot in inches
  dpi = 300,
  bg = "white"         # resolution in dots per inch (publication quality)
)

#### Heatmap ####
library(edgeR) #for cpm
library(pheatmap) #plots heatmaps
library(RColorBrewer)#for coloring plots nicely
cpm_data <-cpm(sample_reads) #counts per million, transposed, normalized readcounts

#heatmap plot with log transformed normalized counts
#just root UP
desired_sample_order <- c("R-WT-M1", "R-WT-M2", "R-WT-M3", "R-WT-M4","R-WT-A1", "R-WT-A2", "R-WT-A3", "R-WT-A4",  
                          "R-3/4-M1", "R-3/4-M2", "R-3/4-M3", "R-3/4-M4", "R-3/4-A1", "R-3/4-A2", "R-3/4-A3", "R-3/4-A4",
                          "R-f-M1", "R-f-M2", "R-f-M3", "R-f-M4", "R-f-A1", "R-f-A2", "R-f-A3", "R-f-A4", 
                          "R-f3/4-M1", "R-f3/4-M2", "R-f3/4-M3", "R-f3/4-M4","R-f3/4-A1", "R-f3/4-A2", "R-f3/4-A3")
#Calculate variance
sample_reads_roots = sample_reads[, desired_sample_order] # just roots samples
cpm_data_root <-cpm(sample_reads_roots) #counts per million, transposed, normilized readcounts
#determining what genes to graph
#for this we want the ABA responsive genes (upregulated by ABA)
filtered_gene_df <- col0_treatment_root[col0_treatment_root$direction == "up" & col0_treatment_root$padj < 0.05, ]
filtered_gene_df <- filtered_gene_df[filtered_gene_df$padj != 'NA', ]

#desired genes
top_genes <- as.character(filtered_gene_df$AT)
top_genes <- top_genes[top_genes %in% rownames(cpm_data_root)]
top_genes_data <- cpm_data_root[top_genes, ] #subsample
top_genes_data <- top_genes_data[, desired_sample_order] #reordering
colors <- colorRampPalette(c("blue", "white", "red"))(100)

#plot
ph <- pheatmap(top_genes_data,
         scale = "row",
         cluster_rows = TRUE,           
         cluster_cols = FALSE,           
         show_rownames = FALSE,
         fontsize_row = 6,
         color = colors)


# investigating specific clusters to see paterns
row_clusters <- cutree(ph$tree_row, k = 7)
table(row_clusters)
pheatmap(top_genes_data,
         scale = "row",
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         cutree_rows = 7,
         show_rownames = FALSE,
         fontsize_row = 6,
         color = colors)

row_clusters <- cutree(ph$tree_row, k = 7)
# Put genes in the same order they appear on the heatmap
ordered_genes <- rownames(top_genes_data)[ph$tree_row$order]
ordered_clusters <- row_clusters[ph$tree_row$order]
# Make a table you can inspect
cluster_table <- data.frame(
  row_position = seq_along(ordered_genes),
  gene = ordered_genes,
  cluster = ordered_clusters
)
# see where each cluster starts and ends in plot order
rle_out <- rle(ordered_clusters)
data.frame(
  cluster = rle_out$values,
  size = rle_out$lengths,
  start_row = c(1, head(cumsum(rle_out$lengths) + 1, -1)),
  end_row = cumsum(rle_out$lengths)
)

# Pull one cluster in the SAME order it appears on the heatmap
root_up_for_go <- cluster_table$gene[cluster_table$cluster == 4]
# Save full ordered table if you want to inspect it in Excel
#write.csv(cluster_table, "heatmap_gene_order.csv", row.names = FALSE)

# Save just cluster 4
#write.csv(data.frame(gene = cluster4_genes), "cluster4_genes.csv", row.names = FALSE)

#just root DOWN
filtered_gene_df <- col0_treatment_root[col0_treatment_root$direction == "down" & col0_treatment_root$padj < 0.05, ]
filtered_gene_df <- filtered_gene_df[filtered_gene_df$padj != 'NA', ]

#desired genes
top_genes <- as.character(filtered_gene_df$AT)
top_genes <- top_genes[top_genes %in% rownames(cpm_data_root)]
top_genes_data <- cpm_data_root[top_genes, ] #subsample
top_genes_data <- top_genes_data[, desired_sample_order] #reordering

#plot
ph <- pheatmap(top_genes_data,
         scale = "row",
         cluster_rows = TRUE,           
         cluster_cols = FALSE,           
         show_rownames = FALSE,
         fontsize_row = 6,
         color = colors)

# investigating specific clusters to see paterns
row_clusters <- cutree(ph$tree_row, k = 7)
table(row_clusters)
pheatmap(top_genes_data,
         scale = "row",
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         cutree_rows = 7,
         show_rownames = FALSE,
         fontsize_row = 6,
         color = colors)

row_clusters <- cutree(ph$tree_row, k = 7)
# Put genes in the same order they appear on the heatmap
ordered_genes <- rownames(top_genes_data)[ph$tree_row$order]
ordered_clusters <- row_clusters[ph$tree_row$order]
# Make a table you can inspect
cluster_table <- data.frame(
  row_position = seq_along(ordered_genes),
  gene = ordered_genes,
  cluster = ordered_clusters
)
# see where each cluster starts and ends in plot order
rle_out <- rle(ordered_clusters)
data.frame(
  cluster = rle_out$values,
  size = rle_out$lengths,
  start_row = c(1, head(cumsum(rle_out$lengths) + 1, -1)),
  end_row = cumsum(rle_out$lengths)
)
# Pull one cluster in the SAME order it appears on the heatmap
root_down_for_go <- cluster_table$gene[cluster_table$cluster == 5]



#just leaf UP
desired_sample_order <- c("L-WT-M1", "L-WT-M2", "L-WT-M3", "L-WT-M4","L-WT-A1", "L-WT-A2", "L-WT-A3", "L-WT-A4",  
                          "L-3/4-M1", "L-3/4-M2", "L-3/4-M3", "L-3/4-M4", "L-3/4-A1", "L-3/4-A2", "L-3/4-A3", "L-3/4-A4",
                          "L-f-M1", "L-f-M2", "L-f-M3", "L-f-M4", "L-f-A1", "L-f-A2", "L-f-A3", "L-f-A4", 
                          "L-f3/4-M1", "L-f3/4-M2", "L-f3/4-M3", "L-f3/4-M4","L-f3/4-A1", "L-f3/4-A2", "L-f3/4-A3", "L-f3/4-A4")
#Calculate variance
sample_reads_leaf = sample_reads[, desired_sample_order] # just roots samples
cpm_data_leaf <-cpm(sample_reads_leaf) #counts per million, transposed, normalized readcounts
#determining what genes to graph
#for this we want the ABA responsive genes (upregulated by ABA)
filtered_gene_df <- col0_treatment_leaf[col0_treatment_leaf$direction == "up" & col0_treatment_leaf$padj < 0.05, ]
filtered_gene_df <- filtered_gene_df[filtered_gene_df$padj != 'NA', ]

#desired genes
top_genes <- as.character(filtered_gene_df$AT)
top_genes <- top_genes[top_genes %in% rownames(cpm_data_leaf)]
top_genes_data <- cpm_data_leaf[top_genes, ] #subsample
top_genes_data <- top_genes_data[, desired_sample_order] #reordering

#plot
ph <- pheatmap(top_genes_data,
         scale = "row",
         cluster_rows = TRUE,           
         cluster_cols = FALSE,           
         show_rownames = FALSE,
         fontsize_row = 6,
         color = colors)


row_clusters <- cutree(ph$tree_row, k = 10)
table(row_clusters)
pheatmap(top_genes_data,
         scale = "row",
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         cutree_rows = 10,
         show_rownames = FALSE,
         fontsize_row = 6,
         color = colors)

row_clusters <- cutree(ph$tree_row, k = 10)
# Put genes in the same order they appear on the heatmap
ordered_genes <- rownames(top_genes_data)[ph$tree_row$order]
ordered_clusters <- row_clusters[ph$tree_row$order]
# Make a table you can inspect
cluster_table <- data.frame(
  row_position = seq_along(ordered_genes),
  gene = ordered_genes,
  cluster = ordered_clusters
)
# see where each cluster starts and ends in plot order
rle_out <- rle(ordered_clusters)
data.frame(
  cluster = rle_out$values,
  size = rle_out$lengths,
  start_row = c(1, head(cumsum(rle_out$lengths) + 1, -1)),
  end_row = cumsum(rle_out$lengths)
)
# Pull one cluster in the SAME order it appears on the heatmap
leaf_up_for_go <- cluster_table$gene[cluster_table$cluster == 5]



#just leaf DOWN
filtered_gene_df <- col0_treatment_leaf[col0_treatment_leaf$direction == "down" & col0_treatment_leaf$padj < 0.05, ]
filtered_gene_df <- filtered_gene_df[filtered_gene_df$padj != 'NA', ]

#desired genes
top_genes <- as.character(filtered_gene_df$AT)
top_genes <- top_genes[top_genes %in% rownames(cpm_data_leaf)]
top_genes_data <- cpm_data_leaf[top_genes, ] #subsample
top_genes_data <- top_genes_data[, desired_sample_order] #reordering

#plot
ph <- pheatmap(top_genes_data,
         scale = "row",
         cluster_rows = TRUE,           
         cluster_cols = FALSE,           
         show_rownames = FALSE,
         fontsize_row = 6,
         color = colors)

row_clusters <- cutree(ph$tree_row, k = 6)
table(row_clusters)
pheatmap(top_genes_data,
         scale = "row",
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         cutree_rows = 6,
         show_rownames = FALSE,
         fontsize_row = 6,
         color = colors)

row_clusters <- cutree(ph$tree_row, k = 6)
# Put genes in the same order they appear on the heatmap
ordered_genes <- rownames(top_genes_data)[ph$tree_row$order]
ordered_clusters <- row_clusters[ph$tree_row$order]
# Make a table you can inspect
cluster_table <- data.frame(
  row_position = seq_along(ordered_genes),
  gene = ordered_genes,
  cluster = ordered_clusters
)
# see where each cluster starts and ends in plot order
rle_out <- rle(ordered_clusters)
data.frame(
  cluster = rle_out$values,
  size = rle_out$lengths,
  start_row = c(1, head(cumsum(rle_out$lengths) + 1, -1)),
  end_row = cumsum(rle_out$lengths)
)
# Pull one cluster in the SAME order it appears on the heatmap
leaf_down_for_go <- cluster_table$gene[cluster_table$cluster %in% c(5, 6)]

#### Prepping Gene Lists ####
#Significantly DE gene lists in this given conditions:
#Control v Treatment in Genotypes
#Root
#Col0
#Up
CvT_Col0_R_up <- col0_treatment_root[col0_treatment_root$direction == "up" &
                                       col0_treatment_root$padj < 0.05 & 
                                       !is.na(col0_treatment_root$padj), ]
CvT_Col0_R_up <- as.character(CvT_Col0_R_up$AT) #desired gene list
#Down
CvT_Col0_R_down <- col0_treatment_root[col0_treatment_root$direction == "down" &
                                         col0_treatment_root$padj < 0.05& 
                                         !is.na(col0_treatment_root$padj), ]
CvT_Col0_R_down <- as.character(CvT_Col0_R_down$AT) #desired gene list
#abf34
#Up
CvT_abf34_R_up <- res_abf3abf4_treatment_root[res_abf3abf4_treatment_root$direction == "up" &
                                                res_abf3abf4_treatment_root$padj < 0.05& 
                                                !is.na(res_abf3abf4_treatment_root$padj), ]
CvT_abf34_R_up <- as.character(CvT_abf34_R_up$AT) #desired gene list
#Down
CvT_abf34_R_down <- res_abf3abf4_treatment_root[res_abf3abf4_treatment_root$direction == "down" &
                                                  res_abf3abf4_treatment_root$padj < 0.05& 
                                                  !is.na(res_abf3abf4_treatment_root$padj), ]
CvT_abf34_R_down <- as.character(CvT_abf34_R_down$AT) #desired gene list
#fer4
#Up
CvT_fer4_R_up <- res_fer4_treatment_root[res_fer4_treatment_root$direction == "up" &
                                           res_fer4_treatment_root$padj < 0.05& 
                                           !is.na(res_fer4_treatment_root$padj), ]
CvT_fer4_R_up <- as.character(CvT_fer4_R_up$AT) #desired gene list
#Down
CvT_fer4_R_down <- res_fer4_treatment_root[res_fer4_treatment_root$direction == "down" &
                                             res_fer4_treatment_root$padj < 0.05& 
                                             !is.na(res_fer4_treatment_root$padj), ]
CvT_fer4_R_down <- as.character(CvT_fer4_R_down$AT) #desired gene list
#abf3abf4fer4
#Up
CvT_abf34fer4_R_up <- res_fer4abf3abf4_treatment_root[res_fer4abf3abf4_treatment_root$direction == "up" &
                                                        res_fer4abf3abf4_treatment_root$padj < 0.05& 
                                                        !is.na(res_fer4abf3abf4_treatment_root$padj), ]
CvT_abf34fer4_R_up <- as.character(CvT_abf34fer4_R_up$AT) #desired gene list
#Down
CvT_abf34fer4_R_down <- res_fer4abf3abf4_treatment_root[res_fer4abf3abf4_treatment_root$direction == "down" &
                                                          res_fer4abf3abf4_treatment_root$padj < 0.05& 
                                                          !is.na(res_fer4abf3abf4_treatment_root$padj), ]
CvT_abf34fer4_R_down <- as.character(CvT_abf34fer4_R_down$AT) #desired gene list

#Leaf
#Col0
#Up
CvT_Col0_L_up <- col0_treatment_leaf[col0_treatment_leaf$direction == "up" &
                                       col0_treatment_leaf$padj < 0.05& 
                                       !is.na(col0_treatment_leaf$padj), ]
CvT_Col0_L_up <- as.character(CvT_Col0_L_up$AT) #desired gene list
#Down
CvT_Col0_L_down <- col0_treatment_leaf[col0_treatment_leaf$direction == "down" &
                                         col0_treatment_leaf$padj < 0.05& 
                                         !is.na(col0_treatment_leaf$padj), ]
CvT_Col0_L_down <- as.character(CvT_Col0_L_down$AT) #desired gene list
#abf34
#Up
CvT_abf34_L_up <- res_abf3abf4_treatment_leaf[res_abf3abf4_treatment_leaf$direction == "up" &
                                                res_abf3abf4_treatment_leaf$padj < 0.05& 
                                                !is.na(res_abf3abf4_treatment_leaf$padj), ]
CvT_abf34_L_up <- as.character(CvT_abf34_L_up$AT) #desired gene list
#Down
CvT_abf34_L_down <- res_abf3abf4_treatment_leaf[res_abf3abf4_treatment_leaf$direction == "down" &
                                                  res_abf3abf4_treatment_leaf$padj < 0.05& 
                                                  !is.na(res_abf3abf4_treatment_leaf$padj), ]
CvT_abf34_L_down <- as.character(CvT_abf34_L_down$AT) #desired gene list
#fer4
#Up
CvT_fer4_L_up <- res_fer4_treatment_leaf[res_fer4_treatment_leaf$direction == "up" &
                                           res_fer4_treatment_leaf$padj < 0.05& 
                                           !is.na(res_fer4_treatment_leaf$padj), ]
CvT_fer4_L_up <- as.character(CvT_fer4_L_up$AT) #desired gene list
#Down
CvT_fer4_L_down <- res_fer4_treatment_leaf[res_fer4_treatment_leaf$direction == "down" &
                                             res_fer4_treatment_leaf$padj < 0.05& 
                                             !is.na(res_fer4_treatment_leaf$padj), ]
CvT_fer4_L_down <- as.character(CvT_fer4_L_down$AT) #desired gene list
#abf3abf4fer4
#Up
CvT_abf34fer4_L_up <- res_fer4abf3abf4_treatment_leaf[res_fer4abf3abf4_treatment_leaf$direction == "up" &
                                                        res_fer4abf3abf4_treatment_leaf$padj < 0.05& 
                                                        !is.na(res_fer4abf3abf4_treatment_leaf$padj), ]
CvT_abf34fer4_L_up <- as.character(CvT_abf34fer4_L_up$AT) #desired gene list
#Down
CvT_abf34fer4_L_down <- res_fer4abf3abf4_treatment_leaf[res_fer4abf3abf4_treatment_leaf$direction == "down" &
                                                          res_fer4abf3abf4_treatment_leaf$padj < 0.05& 
                                                          !is.na(res_fer4abf3abf4_treatment_leaf$padj), ]
CvT_abf34fer4_L_down <- as.character(CvT_abf34fer4_L_down$AT) #desired gene list

#WT to Genotypes under Control
#Root
#abf3abf4
#Up
C_col0_v_abf34_R_up <- control_col0_v_control_abf3abf4_root[control_col0_v_control_abf3abf4_root$direction == "up" &
                                                              control_col0_v_control_abf3abf4_root$padj < 0.05& 
                                                              !is.na(control_col0_v_control_abf3abf4_root$padj), ]
C_col0_v_abf34_R_up <- as.character(C_col0_v_abf34_R_up$AT) #desired gene list
#Down
C_col0_v_abf34_R_down <- control_col0_v_control_abf3abf4_root[control_col0_v_control_abf3abf4_root$direction == "down" &
                                                                control_col0_v_control_abf3abf4_root$padj < 0.05& 
                                                                !is.na(control_col0_v_control_abf3abf4_root$padj), ]
C_col0_v_abf34_R_down <- as.character(C_col0_v_abf34_R_down$AT) #desired gene list
#fer4
#Up
C_col0_v_fer4_R_up <- control_col0_v_control_fer4_root[control_col0_v_control_fer4_root$direction == "up" &
                                                         control_col0_v_control_fer4_root$padj < 0.05& 
                                                         !is.na(control_col0_v_control_fer4_root$padj), ]
C_col0_v_fer4_R_up <- as.character(C_col0_v_fer4_R_up$AT) #desired gene list
#Down
C_col0_v_fer4_R_down <- control_col0_v_control_fer4_root[control_col0_v_control_fer4_root$direction == "down" &
                                                           control_col0_v_control_fer4_root$padj < 0.05& 
                                                           !is.na(control_col0_v_control_fer4_root$padj), ]
C_col0_v_fer4_R_down <- as.character(C_col0_v_fer4_R_down$AT) #desired gene list
#abf3abf4fer4
#Up
C_col0_v_abf34fer4_R_up <- control_col0_v_control_fer4abf3abf4_root[control_col0_v_control_fer4abf3abf4_root$direction == "up" &
                                                                      control_col0_v_control_fer4abf3abf4_root$padj < 0.05& 
                                                                      !is.na(control_col0_v_control_fer4abf3abf4_root$padj), ]
C_col0_v_abf34fer4_R_up <- as.character(C_col0_v_abf34fer4_R_up$AT) #desired gene list
#Down
C_col0_v_abf34fer4_R_down <- control_col0_v_control_fer4abf3abf4_root[control_col0_v_control_fer4abf3abf4_root$direction == "down" &
                                                                        control_col0_v_control_fer4abf3abf4_root$padj < 0.05& 
                                                                        !is.na(control_col0_v_control_fer4abf3abf4_root$padj), ]
C_col0_v_abf34fer4_R_down <- as.character(C_col0_v_abf34fer4_R_down$AT) #desired gene list

#Leaf
#abf3abf4
#Up
C_col0_v_abf34_L_up <- control_col0_v_control_abf3abf4_leaf[control_col0_v_control_abf3abf4_leaf$direction == "up" &
                                                              control_col0_v_control_abf3abf4_leaf$padj < 0.05 & 
                                                              !is.na(control_col0_v_control_abf3abf4_leaf$padj), ]
C_col0_v_abf34_L_up <- as.character(C_col0_v_abf34_L_up$AT) #desired gene list
#Down
C_col0_v_abf34_L_down <- control_col0_v_control_abf3abf4_leaf[control_col0_v_control_abf3abf4_leaf$direction == "down" &
                                                                control_col0_v_control_abf3abf4_leaf$padj < 0.05& 
                                                                !is.na(control_col0_v_control_abf3abf4_leaf$padj), ]
C_col0_v_abf34_L_down <- as.character(C_col0_v_abf34_L_down$AT) #desired gene list
#fer4
#Up
C_col0_v_fer4_L_up <- control_col0_v_control_fer4_leaf[control_col0_v_control_fer4_leaf$direction == "up" &
                                                         control_col0_v_control_fer4_leaf$padj < 0.05& 
                                                         !is.na(control_col0_v_control_fer4_leaf$padj), ]
C_col0_v_fer4_L_up <- as.character(C_col0_v_fer4_L_up$AT) #desired gene list
#Down
C_col0_v_fer4_L_down <- control_col0_v_control_fer4_leaf[control_col0_v_control_fer4_leaf$direction == "down" &
                                                           control_col0_v_control_fer4_leaf$padj < 0.05& 
                                                           !is.na(control_col0_v_control_fer4_leaf$padj), ]
C_col0_v_fer4_L_down <- as.character(C_col0_v_fer4_L_down$AT) #desired gene list
#abf3abf4fer4
#Up
C_col0_v_abf34fer4_L_up <- control_col0_v_control_fer4abf3abf4_leaf[control_col0_v_control_fer4abf3abf4_leaf$direction == "up" &
                                                                      control_col0_v_control_fer4abf3abf4_leaf$padj < 0.05& 
                                                                      !is.na(control_col0_v_control_fer4abf3abf4_leaf$padj), ]
C_col0_v_abf34fer4_L_up <- as.character(C_col0_v_abf34fer4_L_up$AT) #desired gene list
#Down
C_col0_v_abf34fer4_L_down <- control_col0_v_control_fer4abf3abf4_leaf[control_col0_v_control_fer4abf3abf4_leaf$direction == "down" &
                                                                        control_col0_v_control_fer4abf3abf4_leaf$padj < 0.05& 
                                                                        !is.na(control_col0_v_control_fer4abf3abf4_leaf$padj), ]
C_col0_v_abf34fer4_L_down <- as.character(C_col0_v_abf34fer4_L_down$AT) #desired gene list

#WT to Genotypes under Treatment
#Root
#abf3abf4
#Up
T_col0_v_abf34_R_up <- ABA_col0_v_ABA_abf3abf4_root[ABA_col0_v_ABA_abf3abf4_root$direction == "up" &
                                                      ABA_col0_v_ABA_abf3abf4_root$padj < 0.05& 
                                                      !is.na(ABA_col0_v_ABA_abf3abf4_root$padj), ]
T_col0_v_abf34_R_up <- as.character(T_col0_v_abf34_R_up$AT) #desired gene list
#Down
T_col0_v_abf34_R_down <- ABA_col0_v_ABA_abf3abf4_root[ABA_col0_v_ABA_abf3abf4_root$direction == "down" &
                                                        ABA_col0_v_ABA_abf3abf4_root$padj < 0.05& 
                                                        !is.na(ABA_col0_v_ABA_abf3abf4_root$padj), ]
T_col0_v_abf34_R_down <- as.character(T_col0_v_abf34_R_down$AT) #desired gene list
#fer4
#Up
T_col0_v_fer4_R_up <- ABA_col0_v_ABA_fer4_root[ABA_col0_v_ABA_fer4_root$direction == "up" &
                                                 ABA_col0_v_ABA_fer4_root$padj < 0.05& 
                                                 !is.na(ABA_col0_v_ABA_fer4_root$padj), ]
T_col0_v_fer4_R_up <- as.character(T_col0_v_fer4_R_up$AT) #desired gene list
#Down
T_col0_v_fer4_R_down <- ABA_col0_v_ABA_fer4_root[ABA_col0_v_ABA_fer4_root$direction == "down" &
                                                   ABA_col0_v_ABA_fer4_root$padj < 0.05& 
                                                   !is.na(ABA_col0_v_ABA_fer4_root$padj), ]
T_col0_v_fer4_R_down <- as.character(T_col0_v_fer4_R_down$AT) #desired gene list
#abf3abf4fer4
#Up
T_col0_v_abf34fer4_R_up <- ABA_col0_v_ABA_fer4abf3abf4_root[ABA_col0_v_ABA_fer4abf3abf4_root$direction == "up" &
                                                              ABA_col0_v_ABA_fer4abf3abf4_root$padj < 0.05& 
                                                              !is.na(ABA_col0_v_ABA_fer4abf3abf4_root$padj), ]
T_col0_v_abf34fer4_R_up <- as.character(T_col0_v_abf34fer4_R_up$AT) #desired gene list
#Down
T_col0_v_abf34fer4_R_down <- ABA_col0_v_ABA_fer4abf3abf4_root[ABA_col0_v_ABA_fer4abf3abf4_root$direction == "down" &
                                                                ABA_col0_v_ABA_fer4abf3abf4_root$padj < 0.05& 
                                                                !is.na(ABA_col0_v_ABA_fer4abf3abf4_root$padj), ]
T_col0_v_abf34fer4_R_down <- as.character(T_col0_v_abf34fer4_R_down$AT) #desired gene list

#Leaf
#abf3abf4
#Up
T_col0_v_abf34_L_up <- ABA_col0_v_ABA_abf3abf4_leaf[ABA_col0_v_ABA_abf3abf4_leaf$direction == "up" &
                                                      ABA_col0_v_ABA_abf3abf4_leaf$padj < 0.05& 
                                                      !is.na(ABA_col0_v_ABA_abf3abf4_leaf$padj), ]

T_col0_v_abf34_L_up <- as.character(T_col0_v_abf34_L_up$AT) #desired gene list
#Down
T_col0_v_abf34_L_down <- ABA_col0_v_ABA_abf3abf4_leaf[ABA_col0_v_ABA_abf3abf4_leaf$direction == "down" &
                                                        ABA_col0_v_ABA_abf3abf4_leaf$padj < 0.05& 
                                                        !is.na(ABA_col0_v_ABA_abf3abf4_leaf$padj), ]
T_col0_v_abf34_L_down <- as.character(T_col0_v_abf34_L_down$AT) #desired gene list
#fer4
#Up
T_col0_v_fer4_L_up <- ABA_col0_v_ABA_fer4_leaf[ABA_col0_v_ABA_fer4_leaf$direction == "up" &
                                                 ABA_col0_v_ABA_fer4_leaf$padj < 0.05& 
                                                 !is.na(ABA_col0_v_ABA_fer4_leaf$padj), ]
T_col0_v_fer4_L_up <- as.character(T_col0_v_fer4_L_up$AT) #desired gene list
#Down
T_col0_v_fer4_L_down <- ABA_col0_v_ABA_fer4_leaf[ABA_col0_v_ABA_fer4_leaf$direction == "down" &
                                                   ABA_col0_v_ABA_fer4_leaf$padj < 0.05& 
                                                   !is.na(ABA_col0_v_ABA_fer4_leaf$padj), ]
T_col0_v_fer4_L_down <- as.character(T_col0_v_fer4_L_down$AT) #desired gene list
#abf3abf4fer4
#Up
T_col0_v_abf34fer4_L_up <- ABA_col0_v_ABA_fer4abf3abf4_leaf[ABA_col0_v_ABA_fer4abf3abf4_leaf$direction == "up" &
                                                              ABA_col0_v_ABA_fer4abf3abf4_leaf$padj < 0.05& 
                                                              !is.na(ABA_col0_v_ABA_fer4abf3abf4_leaf$padj), ]
T_col0_v_abf34fer4_L_up <- as.character(T_col0_v_abf34fer4_L_up$AT) #desired gene list
#Down
T_col0_v_abf34fer4_L_down <- ABA_col0_v_ABA_fer4abf3abf4_leaf[ABA_col0_v_ABA_fer4abf3abf4_leaf$direction == "down" &
                                                                ABA_col0_v_ABA_fer4abf3abf4_leaf$padj < 0.05& 
                                                                !is.na(ABA_col0_v_ABA_fer4abf3abf4_leaf$padj), ]
T_col0_v_abf34fer4_L_down <- as.character(T_col0_v_abf34fer4_L_down$AT) #desired gene list

#### ValcanoPlots ####
library('EnhancedVolcano')
library(dplyr)
library(cowplot)
library(png)
library(grid)

#Control v Treatment in Genotypes
#root
#Col0
col0_treatment_root_volcano <- EnhancedVolcano(
  col0_treatment_root,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 ABA Treatment Affect',
  subtitle = 'Root',
  legendPosition = "none"
)
#fer4
res_fer4_treatment_root_volcano <- EnhancedVolcano(
  res_fer4_treatment_root,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'fer-4 ABA Treatment Affect',
  subtitle = 'Root',
  legendPosition = "none"
)
#abf34
res_abf3abf4_treatment_root_volcano <- EnhancedVolcano(
  res_abf3abf4_treatment_root,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'abf3/4 ABA Treatment Affect',
  subtitle = 'Root',
  legendPosition = "none"
)
#abf34fer4
res_fer4abf3abf4_treatment_root_volcano <- EnhancedVolcano(
  res_fer4abf3abf4_treatment_root,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'abf3/4/fer4 ABA Treatment Affect',
  subtitle = 'Root',
  legendPosition = "none"
)

#for getting a legend for them to share
sample_volcano <- EnhancedVolcano(
  col0_treatment_root,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = "",
  subtitle = ""
)

legend <- get_legend(sample_volcano)  # Extract the legend

# Combine with precise control
combined <- plot_grid(
  plot_grid(
    col0_treatment_root_volcano,
    res_fer4_treatment_root_volcano,
    res_abf3abf4_treatment_root_volcano,
    res_fer4abf3abf4_treatment_root_volcano,
    ncol = 2,
    labels = c("A", "B", "C", "D"),
    label_size = 20
  ),
  legend,
  ncol = 1,
  rel_heights = c(1, 0.1)  # make legend smaller than plots
)

# Add white background to the entire combined plot
combined <- combined + 
  theme(plot.background = element_rect(fill = "white", color = NA))

# Save
save_plot("Volcano/root_volcanos.png", combined, 
          base_width = 12,     # Width in inches
          base_height = 10,    # Height in inches
          dpi = 300,
          bg = "white")

#leaf
#Col0
col0_treatment_leaf_volcano <- EnhancedVolcano(
  col0_treatment_leaf,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 ABA Treatment Affect',
  subtitle = 'Leaf',
  legendPosition = "none"
)
#fer4
res_fer4_treatment_leaf_volcano <- EnhancedVolcano(
  res_fer4_treatment_leaf,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'fer-4 ABA Treatment Affect',
  subtitle = 'Leaf',
  legendPosition = "none"
)
#abf34
res_abf3abf4_treatment_leaf_volcano <- EnhancedVolcano(
  res_abf3abf4_treatment_leaf,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'abf3/4 ABA Treatment Affect',
  subtitle = 'Leaf',
  legendPosition = "none"
)
#abf34fer4
res_fer4abf3abf4_treatment_leaf_volcano <- EnhancedVolcano(
  res_fer4abf3abf4_treatment_leaf,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'abf3/4/fer4 ABA Treatment Affect',
  subtitle = 'Leaf',
  legendPosition = "none"
)

#for getting a legend for them to share
sample_volcano <- EnhancedVolcano(
  col0_treatment_leaf,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = "",
  subtitle = ""
)

legend <- get_legend(sample_volcano)  # Extract the legend

# Combine with precise control
combined <- plot_grid(
  plot_grid(
    col0_treatment_leaf_volcano,
    res_fer4_treatment_leaf_volcano,
    res_abf3abf4_treatment_leaf_volcano,
    res_fer4abf3abf4_treatment_leaf_volcano,
    ncol = 2,
    labels = c("A", "B", "C", "D"),
    label_size = 20
  ),
  legend,
  ncol = 1,
  rel_heights = c(1, 0.1)  # make legend smaller than plots
)

# Add white background to the entire combined plot
combined <- combined + 
  theme(plot.background = element_rect(fill = "white", color = NA))

# Save
save_plot("Volcano/leaf_volcanos.png", combined, 
          base_width = 12,     # Width in inches
          base_height = 10,    # Height in inches
          dpi = 300,
          bg = "white")


#now looking at control conditions wt to the other genotypes
#leaf
#fer4
control_col0_v_control_fer4_leaf_volcano <- EnhancedVolcano(
  control_col0_v_control_fer4_leaf,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 to fer-4 Control',
  subtitle = 'Leaf',
  legendPosition = "none"
)
#abf34
control_col0_v_control_abf3abf4_leaf_volcano <- EnhancedVolcano(
  control_col0_v_control_abf3abf4_leaf,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 to abf3/abf4 Control',
  subtitle = 'Leaf',
  legendPosition = "none"
)
#abf34fer4
control_col0_v_control_fer4abf3abf4_leaf_volcano <- EnhancedVolcano(
  control_col0_v_control_fer4abf3abf4_leaf,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 to abf3/abf4/fer-4 Control',
  subtitle = 'Leaf',
  legendPosition = "none"
)


#for getting a legend for them to share
sample_volcano <- EnhancedVolcano(
  control_col0_v_control_fer4abf3abf4_leaf,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = "",
  subtitle = ""
)

legend <- get_legend(sample_volcano)  # Extract the legend

# Combine with precise control
combined <- plot_grid(
  plot_grid(
    control_col0_v_control_fer4_leaf_volcano,
    control_col0_v_control_abf3abf4_leaf_volcano,
    control_col0_v_control_fer4abf3abf4_leaf_volcano,
    ncol = 3,
    labels = c("A", "B", "C"),
    label_size = 20
  ),
  legend,
  ncol = 1,
  rel_heights = c(1, 0.1)  # make legend smaller than plots
)

# Add white background to the entire combined plot
combined <- combined + 
  theme(plot.background = element_rect(fill = "white", color = NA))

# Save
save_plot("Volcano/leaf_volcanos_control.png", combined, 
          base_width = 15,     # Width in inches
          base_height = 5,    # Height in inches
          dpi = 300,
          bg = "white")

#root
#fer4
control_col0_v_control_fer4_root_volcano <- EnhancedVolcano(
  control_col0_v_control_fer4_root,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 to fer-4 Control',
  subtitle = 'Root',
  legendPosition = "none"
)
#abf34
control_col0_v_control_abf3abf4_root_volcano <- EnhancedVolcano(
  control_col0_v_control_abf3abf4_root,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 to abf3/abf4 Control',
  subtitle = 'Root',
  legendPosition = "none"
)
#abf34fer4
control_col0_v_control_fer4abf3abf4_root_volcano <- EnhancedVolcano(
  control_col0_v_control_fer4abf3abf4_root,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 to abf3/abf4/fer-4 Control',
  subtitle = 'Root',
  legendPosition = "none"
)

#for getting a legend for them to share
sample_volcano <- EnhancedVolcano(
  control_col0_v_control_fer4abf3abf4_root,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = "",
  subtitle = ""
)

legend <- get_legend(sample_volcano)  # Extract the legend

# Combine with precise control
combined <- plot_grid(
  plot_grid(
    control_col0_v_control_fer4_root_volcano,
    control_col0_v_control_abf3abf4_root_volcano,
    control_col0_v_control_fer4abf3abf4_root_volcano,
    ncol = 3,
    labels = c("A", "B", "C"),
    label_size = 20
  ),
  legend,
  ncol = 1,
  rel_heights = c(1, 0.1)  # make legend smaller than plots
)

# Add white background to the entire combined plot
combined <- combined + 
  theme(plot.background = element_rect(fill = "white", color = NA))

# Save
save_plot("Volcano/root_volcanos_control.png", combined, 
          base_width = 15,     # Width in inches
          base_height = 5,    # Height in inches
          dpi = 300,
          bg = "white")

#trying with all 6, both tissues in one combo plot
# Combine with precise control
combined <- plot_grid(
  plot_grid(
    control_col0_v_control_fer4_leaf_volcano,
    control_col0_v_control_abf3abf4_leaf_volcano,
    control_col0_v_control_fer4abf3abf4_leaf_volcano,
    control_col0_v_control_fer4_root_volcano,
    control_col0_v_control_abf3abf4_root_volcano,
    control_col0_v_control_fer4abf3abf4_root_volcano,
    ncol = 3,
    nrow = 2,
    labels = c("A", "B", "C","D","E","F"),
    label_size = 20
  ),
  legend,
  ncol = 1,
  rel_heights = c(1, 0.1)  # make legend smaller than plots
)

# Add white background to the entire combined plot
combined <- combined + 
  theme(plot.background = element_rect(fill = "white", color = NA))

# Save
save_plot("Volcano/root_and_leaf_volcanos_control.png", combined, 
          base_width = 15,     # Width in inches
          base_height = 10,    # Height in inches
          dpi = 300,
          bg = "white")

#now looking at aba conditions wt to the other genos
#leaf
#fer4
ABA_col0_v_ABA_fer4_leaf_volcano <- EnhancedVolcano(
  ABA_col0_v_ABA_fer4_leaf,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 to fer-4 ABA',
  subtitle = 'Leaf',
  legendPosition = "none"
)
#abf34
ABA_col0_v_ABA_abf3abf4_leaf_volcano <- EnhancedVolcano(
  ABA_col0_v_ABA_abf3abf4_leaf,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 to abf3/abf4 ABA',
  subtitle = 'Leaf',
  legendPosition = "none"
)
#abf34fer4
ABA_col0_v_ABA_fer4abf3abf4_leaf_volcano <- EnhancedVolcano(
  ABA_col0_v_ABA_fer4abf3abf4_leaf,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 to abf3/abf4/fer-4 ABA',
  subtitle = 'Leaf',
  legendPosition = "none"
)


#for getting a legend for them to share
sample_volcano <- EnhancedVolcano(
  ABA_col0_v_ABA_fer4abf3abf4_leaf,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = "",
  subtitle = ""
)

#root
#fer4
ABA_col0_v_ABA_fer4_root_volcano <- EnhancedVolcano(
  ABA_col0_v_ABA_fer4_root,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 to fer-4 ABA',
  subtitle = 'Root',
  legendPosition = "none"
)
#abf34
ABA_col0_v_ABA_abf3abf4_root_volcano <- EnhancedVolcano(
  ABA_col0_v_ABA_abf3abf4_root,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 to abf3/abf4 ABA',
  subtitle = 'Root',
  legendPosition = "none"
)
#abf34fer4
ABA_col0_v_ABA_fer4abf3abf4_root_volcano <- EnhancedVolcano(
  ABA_col0_v_ABA_fer4abf3abf4_root,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = 'Col-0 to abf3/abf4/fer-4 ABA',
  subtitle = 'Root',
  legendPosition = "none"
)


#for getting a legend for them to share
sample_volcano <- EnhancedVolcano(
  ABA_col0_v_ABA_fer4abf3abf4_root,
  x = 'log2FoldChange',
  y = 'padj',
  lab = NA,
  title = "",
  subtitle = ""
)

legend <- get_legend(sample_volcano)  # Extract the legend

#trying with all 6, both tissues in one combo plot
# Combine with precise control
combined <- plot_grid(
  plot_grid(
    ABA_col0_v_ABA_fer4_leaf_volcano,
    ABA_col0_v_ABA_abf3abf4_leaf_volcano,
    ABA_col0_v_ABA_fer4abf3abf4_leaf_volcano,
    ABA_col0_v_ABA_fer4_root_volcano,
    ABA_col0_v_ABA_abf3abf4_root_volcano,
    ABA_col0_v_ABA_fer4abf3abf4_root_volcano,
    ncol = 3,
    nrow = 2,
    labels = c("A", "B", "C","D","E","F"),
    label_size = 20
  ),
  legend,
  ncol = 1,
  rel_heights = c(1, 0.1)  # make legend smaller than plots
)

# Add white background to the entire combined plot
combined <- combined + 
  theme(plot.background = element_rect(fill = "white", color = NA))

# Save
save_plot("Volcano/root_and_leaf_volcanos_aba.png", combined, 
          base_width = 15,     # Width in inches
          base_height = 10,    # Height in inches
          dpi = 300,
          bg = "white")




#### VennDigram ####
# Helper function to display Venn diagram
display_venn <- function(x, ...){
  library(VennDiagram)
  grid.newpage()
  venn_object <- venn.diagram(x, filename = NULL, ...)
  grid.draw(venn_object)
}
#### Plots for 2.4 ####
# previously was section 2.3 before incorporation of the heatmaps as 2.3
#### GO Gene Ontology Term Setup ####
library(clusterProfiler) 
library(AnnotationDbi)
library(org.At.tair.db)
#### GO for heatmap clusters ####
# root up
top_genes <- root_up_for_go
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_all_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: WT-Activated in Root Hyperexpressed for abf3 abf4")
output_file_path = "Combo/Go/root_up_for_go.png"
ggsave(filename = output_file_path, 
       plot = p_all_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# root down
top_genes <- root_down_for_go
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_all_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: WT-Suppressed in Root Still Expressed for abf3 abf4")
output_file_path = "Combo/Go/root_down_for_go.png"
ggsave(filename = output_file_path, 
       plot = p_all_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# leaf up
top_genes <- leaf_up_for_go
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_all_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: WT-Activated in Leaf but Hyperexpressed in fer-4")
output_file_path = "Combo/Go/leaf_up_for_go.png"
ggsave(filename = output_file_path, 
       plot = p_all_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# leaf down
top_genes <- leaf_down_for_go
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_all_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: WT-Supressed in Leaf but Still Expressed in fer-4 lines independent of ABA")
output_file_path = "Combo/Go/leaf_down_for_go.png"
ggsave(filename = output_file_path, 
       plot = p_all_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)


#### Combined Images for Figures ####
# Load images as plots
image_to_plot <- function(path, label = NULL) {
  img <- readPNG(path)
  p <- ggdraw() + 
    draw_image(img, x = 0, y = 0, width = 1, height = 1) +
    theme(plot.margin = margin(0, 0, 0, 0))
  
  if (!is.null(label)) {
    p <- p + draw_label(label, x = 0.05, y = 0.95, hjust = 0, vjust = 1)
  }
  return(p)
}
#### ABA upregulated genes for wt vs geno under ABA in leaf ####
gene_list <- list(
  T_col0_v_fer4_L_up,
  T_col0_v_abf34_L_up,
  T_col0_v_abf34fer4_L_up
)

set_names = c(
  'fer4 + ' ,
  'abf3abf4 +' ,
  'abf3abf4fer4 +'
)

output_file_path = "Combo/Ven/ven_3_2.png"
venn.diagram(
  x = gene_list,
  category.names = set_names,
  
  # Saving arguments
  filename = output_file_path,
  imagetype = "png",
  
  # Formatting arguments
  main = "ABA Upregulated Genes in Leaf Compaired to WT",
  main.cex = 1.5, 
  fill = c("#E69F00", "#56B4E9", "#009E73"),
  
  # Recommended high-quality output settings
  resolution = 300,
  compression = "lzw",
  
  # Font scaling
  cex = 1.75,
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontfamily = "sans",
  
  # Disable the log file to prevent clutter
  disable.logging = TRUE
)

top_genes <- Reduce(intersect, list(T_col0_v_fer4_L_up, T_col0_v_abf34_L_up, T_col0_v_abf34fer4_L_up))
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_all_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in fer-4, abf3/4, abf3/4/fer4")
output_file_path = "Combo/Go/p_all_up.png"
ggsave(filename = output_file_path, 
       plot = p_all_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# fer4 and abf34
top_genes <- Reduce(intersect, list(T_col0_v_fer4_L_up, T_col0_v_abf34_L_up))
top_genes <- setdiff(top_genes, T_col0_v_abf34fer4_L_up)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output
#removed because no results from this set

# fer4 and triple
top_genes <- Reduce(intersect, list(T_col0_v_fer4_L_up, T_col0_v_abf34fer4_L_up))
top_genes <- setdiff(top_genes, T_col0_v_abf34_L_up)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_fer4_abf34fer4_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in fer-4 and abf3/4/fer4")
output_file_path = "Combo/Go/p_fer4_abf34fer4_up.png"
ggsave(filename = output_file_path, 
       plot = p_fer4_abf34fer4_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# abf3/4 and triple
top_genes <- Reduce(intersect, list(T_col0_v_abf34_L_up, T_col0_v_abf34fer4_L_up))
top_genes <- setdiff(top_genes, T_col0_v_fer4_L_up)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_abf34_abf34fer4_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in abf3/4 and abf3/4/fer4")
output_file_path = "Combo/Go/p_abf34_abf34fer4_up.png"
ggsave(filename = output_file_path, 
       plot = p_abf34_abf34fer4_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# fer-4 only
top_genes <- setdiff(
  T_col0_v_fer4_L_up,
  union(T_col0_v_abf34_L_up, T_col0_v_abf34fer4_L_up)
)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_fer4_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in fer-4 Only")
output_file_path = "Combo/Go/p_fer4_up.png"
ggsave(filename = output_file_path, 
       plot = p_fer4_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# abf3/4 only
top_genes <- setdiff(
  T_col0_v_abf34_L_up,
  union(T_col0_v_abf34fer4_L_up,T_col0_v_fer4_L_up)
)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_abf34_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in abf3/4 Only")
output_file_path = "Combo/Go/p_abf34_up.png"
ggsave(filename = output_file_path, 
       plot = p_abf34_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# abf3/4fer4 only
top_genes <- setdiff(
  T_col0_v_abf34fer4_L_up,
  union(T_col0_v_fer4_L_up,T_col0_v_abf34_L_up)
)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output
#removed because no results from this set

# Create plots WITHOUT labels
p1 <- image_to_plot("Combo/Ven/ven_3_2.png")
p2 <- image_to_plot("Combo/Go/p_all_up.png")
p3 <- image_to_plot("Combo/Go/p_fer4_abf34fer4_up.png")
p4 <- image_to_plot("Combo/Go/p_abf34_abf34fer4_up.png")
p5 <- image_to_plot("Combo/Go/p_fer4_up.png")
p6 <- image_to_plot("Combo/Go/p_abf34_up.png")

# Combine with labels added by plot_grid
combined <- plot_grid(
  p1, p2, p3, p4, p5, p6,
  ncol = 3,
  nrow = 2,
  labels = c("A", "B", "C", "D", "E", "F"),
  label_size = 14,
  label_fontface = "bold",
  hjust = -0.5,    # Move labels left (negative = more left)
  vjust = 1.1,     # Move labels up (larger = more up)
  align = "hv"
)
combined <- combined + 
  theme(plot.background = element_rect(fill = "white", color = NA))

save_plot("Combo/3_2_up.png", combined, 
          base_width = 10, base_height = 5, dpi = 300, bg = "white")

#### ABA downregulated genes for wt vs geno under ABA in leaf ####
#2.4.2
gene_list <- list(
  T_col0_v_fer4_L_down,
  T_col0_v_abf34_L_down,
  T_col0_v_abf34fer4_L_down
)

set_names = c(
  'fer4 - ' ,
  'abf3abf4 -' ,
  'abf3abf4fer4 -'
)

output_file_path = "Combo/Ven/ven_3_4_2.png"
venn.diagram(
  x = gene_list,
  category.names = set_names,
  
  # Saving arguments
  filename = output_file_path,
  imagetype = "png",
  
  # Formatting arguments
  main = "ABA Downregulated Genes in Leaf Compaired to WT",
  main.cex = 1.5, 
  fill = c("#E69F00", "#56B4E9", "#009E73"),
  
  # Recommended high-quality output settings
  resolution = 300,
  compression = "lzw",
  
  # Font scaling
  cex = 1.75,
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontfamily = "sans",
  
  # Disable the log file to prevent clutter
  disable.logging = TRUE
)

top_genes <- Reduce(intersect, list(T_col0_v_fer4_L_down, T_col0_v_abf34_L_down, T_col0_v_abf34fer4_L_down))
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_all_down <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in fer-4, abf3/4, abf3/4/fer4")
output_file_path = "Combo/Go/p_all_down.png"
ggsave(filename = output_file_path, 
       plot = p_all_down, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# fer4 and abf34
top_genes <- Reduce(intersect, list(T_col0_v_fer4_L_down, T_col0_v_abf34_L_down))
top_genes <- setdiff(top_genes, T_col0_v_abf34fer4_L_down)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

#removed because no results from this set

# fer4 and triple
top_genes <- Reduce(intersect, list(T_col0_v_fer4_L_down, T_col0_v_abf34fer4_L_down))
top_genes <- setdiff(top_genes, T_col0_v_abf34_L_down)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_fer4_abf34fer4_down <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in fer-4 and abf3/4/fer4")
output_file_path = "Combo/Go/p_fer4_abf34fer4_down.png"
ggsave(filename = output_file_path, 
       plot = p_fer4_abf34fer4_down, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# abf3/4 and triple
top_genes <- Reduce(intersect, list(T_col0_v_abf34_L_down, T_col0_v_abf34fer4_L_down))
top_genes <- setdiff(top_genes, T_col0_v_fer4_L_down)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_abf34_abf34fer4_down <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in abf3/4 and abf3/4/fer4")
output_file_path = "Combo/Go/p_abf34_abf34fer4_down.png"
ggsave(filename = output_file_path, 
       plot = p_abf34_abf34fer4_down, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# fer-4 only
top_genes <- setdiff(
  T_col0_v_fer4_L_down,
  union(T_col0_v_abf34_L_down, T_col0_v_abf34fer4_L_down)
)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_fer4_down <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in fer-4 Only")
output_file_path = "Combo/Go/p_fer4_down.png"
ggsave(filename = output_file_path, 
       plot = p_fer4_down, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# abf3/4 only
top_genes <- setdiff(
  T_col0_v_abf34_L_down,
  union(T_col0_v_abf34fer4_L_down,T_col0_v_fer4_L_down)
)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_abf34_down <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in abf3/4 Only")
output_file_path = "Combo/Go/p_abf34_down.png"
ggsave(filename = output_file_path, 
       plot = p_abf34_down, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# abf3/4fer4 only
top_genes <- setdiff(
  T_col0_v_abf34fer4_L_down,
  union(T_col0_v_fer4_L_down,T_col0_v_abf34_L_down)
)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output
#removed because no results from this set

# Create plots WITHOUT labels
p1 <- image_to_plot("Combo/Ven/ven_3_4_2.png")
p2 <- image_to_plot("Combo/Go/p_all_down.png")
p3 <- image_to_plot("Combo/Go/p_fer4_abf34fer4_down.png")
p4 <- image_to_plot("Combo/Go/p_abf34_abf34fer4_down.png")
p5 <- image_to_plot("Combo/Go/p_fer4_down.png")
p6 <- image_to_plot("Combo/Go/p_abf34_down.png")

# Combine with labels added by plot_grid
combined <- plot_grid(
  p1, p2, p3, p4, p5, p6,
  ncol = 3,
  nrow = 2,
  labels = c("A", "B", "C", "D", "E", "F"),
  label_size = 14,
  label_fontface = "bold",
  hjust = -0.5,    # Move labels left (negative = more left)
  vjust = 1.1,     # Move labels up (larger = more up)
  align = "hv"
)

combined <- combined + 
  theme(plot.background = element_rect(fill = "white", color = NA))

save_plot("Combo/3_4_2.png", combined, 
          base_width = 10, base_height = 5, dpi = 300, bg = "white")

#### ABA upregulated genes for wt vs geno under ABA in root ####
# ABA upregulated genes for wt vs geno under ABA in ROOT
gene_list <- list(
  T_col0_v_fer4_R_up,
  T_col0_v_abf34_R_up,
  T_col0_v_abf34fer4_R_up
)

set_names = c(
  'fer4 + ' ,
  'abf3abf4 +' ,
  'abf3abf4fer4 +'
)

output_file_path = "Combo/Ven/ven_2_4_3.png"
venn.diagram(
  x = gene_list,
  category.names = set_names,
  
  # Saving arguments
  filename = output_file_path,
  imagetype = "png",
  
  # Formatting arguments
  main = "ABA Upregulated Genes in Root Compaired to WT",
  main.cex = 1.5, 
  fill = c("#E69F00", "#56B4E9", "#009E73"),
  
  # Recommended high-quality output settings
  resolution = 300,
  compression = "lzw",
  
  # Font scaling
  cex = 1.75,
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontfamily = "sans",
  
  # Disable the log file to prevent clutter
  disable.logging = TRUE
)

top_genes <- Reduce(intersect, list(T_col0_v_fer4_R_up, T_col0_v_abf34_R_up, T_col0_v_abf34fer4_R_up))
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_all_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in fer-4, abf3/4, abf3/4/fer4")
output_file_path = "Combo/Go/p_all_up_R.png"
ggsave(filename = output_file_path, 
       plot = p_all_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# fer4 and abf34
top_genes <- Reduce(intersect, list(T_col0_v_fer4_R_up, T_col0_v_abf34_R_up))
top_genes <- setdiff(top_genes, T_col0_v_abf34fer4_R_up)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

#removed because no results from this set

# fer4 and triple
top_genes <- Reduce(intersect, list(T_col0_v_fer4_R_up, T_col0_v_abf34fer4_R_up))
top_genes <- setdiff(top_genes, T_col0_v_abf34_R_up)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_fer4_abf34fer4_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in fer-4 and abf3/4/fer4")
output_file_path = "Combo/Go/p_fer4_abf34fer4_up_R.png"
ggsave(filename = output_file_path, 
       plot = p_fer4_abf34fer4_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# abf3/4 and triple
top_genes <- Reduce(intersect, list(T_col0_v_abf34_R_up, T_col0_v_abf34fer4_R_up))
top_genes <- setdiff(top_genes, T_col0_v_fer4_R_up)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_abf34_abf34fer4_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in abf3/4 and abf3/4/fer4")
output_file_path = "Combo/Go/p_abf34_abf34fer4_up_R.png"
ggsave(filename = output_file_path, 
       plot = p_abf34_abf34fer4_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# fer-4 only
top_genes <- setdiff(
  T_col0_v_fer4_R_up,
  union(T_col0_v_abf34_R_up, T_col0_v_abf34fer4_R_up)
)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_fer4_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in fer-4 Only")
output_file_path = "Combo/Go/p_fer4_up_R.png"
ggsave(filename = output_file_path, 
       plot = p_fer4_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# abf3/4 only
top_genes <- setdiff(
  T_col0_v_abf34_R_up,
  union(T_col0_v_abf34fer4_R_up,T_col0_v_fer4_R_up)
)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_abf34_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in abf3/4 Only") + 
  theme(axis.text.y = element_text(size = 10))
output_file_path = "Combo/Go/p_abf34_up_R.png"
ggsave(filename = output_file_path, 
       plot = p_abf34_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# abf3/4fer4 only
top_genes <- setdiff(
  T_col0_v_abf34fer4_R_up,
  union(T_col0_v_fer4_R_up,T_col0_v_abf34_R_up)
)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output
#commented out because no results from this set
p_abf34fer4_up <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in abf3/4/fer-4 Only")
output_file_path = "Combo/Go/p_abf34fer4_up_R.png"
ggsave(filename = output_file_path, 
       plot = p_abf34fer4_up, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# Create plots WITHOUT labels
p1 <- image_to_plot("Combo/Ven/ven_2_4_3.png")
p2 <- image_to_plot("Combo/Go/p_all_up_R.png")
p3 <- image_to_plot("Combo/Go/p_fer4_abf34fer4_up_R.png")
p4 <- image_to_plot("Combo/Go/p_abf34_abf34fer4_up_R.png")
p5 <- image_to_plot("Combo/Go/p_fer4_up_R.png")
p6 <- image_to_plot("Combo/Go/p_abf34_up_R.png")
p7 <- image_to_plot("Combo/Go/p_abf34fer4_up_R.png")

#updated for better organization
# Top row (normal label position)
top_row <- plot_grid(
  p1, p2, p3, p4,
  ncol = 4,
  labels = c("A","B","C","D"),
  label_size = 14,
  label_fontface = "bold"
)

# Bottom row (shift labels left AND up)
bottom_row <- plot_grid(
  p5, p6, p7,
  ncol = 3,
  labels = c("E","F","G"),
  label_size = 14,
  label_fontface = "bold",
  #label_x = -0.05,   # shift left
  label_y = 1.05     # shift up (increase for more upward movement)
)

combined <- plot_grid(
  top_row, bottom_row,
  ncol = 1,
  rel_heights = c(1,1)
)

combined <- combined + 
  theme(plot.background = element_rect(fill = "white", color = NA))

save_plot("Combo/2_4_3_up.png", combined, 
          base_width = 10, base_height = 5, dpi = 300, bg = "white")

#### ABA downregulated genes for wt vs geno under ABA in root ####
#2.4.2
gene_list <- list(
  T_col0_v_fer4_R_down,
  T_col0_v_abf34_R_down,
  T_col0_v_abf34fer4_R_down
)

set_names = c(
  'fer4 - ' ,
  'abf3abf4 -' ,
  'abf3abf4fer4 -'
)

output_file_path = "Combo/Ven/ven_2_4_4.png"
venn.diagram(
  x = gene_list,
  category.names = set_names,
  
  # Saving arguments
  filename = output_file_path,
  imagetype = "png",
  
  # Formatting arguments
  main = "ABA Downregulated Genes in Root Compaired to WT",
  main.cex = 1.5, 
  fill = c("#E69F00", "#56B4E9", "#009E73"),
  
  # Recommended high-quality output settings
  resolution = 300,
  compression = "lzw",
  
  # Font scaling
  cex = 1.75,
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontfamily = "sans",
  
  # Disable the log file to prevent clutter
  disable.logging = TRUE
)

top_genes <- Reduce(intersect, list(T_col0_v_fer4_R_down, T_col0_v_abf34_R_down, T_col0_v_abf34fer4_R_down))
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_all_down <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in fer-4, abf3/4, abf3/4/fer4")
output_file_path = "Combo/Go/p_all_down_R.png"
ggsave(filename = output_file_path, 
       plot = p_all_down, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)



# fer4 and abf34
top_genes <- Reduce(intersect, list(T_col0_v_fer4_R_down, T_col0_v_abf34_R_down))
top_genes <- setdiff(top_genes, T_col0_v_abf34fer4_R_down)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

#removed because no results from this set

# fer4 and triple
top_genes <- Reduce(intersect, list(T_col0_v_fer4_R_down, T_col0_v_abf34fer4_R_down))
top_genes <- setdiff(top_genes, T_col0_v_abf34_R_down)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_fer4_abf34fer4_down <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in fer-4 and abf3/4/fer4")
output_file_path = "Combo/Go/p_fer4_abf34fer4_down_R.png"
ggsave(filename = output_file_path, 
       plot = p_fer4_abf34fer4_down, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)


# abf3/4 and triple
top_genes <- Reduce(intersect, list(T_col0_v_abf34_R_down, T_col0_v_abf34fer4_R_down))
top_genes <- setdiff(top_genes, T_col0_v_fer4_R_down)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_abf34_abf34fer4_down <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in abf3/4 and abf3/4/fer4")
output_file_path = "Combo/Go/p_abf34_abf34fer4_down_R.png"
ggsave(filename = output_file_path, 
       plot = p_abf34_abf34fer4_down, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# fer-4 only
top_genes <- setdiff(
  T_col0_v_fer4_R_down,
  union(T_col0_v_abf34_R_down, T_col0_v_abf34fer4_R_down)
)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_fer4_down <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in fer-4 Only")
output_file_path = "Combo/Go/p_fer4_down_R.png"
ggsave(filename = output_file_path, 
       plot = p_fer4_down, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# abf3/4 only
top_genes <- setdiff(
  T_col0_v_abf34_R_down,
  union(T_col0_v_abf34fer4_R_down,T_col0_v_fer4_R_down)
)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output

p_abf34_down <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in abf3/4 Only")
output_file_path = "Combo/Go/p_abf34_down_R.png"
ggsave(filename = output_file_path, 
       plot = p_abf34_down, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# abf3/4fer4 only
top_genes <- setdiff(
  T_col0_v_abf34fer4_R_down,
  union(T_col0_v_fer4_R_down,T_col0_v_abf34_R_down)
)
# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,       # Your list of significant genes
                          OrgDb         = org.At.tair.db, # The annotation database
                          keyType       = "TAIR",         # The type of gene IDs you are using
                          ont           = "BP",           # Ontology: "BP" (Biological Process), "CC" (Cellular Component), "MF" (Molecular Function), or "ALL"
                          pAdjustMethod = "BH",           # P-value adjustment method
                          pvalueCutoff  = 0.05,           # p-value cutoff
                          qvalueCutoff  = 0.05,           # q-value (FDR) cutoff
                          readable      = TRUE)           # Converts gene IDs to gene symbols in the output
#commented out because no results from this set
p_abf34fer4_down <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in abf3/4 Only")
output_file_path = "Combo/Go/p_abf34fer4_down_R.png"
ggsave(filename = output_file_path, 
       plot = p_abf34fer4_down, 
       dpi = 300, 
       width = 8,   # Specify width (in inches)
       height = 6)  # Specify height (in inches)

# Create plots WITHOUT labels
p1 <- image_to_plot("Combo/Ven/ven_2_4_4.png")
p2 <- image_to_plot("Combo/Go/p_all_down_R.png")
p3 <- image_to_plot("Combo/Go/p_fer4_abf34fer4_down_R.png")
p4 <- image_to_plot("Combo/Go/p_abf34_abf34fer4_down_R.png")
p5 <- image_to_plot("Combo/Go/p_fer4_down_R.png")
p6 <- image_to_plot("Combo/Go/p_abf34_down_R.png")
p7 <- image_to_plot("Combo/Go/p_abf34fer4_down_R.png")

#updated for better organization
# Top row (normal label position)
top_row <- plot_grid(
  p1, p2, p3, p4,
  ncol = 4,
  labels = c("A","B","C","D"),
  label_size = 14,
  label_fontface = "bold"
)

# Bottom row (shift labels left AND up)
bottom_row <- plot_grid(
  p5, p6, p7,
  ncol = 3,
  labels = c("E","F","G"),
  label_size = 14,
  label_fontface = "bold",
  #label_x = -0.05,   # shift left
  label_y = 1.05     # shift up (increase for more upward movement)
)

combined <- plot_grid(
  top_row, bottom_row,
  ncol = 1,
  rel_heights = c(1,1)
)

combined <- combined + 
  theme(plot.background = element_rect(fill = "white", color = NA))

save_plot("Combo/2_4_4_down.png", combined, 
          base_width = 10, base_height = 5, dpi = 300, bg = "white")


#### Min May suggestion ####
intersect <- base::intersect
setdiff   <- base::setdiff
union     <- base::union

#getting updown to wt compared to up down in genotypes
#### Leaf ####
#### WT vs Abf3/4 ####
gene_list <- list(
  CvT_Col0_L_up,
  CvT_Col0_L_down,
  CvT_abf34_L_up,
  CvT_abf34_L_down
)

set_names = c(
  'col0 + ' ,
  'col0 -' ,
  'abf3abf4 +',
  'abf3abf4 -'
)

output_file_path = "Combo/Ven/col0_v_abf34_leaf.png"
venn.diagram(
  x = gene_list,
  category.names = set_names,
  
  # Saving arguments
  filename = output_file_path,
  imagetype = "png",
  
  # Formatting arguments
  main = "Genes in Leaf for Col-0 and ABF3/4 Under ABA",
  main.cex = 1.5, 
  fill = c("#E69F00", "#56B4E9", "#009E73","#163A90"),
  
  # Recommended high-quality output settings
  resolution = 300,
  compression = "lzw",
  
  # Font scaling
  cex = 1.75,
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontfamily = "sans",
  
  # Disable the log file to prevent clutter
  disable.logging = TRUE
)

# 1) Core ABA-induced (shared up): Col0+ ∩ abf3abf4+
top_genes <- intersect(CvT_Col0_L_up, CvT_abf34_L_up)

# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in Col0 and abf3/4 in Leaf")

output_dir <- "Combo/go2/wt_abf34_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_col0_and_abf34_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 2) Core ABA-repressed (shared down): Col0- ∩ abf3abf4-
top_genes <- intersect(CvT_Col0_L_down, CvT_abf34_L_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in Col0 and abf3/4 in Leaf")

output_dir <- "Combo/go2/wt_abf34_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_col0_and_abf34_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 3) WT-only induced: Col0+ only
top_genes <- setdiff(CvT_Col0_L_up, CvT_abf34_L_up)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in Col0 Only in Leaf")

output_dir <- "Combo/go2/wt_abf34_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_col0_only_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 4) WT-only repressed: Col0- only
top_genes <- setdiff(CvT_Col0_L_down, CvT_abf34_L_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in Col0 Only in Leaf")

output_dir <- "Combo/go2/wt_abf34_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_col0_only_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 5) Mutant-only induced: abf3abf4+ only
top_genes <- setdiff(CvT_abf34_L_up, CvT_Col0_L_up)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in abf3/4 Only in Leaf")

output_dir <- "Combo/go2/wt_abf34_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_abf34_only_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 6) Mutant-only repressed: abf3abf4- only
top_genes <- setdiff(CvT_abf34_L_down, CvT_Col0_L_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in abf3/4 Only in Leaf")

output_dir <- "Combo/go2/wt_abf34_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_abf34_only_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)
####
#### WT vs fer-4 ####
gene_list <- list(
  CvT_Col0_L_up,
  CvT_Col0_L_down,
  CvT_fer4_L_up,
  CvT_fer4_L_down
)

set_names = c(
  'col0 + ' ,
  'col0 -' ,
  'fer-4 +',
  'fer-4 -'
)

output_file_path = "Combo/Ven/col0_v_fer4_leaf.png"
venn.diagram(
  x = gene_list,
  category.names = set_names,
  
  # Saving arguments
  filename = output_file_path,
  imagetype = "png",
  
  # Formatting arguments
  main = "Genes in Leaf for Col-0 and fer-4 Under ABA",
  main.cex = 1.5, 
  fill = c("#E69F00", "#56B4E9", "#009E73","#163A90"),
  
  # Recommended high-quality output settings
  resolution = 300,
  compression = "lzw",
  
  # Font scaling
  cex = 1.75,
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontfamily = "sans",
  
  # Disable the log file to prevent clutter
  disable.logging = TRUE
)

# 1) Core ABA-induced (shared up): Col0+ ∩ fer-4+
top_genes <- intersect(CvT_Col0_L_up, CvT_fer4_L_up)

# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in Col0 and fer-4 in Leaf")

output_dir <- "Combo/go2/wt_fer4_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_col0_and_fer4_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 2) Core ABA-repressed (shared down): Col0- ∩ fer-4-
top_genes <- intersect(CvT_Col0_L_down, CvT_fer4_L_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in Col0 and fer-4 in Leaf")

output_dir <- "Combo/go2/wt_fer4_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_col0_and_fer4_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 3) WT-only induced: Col0+ only
top_genes <- setdiff(CvT_Col0_L_up, CvT_fer4_L_up)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in Col0 Only in Leaf")

output_dir <- "Combo/go2/wt_fer4_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_col0_only_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 4) WT-only repressed: Col0- only
top_genes <- setdiff(CvT_Col0_L_down, CvT_fer4_L_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in Col0 Only in Leaf")

output_dir <- "Combo/go2/wt_fer4_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_col0_only_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 5) Mutant-only induced: fer-4+ only
top_genes <- setdiff(CvT_fer4_L_up, CvT_Col0_L_up)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in fer-4 Only in Leaf")

output_dir <- "Combo/go2/wt_fer4_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_fer4_only_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 6) Mutant-only repressed: fer-4- only
top_genes <- setdiff(CvT_fer4_L_down, CvT_Col0_L_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in fer-4 Only in Leaf")

output_dir <- "Combo/go2/wt_fer4_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_fer4_only_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

#### WT vs abf3/4 fer-4 ####
gene_list <- list(
  CvT_Col0_L_up,
  CvT_Col0_L_down,
  CvT_abf34fer4_L_up,
  CvT_abf34fer4_L_down
)

set_names = c(
  'col0 + ' ,
  'col0 -' ,
  'abf3abf4fer4 +',
  'abf3abf4fer4 -'
)

output_file_path = "Combo/Ven/col0_v_abf34fer4_leaf.png"
venn.diagram(
  x = gene_list,
  category.names = set_names,
  
  # Saving arguments
  filename = output_file_path,
  imagetype = "png",
  
  # Formatting arguments
  main = "Genes in Leaf for Col-0 and abf3/4 fer-4 Under ABA",
  main.cex = 1.5, 
  fill = c("#E69F00", "#56B4E9", "#009E73","#163A90"),
  
  # Recommended high-quality output settings
  resolution = 300,
  compression = "lzw",
  
  # Font scaling
  cex = 1.75,
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontfamily = "sans",
  
  # Disable the log file to prevent clutter
  disable.logging = TRUE
)

# 1) Core ABA-induced (shared up): Col0+ ∩ abf3/4 fer-4+
top_genes <- intersect(CvT_Col0_L_up, CvT_abf34fer4_L_up)

# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in Col0 and abf3/4 fer-4 in Leaf")

output_dir <- "Combo/go2/wt_abf34fer4_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_col0_and_abf34fer4_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 2) Core ABA-repressed (shared down): Col0- ∩ abf3/4 fer-4-
top_genes <- intersect(CvT_Col0_L_down, CvT_abf34fer4_L_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in Col0 and abf3/4 fer-4 in Leaf")

output_dir <- "Combo/go2/wt_abf34fer4_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_col0_and_abf34fer4_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 3) WT-only induced: Col0+ only
top_genes <- setdiff(CvT_Col0_L_up, CvT_abf34fer4_L_up)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in Col0 Only in Leaf")

output_dir <- "Combo/go2/wt_abf34fer4_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_col0_only_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 4) WT-only repressed: Col0- only
top_genes <- setdiff(CvT_Col0_L_down, CvT_abf34fer4_L_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in Col0 Only in Leaf")

output_dir <- "Combo/go2/wt_abf34fer4_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_col0_only_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 5) Mutant-only induced: abf3/4 fer-4+ only
top_genes <- setdiff(CvT_abf34fer4_L_up, CvT_Col0_L_up)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in abf3/4 fer-4 Only in Leaf")

output_dir <- "Combo/go2/wt_abf34fer4_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_abf34fer4_only_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 6) Mutant-only repressed: abf3/4 fer-4- only
top_genes <- setdiff(CvT_abf34fer4_L_down, CvT_Col0_L_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in abf3/4 fer-4 Only in Leaf")

output_dir <- "Combo/go2/wt_abf34fer4_leaf"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_abf34fer4_only_leaf.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

#### Root ####
#### WT vs Abf3/4 (Root) ####
gene_list <- list(
  CvT_Col0_R_up,
  CvT_Col0_R_down,
  CvT_abf34_R_up,
  CvT_abf34_R_down
)

set_names = c(
  'col0 + ' ,
  'col0 -' ,
  'abf3abf4 +',
  'abf3abf4 -'
)

output_file_path = "Combo/Ven/col0_v_abf34_root.png"
venn.diagram(
  x = gene_list,
  category.names = set_names,
  
  # Saving arguments
  filename = output_file_path,
  imagetype = "png",
  
  # Formatting arguments
  main = "Genes in Root for Col-0 and ABF3/4 Under ABA",
  main.cex = 1.5, 
  fill = c("#E69F00", "#56B4E9", "#009E73","#163A90"),
  
  # Recommended high-quality output settings
  resolution = 300,
  compression = "lzw",
  
  # Font scaling
  cex = 1.75,
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontfamily = "sans",
  
  # Disable the log file to prevent clutter
  disable.logging = TRUE
)

# 1) Core ABA-induced (shared up): Col0+ ∩ abf3abf4+
top_genes <- intersect(CvT_Col0_R_up, CvT_abf34_R_up)

# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in Col0 and abf3/4 in Root")

output_dir <- "Combo/go2/wt_abf34_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_col0_and_abf34_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 2) Core ABA-repressed (shared down): Col0- ∩ abf3abf4-
top_genes <- intersect(CvT_Col0_R_down, CvT_abf34_R_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in Col0 and abf3/4 in Root") +
  theme(
    axis.text.y = element_text(size = 10)
  )

output_dir <- "Combo/go2/wt_abf34_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_col0_and_abf34_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 3) WT-only induced: Col0+ only
top_genes <- setdiff(CvT_Col0_R_up, CvT_abf34_R_up)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)


p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in Col0 Only in Root")

output_dir <- "Combo/go2/wt_abf34_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_col0_only_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 4) WT-only repressed: Col0- only
top_genes <- setdiff(CvT_Col0_R_down, CvT_abf34_R_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in Col0 Only in Root")

output_dir <- "Combo/go2/wt_abf34_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_col0_only_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 5) Mutant-only induced: abf3abf4+ only
top_genes <- setdiff(CvT_abf34_R_up, CvT_Col0_R_up)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in abf3/4 Only in Root")

output_dir <- "Combo/go2/wt_abf34_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_abf34_only_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 6) Mutant-only repressed: abf3abf4- only
top_genes <- setdiff(CvT_abf34_R_down, CvT_Col0_R_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in abf3/4 Only in Root")

output_dir <- "Combo/go2/wt_abf34_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_abf34_only_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

#### WT vs fer-4 (Root) ####
gene_list <- list(
  CvT_Col0_R_up,
  CvT_Col0_R_down,
  CvT_fer4_R_up,
  CvT_fer4_R_down
)

set_names = c(
  'col0 + ' ,
  'col0 -' ,
  'fer-4 +',
  'fer-4 -'
)

output_file_path = "Combo/Ven/col0_v_fer4_root.png"
venn.diagram(
  x = gene_list,
  category.names = set_names,
  
  # Saving arguments
  filename = output_file_path,
  imagetype = "png",
  
  # Formatting arguments
  main = "Genes in Root for Col-0 and fer-4 Under ABA",
  main.cex = 1.5, 
  fill = c("#E69F00", "#56B4E9", "#009E73","#163A90"),
  
  # Recommended high-quality output settings
  resolution = 300,
  compression = "lzw",
  
  # Font scaling
  cex = 1.75,
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontfamily = "sans",
  
  # Disable the log file to prevent clutter
  disable.logging = TRUE
)

# 1) Core ABA-induced (shared up): Col0+ ∩ fer-4+
top_genes <- intersect(CvT_Col0_R_up, CvT_fer4_R_up)

# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in Col0 and fer-4 in Root")

output_dir <- "Combo/go2/wt_fer4_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_col0_and_fer4_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 2) Core ABA-repressed (shared down): Col0- ∩ fer-4-
top_genes <- intersect(CvT_Col0_R_down, CvT_fer4_R_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in Col0 and fer-4 in Root")

output_dir <- "Combo/go2/wt_fer4_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_col0_and_fer4_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 3) WT-only induced: Col0+ only
top_genes <- setdiff(CvT_Col0_R_up, CvT_fer4_R_up)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

# removed because had no results retunred
#p_go <- dotplot(go_enrichment, showCategory = 12) + 
#  ggtitle("Enriched GO: Upregulated in Col0 Only in Root")
#
#output_dir <- "Combo/go2/wt_fer4_root"  # <-- change folder here
#output_file_path <- file.path(output_dir, "go_up_col0_only_root.png")
#
#ggsave(filename = output_file_path, 
#       plot = p_go, 
#       dpi = 300, 
#       width = 8,
#       height = 6)

# 4) WT-only repressed: Col0- only
top_genes <- setdiff(CvT_Col0_R_down, CvT_fer4_R_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in Col0 Only in Root")

output_dir <- "Combo/go2/wt_fer4_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_col0_only_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 5) Mutant-only induced: fer-4+ only
top_genes <- setdiff(CvT_fer4_R_up, CvT_Col0_R_up)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

# removed because no significant results
#p_go <- dotplot(go_enrichment, showCategory = 12) + 
#  ggtitle("Enriched GO: Upregulated in fer-4 Only in Root")
#
#output_dir <- "Combo/go2/wt_fer4_root"  # <-- change folder here
#output_file_path <- file.path(output_dir, "go_up_fer4_only_root.png")
#
#ggsave(filename = output_file_path, 
#       plot = p_go, 
#       dpi = 300, 
#       width = 8,
#       height = 6)

# 6) Mutant-only repressed: fer-4- only
top_genes <- setdiff(CvT_fer4_R_down, CvT_Col0_R_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in fer-4 Only in Root")

output_dir <- "Combo/go2/wt_fer4_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_fer4_only_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

#### WT vs abf3/4 fer-4 (Root) ####
gene_list <- list(
  CvT_Col0_R_up,
  CvT_Col0_R_down,
  CvT_abf34fer4_R_up,
  CvT_abf34fer4_R_down
)

set_names = c(
  'col0 + ' ,
  'col0 -' ,
  'abf3abf4fer4 +',
  'abf3abf4fer4 -'
)

output_file_path = "Combo/Ven/col0_v_abf34fer4_root.png"
venn.diagram(
  x = gene_list,
  category.names = set_names,
  
  # Saving arguments
  filename = output_file_path,
  imagetype = "png",
  
  # Formatting arguments
  main = "Genes in Root for Col-0 and abf3/4 fer-4 Under ABA",
  main.cex = 1.5, 
  fill = c("#E69F00", "#56B4E9", "#009E73","#163A90"),
  
  # Recommended high-quality output settings
  resolution = 300,
  compression = "lzw",
  
  # Font scaling
  cex = 1.75,
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontfamily = "sans",
  
  # Disable the log file to prevent clutter
  disable.logging = TRUE
)

# 1) Core ABA-induced (shared up): Col0+ ∩ abf3/4 fer-4+
top_genes <- intersect(CvT_Col0_R_up, CvT_abf34fer4_R_up)

# Perform the GO enrichment analysis
go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in Col0 and abf3/4 fer-4 in Root")

output_dir <- "Combo/go2/wt_abf34fer4_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_col0_and_abf34fer4_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 2) Core ABA-repressed (shared down): Col0- ∩ abf3/4 fer-4-
top_genes <- intersect(CvT_Col0_R_down, CvT_abf34fer4_R_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in Col0 and abf3/4 fer-4 in Root")

output_dir <- "Combo/go2/wt_abf34fer4_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_col0_and_abf34fer4_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 3) WT-only induced: Col0+ only
top_genes <- setdiff(CvT_Col0_R_up, CvT_abf34fer4_R_up)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in Col0 Only in Root") +
  theme(
    axis.text.y = element_text(size = 10)
  )

output_dir <- "Combo/go2/wt_abf34fer4_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_col0_only_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 4) WT-only repressed: Col0- only
top_genes <- setdiff(CvT_Col0_R_down, CvT_abf34fer4_R_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in Col0 Only in Root")

output_dir <- "Combo/go2/wt_abf34fer4_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_col0_only_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 5) Mutant-only induced: abf3/4 fer-4+ only
top_genes <- setdiff(CvT_abf34fer4_R_up, CvT_Col0_R_up)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Upregulated in abf3/4 fer-4 Only in Root")

output_dir <- "Combo/go2/wt_abf34fer4_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_up_abf34fer4_only_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)

# 6) Mutant-only repressed: abf3/4 fer-4- only
top_genes <- setdiff(CvT_abf34fer4_R_down, CvT_Col0_R_down)

go_enrichment <- enrichGO(gene          = top_genes,
                          OrgDb         = org.At.tair.db,
                          keyType       = "TAIR",
                          ont           = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.05,
                          readable      = TRUE)

p_go <- dotplot(go_enrichment, showCategory = 12) + 
  ggtitle("Enriched GO: Downregulated in abf3/4 fer-4 Only in Root")+
  theme(
    axis.text.y = element_text(size = 10)
  )

output_dir <- "Combo/go2/wt_abf34fer4_root"  # <-- change folder here
output_file_path <- file.path(output_dir, "go_down_abf34fer4_only_root.png")

ggsave(filename = output_file_path, 
       plot = p_go, 
       dpi = 300, 
       width = 8,
       height = 6)




#### Alright lets try again ####
intersect <- base::intersect
#### leaf ####
## all up
gene_list <- list(
  CvT_Col0_L_up,
  CvT_abf34_L_up,
  CvT_fer4_L_up,
  CvT_abf34fer4_L_up
)

set_names = c(
  'col0 + ' ,
  'abf3abf4 +' ,
  'fer4 +',
  'abf3abf4fer4 +'
)

output_file_path = "Combo/Ven/all_up_leaf.png"
venn.diagram(
  x = gene_list,
  category.names = set_names,
  
  # Saving arguments
  filename = output_file_path,
  imagetype = "png",
  
  # Formatting arguments
  main = "Upregulated Genes in Leaf for Col-0, abf3/4, fer-4, and abf3/4fer4",
  main.cex = 1.5, 
  fill = c("#E69F00", "#56B4E9", "#009E73","#163A90"),
  
  # Recommended high-quality output settings
  resolution = 300,
  compression = "lzw",
  
  # Font scaling
  cex = 1.75,
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontfamily = "sans",
  
  # Disable the log file to prevent clutter
  disable.logging = TRUE
)

# 1) Core ABA-induced (shared up)
#top_genes <- intersect(CvT_Col0_L_up,
#                       CvT_abf34_L_up,
#                       CvT_fer4_L_up,
#                       CvT_abf34fer4_L_up)

# Perform the GO enrichment analysis
#go_enrichment <- enrichGO(gene          = top_genes,
#                          OrgDb         = org.At.tair.db,
#                          keyType       = "TAIR",
#                          ont           = "BP",
#                          pAdjustMethod = "BH",
#                          pvalueCutoff  = 0.05,
#                          qvalueCutoff  = 0.05,
#                          readable      = TRUE)

#p_go <- dotplot(go_enrichment, showCategory = 12) + 
#  ggtitle("Enriched GO: Upregulated in Col-0,abf3/4,fer-4,and abf3/4/fer4")

#output_dir <- "Combo/go2/wt_up_leaf"  # <-- change folder here
#output_file_path <- file.path(output_dir, "go_up_all_leaf.png")

#ggsave(filename = output_file_path, 
#       plot = p_go, 
#       dpi = 300, 
#       width = 8,
#       height = 6)



#### Root ####
## all up

gene_list <- list(
  CvT_Col0_R_up,
  CvT_abf34_R_up,
  CvT_fer4_R_up,
  CvT_abf34fer4_R_up
)

set_names = c(
  'col0 +',
  'abf3abf4 +',
  'fer4 +',
  'abf3abf4fer4 +'
)

output_file_path = "Combo/Ven/all_up_root.png"

venn.diagram(
  x = gene_list,
  category.names = set_names,
  
  # Saving arguments
  filename = output_file_path,
  imagetype = "png",
  
  # Formatting arguments
  main = "Upregulated Genes in Root for Col-0, abf3/4, fer-4, and abf3/4fer4",
  main.cex = 1.5,
  fill = c("#E69F00", "#56B4E9", "#009E73", "#163A90"),
  
  # High-quality output
  resolution = 300,
  compression = "lzw",
  
  # Font scaling
  cex = 1.75,
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontfamily = "sans",
  
  disable.logging = TRUE
)

## all down

gene_list <- list(
  CvT_Col0_R_down,
  CvT_abf34_R_down,
  CvT_fer4_R_down,
  CvT_abf34fer4_R_down
)

set_names = c(
  'col0 -',
  'abf3abf4 -',
  'fer4 -',
  'abf3abf4fer4 -'
)

output_file_path = "Combo/Ven/all_down_root.png"

venn.diagram(
  x = gene_list,
  category.names = set_names,
  
  # Saving arguments
  filename = output_file_path,
  imagetype = "png",
  
  # Formatting arguments
  main = "Downregulated Genes in Root for Col-0, abf3/4, fer-4, and abf3/4fer4",
  main.cex = 1.5,
  fill = c("#E69F00", "#56B4E9", "#009E73", "#163A90"),
  
  # High-quality output
  resolution = 300,
  compression = "lzw",
  
  # Font scaling
  cex = 1.75,
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontfamily = "sans",
  
  disable.logging = TRUE
)



#### Combined Images for Figures ####
# Create plots with optional labels
p1 <- image_to_plot("Venn/Both/CvT_col0_abf34_RL.png", "A")
p2 <- image_to_plot("GO/Both/C_col0_v_abf34_R_up.png", "B")
p3 <- image_to_plot("GO/Both/C_col0_v_abf34_R_down.png", "C")
p4 <- image_to_plot("GO/Both/C_col0_v_abf34_L_up.png", "D")
p5 <- image_to_plot("GO/Both/C_col0_v_abf34_L_down.png", "E")
p6 <- image_to_plot("GO/Both/C_col0_v_abf34_L_R_up.png", "F")

# Combine with precise control
combined <- plot_grid(
  p1, p2, p3, p4, p5, p6,
  ncol = 3,
  nrow = 2,
  rel_widths = c(1, 1),      # Relative widths
  rel_heights = c(1, 1, 1),   # Relative heights
  align = "hv",               # Align horizontally and vertically
  axis = "tblr",              # Align all sides
  label_size = 10,            # Label size
  hjust = 0,                  # Label horizontal adjustment
  vjust = 1                   # Label vertical adjustment
)

# Add white background to the entire combined plot
combined <- combined + 
  theme(plot.background = element_rect(fill = "white", color = NA))

# Save
save_plot("combined_figure_abf34_control_ven_go.png", combined, 
          base_width = 10,     # Width in inches
          base_height = 6,    # Height in inches
          dpi = 300,
          bg = "white")

# second figure creation

# Create plots with optional labels
p1 <- image_to_plot("Venn/Both/CvT_col0_abf34_RL_treatment.png", "A")
p2 <- image_to_plot("GO/Both/T_col0_v_abf34_R_only_up.png", "B")
p3 <- image_to_plot("GO/Both/T_col0_v_abf34_L_only_up.png", "C")
p4 <- image_to_plot("GO/Both/T_col0_v_abf34_R_only_down.png", "D")
p5 <- image_to_plot("GO/Both/T_col0_v_abf34_L_only_down.png", "E")
p6 <- image_to_plot("GO/Both/T_col0_v_abf34_L_R_up.png", "F")
p7 <- image_to_plot("GO/Both/T_col0_v_abf34_L_R_down.png", "G")
#p8 <- image_to_plot("GO/Both/T_col0_v_abf34_L_R_down_up.png", "H") no sig results
p8 <- image_to_plot("GO/Both/T_col0_v_abf34_R_L_down_up.png", "H")

# Combine with precise control
combined <- plot_grid(
  p1, p2, p3, p4, p5, p6, p7, p8,
  ncol = 4,
  nrow = 2,
  rel_widths = c(1, 1),      # Relative widths
  rel_heights = c(1, 1, 1),   # Relative heights
  align = "hv",               # Align horizontally and vertically
  axis = "tblr",              # Align all sides
  label_size = 5,            # Label size
  hjust = 0,                  # Label horizontal adjustment
  vjust = 1                   # Label vertical adjustment
)

# Add white background to the entire combined plot
combined <- combined + 
  theme(plot.background = element_rect(fill = "white", color = NA))

# Save
save_plot("combined_figure_abf34_treatment_ven_go.png", combined, 
          base_width = 10,     # Width in inches
          base_height = 5,    # Height in inches
          dpi = 300,
          bg = "white")

# third figure creation

# Create plots with optional labels
p1 <- image_to_plot("PCA/PCA_Leaf_Samples.png", "A")
p2 <- image_to_plot("PCA/PCA_Root_Samples.png", "B")

# Combine with precise control
combined <- plot_grid(
  p1, p2,
  ncol = 2,
  nrow = 1,
  rel_widths = c(1, 1),      # Relative widths
  rel_heights = c(1, 1, 1),   # Relative heights
  align = "hv",               # Align horizontally and vertically
  axis = "tblr",              # Align all sides
  label_size = 5,            # Label size
  hjust = 0,                  # Label horizontal adjustment
  vjust = 1                   # Label vertical adjustment
)

# Add white background to the entire combined plot
combined <- combined + 
  theme(plot.background = element_rect(fill = "white", color = NA))

# Save
save_plot("PCA/PCA_Root_Leaf_Samples_Combo.png", combined, 
          base_width = 10,     # Width in inches
          base_height = 5,    # Height in inches
          dpi = 300,
          bg = "white")






#### AI genereated pipelines ####
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.At.tair.db)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
  library(openxlsx)
})

graphics.off()

#### GO theme helpers ####

assign_theme <- function(description) {
  d <- tolower(description)
  
  dplyr::case_when(
    stringr::str_detect(d, "abscisic|\\baba\\b|water deprivation|osmotic|hyperosmotic|salt|desiccation|drought|stomatal") ~
      "ABA / Osmotic",
    stringr::str_detect(d, "reactive oxygen|\\bros\\b|hydrogen peroxide|oxidative stress|redox|oxidation-reduction|glutathione") ~
      "ROS / Redox",
    stringr::str_detect(d, "autophag|ubiquitin|prote(asome|in)|protein catabolic|polyubiquit|endoplasmic reticulum stress|protein repair") ~
      "Protein turnover / Autophagy",
    stringr::str_detect(d, "vacuol|endosome|multivesicular body|vesicle|copii|membrane organization|vesicle budding|cargo loading|peroxisome organization") ~
      "Trafficking / Vacuole",
    stringr::str_detect(d, "secondary metabol|phenylpropanoid|flavonoid|anthocyanin|lignin|terpenoid|glucosinolate|phytoalexin|pigment|wax|cutin|cuticle|porphyrin|tetrapyrrole|chlorophyll") ~
      "Secondary metabolism",
    stringr::str_detect(d, "fatty acid|lipid|glycerolipid|acyl-coa|carboxylic acid|organic acid|small molecule catabolic|catabolic process|glucose|sucrose|starch|disaccharide|oligosaccharide|glucan|amino acid|nucleobase|nucleoside|vitamin") ~
      "Primary metabolism",
    stringr::str_detect(d, "photosynth|chloroplast|plastid|photosystem|carbon fixation|nonphotochemical quenching") ~
      "Photosynthesis / Plastid",
    stringr::str_detect(d, "cell wall|cellulose|pectin|xyloglucan|callose|wall thickening|secondary cell wall|biogenesis") ~
      "Cell wall",
    stringr::str_detect(d, "defense response|immune|response to (fungus|bacterium|virus|insect)|wounding|phytoalexin") ~
      "Defense",
    stringr::str_detect(d, "auxin|ethylene|jasmon|salicylic|gibberellin|brassinosteroid") ~
      "Hormone crosstalk",
    stringr::str_detect(d, "transport|transmembrane|ion homeostasis|anion|cation|metal ion|aquaporin|water transport|sequestering") ~
      "Transport / Homeostasis",
    stringr::str_detect(d, "transcription|rna biosynthetic|regulation of gene expression|dna-templated|chromatin") ~
      "Transcription",
    stringr::str_detect(d, "signal transduction|signaling pathway|protein phosphorylation|kinase|phosphorelay|mapk|receptor") ~
      "Signaling",
    stringr::str_detect(d, "senescence|development|morphogenesis|differentiation|root|seed|seedling|circadian|phase transition") ~
      "Development / Senescence",
    stringr::str_detect(d, "response to stress|heat|cold|starvation|hypoxia|abiotic stimulus|toxic substance|chemical stress") ~
      "General stress",
    TRUE ~ "Other"
  )
}

desired_themes <- c(
  "ABA / Osmotic",
  "ROS / Redox",
  "Protein turnover / Autophagy",
  "Trafficking / Vacuole",
  "Secondary metabolism",
  "Primary metabolism",
  "Photosynthesis / Plastid",
  "Cell wall",
  "Defense",
  "Hormone crosstalk",
  "Transport / Homeostasis",
  "Transcription",
  "Signaling",
  "Development / Senescence",
  "General stress",
  "Other"
)

pretty_region_label <- function(key, set_ids, set_display_names = NULL) {
  bits <- strsplit(key, "")[[1]]
  in_sets <- set_ids[bits == "1"]
  
  if (is.null(set_display_names)) {
    nice <- in_sets
  } else {
    display_map <- stats::setNames(set_display_names, set_ids)
    nice <- unname(display_map[in_sets])
  }
  
  if (length(nice) == 4) return("Core (all 4)")
  if (length(nice) == 1) return(paste0(nice, " only"))
  paste(nice, collapse = " + ")
}

build_venn_regions_4 <- function(sets_named) {
  stopifnot(length(sets_named) == 4)
  stopifnot(!is.null(names(sets_named)))
  stopifnot(all(names(sets_named) != ""))
  
  set_ids <- names(sets_named)
  
  patterns <- expand.grid(
    rep(list(c(0, 1)), length(set_ids)),
    KEEP.OUT.ATTRS = FALSE
  )
  colnames(patterns) <- set_ids
  
  patterns <- patterns %>%
    dplyr::filter(rowSums(across(everything())) > 0)
  
  region_list <- list()
  region_info <- tibble::tibble()
  
  for (i in seq_len(nrow(patterns))) {
    row <- patterns[i, set_ids, drop = FALSE]
    key <- paste0(as.integer(row[1, ]), collapse = "")
    
    in_sets  <- set_ids[as.logical(as.integer(row[1, ]))]
    out_sets <- base::setdiff(set_ids, in_sets)
    
    genes_in <- Reduce(base::intersect, sets_named[in_sets])
    
    if (length(out_sets) > 0) {
      genes_out_union <- Reduce(base::union, sets_named[out_sets])
      genes_region <- base::setdiff(genes_in, genes_out_union)
    } else {
      genes_region <- genes_in
    }
    
    region_list[[key]] <- unique(as.character(genes_region))
    
    region_info <- dplyr::bind_rows(
      region_info,
      tibble::tibble(
        key = key,
        in_sets = paste(in_sets, collapse = "&"),
        n_genes = length(region_list[[key]])
      )
    )
  }
  
  region_info <- region_info %>% dplyr::arrange(dplyr::desc(n_genes))
  list(regions = region_list, info = region_info)
}

run_enrich_simplify <- function(gene_vec,
                                OrgDb = org.At.tair.db,
                                keyType = "TAIR",
                                ont = "BP",
                                pAdjustMethod = "BH",
                                pvalueCutoff = 0.05,
                                qvalueCutoff = 0.05,
                                simplify_cutoff = 0.7) {
  gene_vec <- unique(na.omit(gene_vec))
  if (length(gene_vec) < 10) return(NULL)
  
  ego <- enrichGO(
    gene          = gene_vec,
    OrgDb         = OrgDb,
    keyType       = keyType,
    ont           = ont,
    pAdjustMethod = pAdjustMethod,
    pvalueCutoff  = pvalueCutoff,
    qvalueCutoff  = qvalueCutoff,
    readable      = TRUE
  )
  
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) return(NULL)
  
  ego_s <- tryCatch({
    simplify(ego, cutoff = simplify_cutoff, by = "p.adjust", select_fun = min)
  }, error = function(e) {
    ego
  })
  
  ego_s
}

#### GO theme pipeline ####

run_venn_go_theme_pipeline <- function(
    case_label,
    gene_list_named,
    set_names,
    venn_title,
    out_dir_base = "Combo",
    go_ont = "BP"
) {
  stopifnot(is.list(gene_list_named), length(gene_list_named) == 4)
  stopifnot(!is.null(names(gene_list_named)))
  stopifnot(all(names(gene_list_named) != ""))
  stopifnot(length(set_names) == 4)
  
  gene_list_named <- lapply(gene_list_named, function(x) unique(as.character(x)))
  
  theme_dir <- file.path(out_dir_base, "go_theme")
  dir.create(theme_dir, recursive = TRUE, showWarnings = FALSE)
  
  heat_png  <- file.path(theme_dir, paste0(case_label, "_venn_go_theme_heatmap_counts.png"))
  excel_out <- file.path(theme_dir, paste0(case_label, "_venn_go_tables.xlsx"))
  
  venn_obj <- build_venn_regions_4(gene_list_named)
  regions <- venn_obj$regions
  region_info <- venn_obj$info
  
  set_ids <- names(gene_list_named)
  region_label_map <- setNames(
    vapply(
      names(regions),
      function(k) pretty_region_label(
        key = k,
        set_ids = set_ids,
        set_display_names = set_names
      ),
      character(1)
    ),
    names(regions)
  )
  
  region_genes <- dplyr::bind_rows(lapply(names(regions), function(k) {
    tibble::tibble(
      region_key = k,
      region = region_label_map[k],
      gene = regions[[k]]
    )
  }))
  
  go_by_region <- lapply(regions, run_enrich_simplify, ont = go_ont)
  
  go_long <- dplyr::bind_rows(lapply(names(go_by_region), function(key) {
    ego <- go_by_region[[key]]
    if (is.null(ego)) return(NULL)
    
    as.data.frame(ego) %>%
      dplyr::transmute(
        region_key = key,
        region = region_label_map[key],
        ID = ID,
        Description = Description,
        theme = assign_theme(Description)
      )
  }))
  
  if (is.null(go_long) || nrow(go_long) == 0) {
    warning(paste0("[", case_label, "] No GO enrichment results. Exporting regions only."))
    
    theme_counts_full <- tidyr::expand_grid(
      region_key = names(regions),
      theme = desired_themes
    ) %>%
      dplyr::mutate(
        region = unname(region_label_map[region_key]),
        term_count = 0
      ) %>%
      dplyr::select(region_key, region, theme, term_count)
    
    mat_counts_df <- as.data.frame(matrix(
      0,
      nrow = length(regions),
      ncol = length(desired_themes),
      dimnames = list(
        make.unique(unname(region_label_map[names(regions)])),
        desired_themes
      )
    ))
  } else {
    go_long <- go_long %>%
      dplyr::mutate(theme = dplyr::if_else(is.na(theme) | theme == "", "Other", theme))
    
    theme_counts <- go_long %>%
      dplyr::count(region_key, region, theme, name = "term_count")
    
    theme_counts_full <- theme_counts %>%
      tidyr::complete(
        tidyr::nesting(region_key, region),
        theme = desired_themes,
        fill = list(term_count = 0)
      )
    
    mat_counts_df <- theme_counts_full %>%
      tidyr::pivot_wider(
        names_from = theme,
        values_from = term_count,
        values_fill = 0
      ) %>%
      as.data.frame()
    
    rownames(mat_counts_df) <- make.unique(mat_counts_df$region)
    mat_counts_df$region_key <- NULL
    mat_counts_df$region <- NULL
  }
  
  mat_counts <- as.matrix(mat_counts_df)
  mat_counts[is.na(mat_counts)] <- 0
  storage.mode(mat_counts) <- "numeric"
  maxv <- max(mat_counts, na.rm = TRUE)
  
  pretty_case <- tools::toTitleCase(gsub("_", " ", case_label))
  heatmap_title <- paste0("GO Functional Themes Across Venn Regions – ", pretty_case)
  
  if (maxv == 0) {
    col_fun <- circlize::colorRamp2(c(0, 0.5, 1), c("white", "skyblue", "navy"))
  } else {
    col_fun <- circlize::colorRamp2(
      c(0, ceiling(maxv / 2), maxv),
      c("white", "skyblue", "navy")
    )
  }
  
  png(heat_png, width = 2000, height = 900, res = 150)
  
  ht <- Heatmap(
    mat_counts,
    name = "Count",
    col = col_fun,
    column_title = heatmap_title,
    column_title_gp = gpar(fontsize = 18, fontface = "bold"),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    rect_gp = gpar(col = "black", lwd = 1),
    row_names_side = "right",
    column_names_rot = 90,
    cell_fun = function(j, i, x, y, w, h, fill) {
      val <- mat_counts[i, j]
      if (!is.na(val) && val > 0) {
        grid.text(
          label = as.integer(val),
          x = x, y = y,
          gp = gpar(
            col = ifelse(val >= 18, "white", "black"),
            fontsize = 10
          )
        )
      }
    }
  )
  
  draw(ht)
  dev.off()
  
  wb <- createWorkbook()
  
  addWorksheet(wb, "region_info")
  writeData(wb, "region_info", region_info)
  
  addWorksheet(wb, "region_genes")
  writeData(wb, "region_genes", region_genes)
  
  addWorksheet(wb, "go_long")
  if (is.null(go_long) || nrow(go_long) == 0) {
    writeData(wb, "go_long", tibble::tibble())
  } else {
    writeData(wb, "go_long", go_long)
  }
  
  addWorksheet(wb, "theme_counts_full")
  writeData(wb, "theme_counts_full", theme_counts_full)
  
  addWorksheet(wb, "heatmap_matrix")
  mat_export <- cbind(region = rownames(mat_counts_df), mat_counts_df)
  writeData(wb, "heatmap_matrix", mat_export)
  
  saveWorkbook(wb, excel_out, overwrite = TRUE)
  
  cat("\n============================\n")
  cat("DONE:", case_label, "\n")
  cat("Heatmap PNG: ", heat_png, "\n")
  cat("Excel:       ", excel_out, "\n")
  cat("============================\n\n")
  
  invisible(list(
    case_label = case_label,
    heat_png = heat_png,
    excel_out = excel_out,
    region_info = region_info,
    region_genes = region_genes,
    go_long = go_long,
    theme_counts_full = theme_counts_full,
    mat_counts = mat_counts
  ))
}

#### Original 4 gene lists ####

leaf_down_gene_list <- list(
  Col0 = CvT_Col0_L_down,
  abf34 = CvT_abf34_L_down,
  fer4 = CvT_fer4_L_down,
  abf34fer4 = CvT_abf34fer4_L_down
)

root_up_gene_list <- list(
  Col0 = CvT_Col0_R_up,
  abf34 = CvT_abf34_R_up,
  fer4 = CvT_fer4_R_up,
  abf34fer4 = CvT_abf34fer4_R_up
)

leaf_up_gene_list <- list(
  Col0 = CvT_Col0_L_up,
  abf34 = CvT_abf34_L_up,
  fer4 = CvT_fer4_L_up,
  abf34fer4 = CvT_abf34fer4_L_up
)

root_down_gene_list <- list(
  Col0 = CvT_Col0_R_down,
  abf34 = CvT_abf34_R_down,
  fer4 = CvT_fer4_R_down,
  abf34fer4 = CvT_abf34fer4_R_down
)

# GO theme pipeline runs

run_venn_go_theme_pipeline(
  case_label = "leaf_down",
  gene_list_named = leaf_down_gene_list,
  set_names = c("col0 -", "abf3abf4 -", "fer4 -", "abf3abf4fer4 -"),
  venn_title = "Downregulated Genes in Leaf for Col-0, abf3/4, fer-4, and abf3/4fer4"
)

run_venn_go_theme_pipeline(
  case_label = "root_up",
  gene_list_named = root_up_gene_list,
  set_names = c("col0 +", "abf3abf4 +", "fer4 +", "abf3abf4fer4 +"),
  venn_title = "Upregulated Genes in Root for Col-0, abf3/4, fer-4, and abf3/4fer4"
)

run_venn_go_theme_pipeline(
  case_label = "leaf_up",
  gene_list_named = leaf_up_gene_list,
  set_names = c("col0 +", "abf3abf4 +", "fer4 +", "abf3abf4fer4 +"),
  venn_title = "Upregulated Genes in Leaf for Col-0, abf3/4, fer-4, and abf3/4fer4"
)

run_venn_go_theme_pipeline(
  case_label = "root_down",
  gene_list_named = root_down_gene_list,
  set_names = c("col0 -", "abf3abf4 -", "fer4 -", "abf3abf4fer4 -"),
  venn_title = "Downregulated Genes in Root for Col-0, abf3/4, fer-4, and abf3/4fer4"
)

#### Upsets Plots ####
# SIMPLE DIRECT UPSET PLOTS FOR ORIGINAL 4 RUNS
# uses the same structure as the working professor block

library(UpSetR)
library(grid)

dir.create(file.path("Combo", "UpSet"), recursive = TRUE, showWarnings = FALSE)

# LEAF UP

leaf_up_plot_list <- list(
  "col0 +" = unique(CvT_Col0_L_up),
  "abf3abf4 +" = unique(CvT_abf34_L_up),
  "fer4 +" = unique(CvT_fer4_L_up),
  "abf3abf4fer4 +" = unique(CvT_abf34fer4_L_up)
)

leaf_up_input <- fromList(leaf_up_plot_list)
leaf_up_max <- max(colSums(leaf_up_input))

png(
  filename = file.path("Combo", "UpSet", "leaf_up_upset.png"),
  width = 3200,
  height = 1900,
  res = 250
)

upset(
  leaf_up_input,
  nsets = 4,
  sets = c("col0 +", "abf3abf4 +", "fer4 +", "abf3abf4fer4 +"),
  keep.order = TRUE,
  order.by = c("freq", "degree"),
  mb.ratio = c(0.62, 0.38),
  mainbar.y.max = leaf_up_max * 1.08,
  show.numbers = "yes",
  number.angles = 0,
  point.size = 4,
  line.size = 1.3,
  text.scale = c(1.8, 1.8, 1.5, 1.3, 1.6, 2.4),
  mainbar.y.label = "Intersection size",
  sets.x.label = "Set size"
)

grid.text(
  "Upregulated Genes in Leaf for Col-0, abf3/4, fer-4, and abf3/4fer4",
  x = 0.61,
  y = 0.955,
  gp = gpar(fontsize = 17, fontface = "bold")
)

dev.off()

# LEAF DOWN

leaf_down_plot_list <- list(
  "col0 -" = unique(CvT_Col0_L_down),
  "abf3abf4 -" = unique(CvT_abf34_L_down),
  "fer4 -" = unique(CvT_fer4_L_down),
  "abf3abf4fer4 -" = unique(CvT_abf34fer4_L_down)
)

leaf_down_input <- fromList(leaf_down_plot_list)
leaf_down_max <- max(colSums(leaf_down_input))

png(
  filename = file.path("Combo", "UpSet", "leaf_down_upset.png"),
  width = 3200,
  height = 1900,
  res = 250
)

upset(
  leaf_down_input,
  nsets = 4,
  sets = c("col0 -", "abf3abf4 -", "fer4 -", "abf3abf4fer4 -"),
  keep.order = TRUE,
  order.by = c("freq", "degree"),
  mb.ratio = c(0.62, 0.38),
  mainbar.y.max = leaf_down_max * 1.08,
  show.numbers = "yes",
  number.angles = 0,
  point.size = 4,
  line.size = 1.3,
  text.scale = c(1.8, 1.8, 1.5, 1.3, 1.6, 2.4),
  mainbar.y.label = "Intersection size",
  sets.x.label = "Set size"
)

grid.text(
  "Downregulated Genes in Leaf for Col-0, abf3/4, fer-4, and abf3/4fer4",
  x = 0.61,
  y = 0.955,
  gp = gpar(fontsize = 17, fontface = "bold")
)

dev.off()

# ROOT UP

root_up_plot_list <- list(
  "col0 +" = unique(CvT_Col0_R_up),
  "abf3abf4 +" = unique(CvT_abf34_R_up),
  "fer4 +" = unique(CvT_fer4_R_up),
  "abf3abf4fer4 +" = unique(CvT_abf34fer4_R_up)
)

root_up_input <- fromList(root_up_plot_list)
root_up_max <- max(colSums(root_up_input))

png(
  filename = file.path("Combo", "UpSet", "root_up_upset.png"),
  width = 3200,
  height = 1900,
  res = 250
)

upset(
  root_up_input,
  nsets = 4,
  sets = c("col0 +", "abf3abf4 +", "fer4 +", "abf3abf4fer4 +"),
  keep.order = TRUE,
  order.by = c("freq", "degree"),
  mb.ratio = c(0.62, 0.38),
  mainbar.y.max = root_up_max * 1.08,
  show.numbers = "yes",
  number.angles = 0,
  point.size = 4,
  line.size = 1.3,
  text.scale = c(1.8, 1.8, 1.5, 1.3, 1.6, 2.4),
  mainbar.y.label = "Intersection size",
  sets.x.label = "Set size"
)

grid.text(
  "Upregulated Genes in Root for Col-0, abf3/4, fer-4, and abf3/4fer4",
  x = 0.61,
  y = 0.955,
  gp = gpar(fontsize = 17, fontface = "bold")
)

dev.off()

# ROOT DOWN

root_down_plot_list <- list(
  "col0 -" = unique(CvT_Col0_R_down),
  "abf3abf4 -" = unique(CvT_abf34_R_down),
  "fer4 -" = unique(CvT_fer4_R_down),
  "abf3abf4fer4 -" = unique(CvT_abf34fer4_R_down)
)

root_down_input <- fromList(root_down_plot_list)
root_down_max <- max(colSums(root_down_input))

png(
  filename = file.path("Combo", "UpSet", "root_down_upset.png"),
  width = 3200,
  height = 1900,
  res = 250
)

upset(
  root_down_input,
  nsets = 4,
  sets = c("col0 -", "abf3abf4 -", "fer4 -", "abf3abf4fer4 -"),
  keep.order = TRUE,
  order.by = c("freq", "degree"),
  mb.ratio = c(0.62, 0.38),
  mainbar.y.max = root_down_max * 1.08,
  show.numbers = "yes",
  number.angles = 0,
  point.size = 4,
  line.size = 1.3,
  text.scale = c(1.8, 1.8, 1.5, 1.3, 1.6, 2.4),
  mainbar.y.label = "Intersection size",
  sets.x.label = "Set size"
)

grid.text(
  "Downregulated Genes in Root for Col-0, abf3/4, fer-4, and abf3/4fer4",
  x = 0.61,
  y = 0.955,
  gp = gpar(fontsize = 17, fontface = "bold")
)

dev.off()


#### Outputs ####

list.files(file.path("Combo", "UpSet"), pattern = "\\.png$", full.names = TRUE)

# Professor mixed comparisons

col_fer_mix_gene_root_list <- list(
  "col0 +" = unique(CvT_Col0_R_up),
  "col0 -" = unique(CvT_Col0_R_down),
  "fer4 +" = unique(C_col0_v_fer4_R_up),
  "fer4 -" = unique(C_col0_v_fer4_R_down)
)

col_fer_mix_gene_leaf_list <- list(
  "col0 +" = unique(CvT_Col0_L_up),
  "col0 -" = unique(CvT_Col0_L_down),
  "fer4 +" = unique(C_col0_v_fer4_L_up),
  "fer4 -" = unique(C_col0_v_fer4_L_down)
)

# GO theme pipeline runs for mixed comparisons

run_venn_go_theme_pipeline(
  case_label = "col_CtoT_vs_fertocol_control_root",
  gene_list_named = col_fer_mix_gene_root_list,
  set_names = c("col0 +", "col0 -", "fer4 +", "fer4 -"),
  venn_title = "WT Control to ABA DEGs vs WT Control to fer-4 Control in Root"
)

run_venn_go_theme_pipeline(
  case_label = "col_CtoT_vs_fertocol_control_leaf",
  gene_list_named = col_fer_mix_gene_leaf_list,
  set_names = c("col0 +", "col0 -", "fer4 +", "fer4 -"),
  venn_title = "WT Control to ABA DEGs vs WT Control to fer-4 Control in Leaf"
)

library(UpSetR)
library(grid)

# make output folder

dir.create(file.path("Combo", "UpSet"), recursive = TRUE, showWarnings = FALSE)

# ROOT gene list

col_fer_mix_gene_root_list <- list(
  "col0 +" = unique(CvT_Col0_R_up),
  "col0 -" = unique(CvT_Col0_R_down),
  "fer4 +" = unique(C_col0_v_fer4_R_up),
  "fer4 -" = unique(C_col0_v_fer4_R_down)
)

# LEAF gene list
col_fer_mix_gene_leaf_list <- list(
  "col0 +" = unique(CvT_Col0_L_up),
  "col0 -" = unique(CvT_Col0_L_down),
  "fer4 +" = unique(C_col0_v_fer4_L_up),
  "fer4 -" = unique(C_col0_v_fer4_L_down)
)

# ROOT plot

root_input <- fromList(col_fer_mix_gene_root_list)
root_max <- max(colSums(root_input))

png(
  filename = file.path("Combo", "UpSet", "col_CtoT_vs_fertocol_control_root_upset.png"),
  width = 3200,
  height = 1900,
  res = 250
)

upset(
  root_input,
  nsets = 4,
  sets = c("col0 +", "col0 -", "fer4 +", "fer4 -"),
  keep.order = TRUE,
  order.by = c("freq", "degree"),
  mb.ratio = c(0.62, 0.38),
  mainbar.y.max = root_max * 1.08,
  show.numbers = "yes",
  number.angles = 0,
  point.size = 4,
  line.size = 1.3,
  text.scale = c(1.8, 1.8, 1.5, 1.3, 1.6, 2.4),
  mainbar.y.label = "Intersection size",
  sets.x.label = "Set size"
)

grid.text(
  "WT Control to ABA DEGs\nvs WT Control to fer-4 Control in Root",
  x = 0.61,
  y = 0.955,
  gp = gpar(fontsize = 17, fontface = "bold")
)

dev.off()

# LEAF plot
leaf_input <- fromList(col_fer_mix_gene_leaf_list)
leaf_max <- max(colSums(leaf_input))

png(
  filename = file.path("Combo", "UpSet", "col_CtoT_vs_fertocol_control_leaf_upset.png"),
  width = 3200,
  height = 1900,
  res = 250
)

upset(
  leaf_input,
  nsets = 4,
  sets = c("col0 +", "col0 -", "fer4 +", "fer4 -"),
  keep.order = TRUE,
  order.by = c("freq", "degree"),
  mb.ratio = c(0.62, 0.38),
  mainbar.y.max = leaf_max * 1.08,
  show.numbers = "yes",
  number.angles = 0,
  point.size = 4,
  line.size = 1.3,
  text.scale = c(1.8, 1.8, 1.5, 1.3, 1.6, 2.4),
  mainbar.y.label = "Intersection size",
  sets.x.label = "Set size"
)

grid.text(
  "WT Control to ABA DEGs\nvs WT Control to fer-4 Control in Leaf",
  x = 0.61,
  y = 0.955,
  gp = gpar(fontsize = 17, fontface = "bold")
)

dev.off()

# check saved files

list.files(file.path("Combo", "UpSet"), pattern = "\\.png$")

# GO dotplots for selected partitions

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.At.tair.db)
  library(ggplot2)
})

dir.create("Combo/Go", showWarnings = FALSE, recursive = TRUE)

leaf_left_partition <- setdiff(
  base::intersect(T_col0_v_fer4_L_up, CvT_Col0_L_up),
  base::union(CvT_fer4_L_down, C_col0_v_fer4_L_down)
)

leaf_right_partition <- setdiff(
  base::intersect(CvT_fer4_L_down, C_col0_v_fer4_L_down),
  base::union(T_col0_v_fer4_L_up, CvT_Col0_L_up)
)

root_left_partition <- setdiff(
  base::intersect(T_col0_v_fer4_R_up, CvT_Col0_R_up),
  base::union(CvT_fer4_R_down, C_col0_v_fer4_R_down)
)

root_right_partition <- setdiff(
  base::intersect(CvT_fer4_R_down, C_col0_v_fer4_R_down),
  base::union(T_col0_v_fer4_R_up, CvT_Col0_R_up)
)

cat("Leaf left partition:", length(leaf_left_partition), "genes\n")
cat("Leaf right partition:", length(leaf_right_partition), "genes\n")
cat("Root left partition:", length(root_left_partition), "genes\n")
cat("Root right partition:", length(root_right_partition), "genes\n")

run_partition_go_dotplot <- function(gene_list, plot_title, output_file_path) {
  gene_list <- unique(as.character(gene_list))
  gene_list <- gene_list[!is.na(gene_list) & gene_list != ""]
  
  if (length(gene_list) == 0) {
    message("No genes found for: ", plot_title)
    return(NULL)
  }
  
  go_enrichment <- enrichGO(
    gene          = gene_list,
    OrgDb         = org.At.tair.db,
    keyType       = "TAIR",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
  
  go_df <- as.data.frame(go_enrichment)
  
  if (nrow(go_df) == 0) {
    message("No significant GO terms for: ", plot_title)
    return(go_enrichment)
  }
  
  p <- dotplot(go_enrichment, showCategory = 12) +
    ggtitle(plot_title)
  
  ggsave(
    filename = output_file_path,
    plot = p,
    dpi = 300,
    width = 8,
    height = 6
  )
  
  return(go_enrichment)
}

go_leaf_left <- run_partition_go_dotplot(
  gene_list = leaf_left_partition,
  plot_title = "Enriched GO: Upregulated in WT (ABA) and FER (control) in leaf",
  output_file_path = "Combo/Go/leaf_left_partition_go.png"
)

go_leaf_right <- run_partition_go_dotplot(
  gene_list = leaf_right_partition,
  plot_title = "Enriched GO: Downregulated in WT (ABA) and FER (control) in leaf",
  output_file_path = "Combo/Go/leaf_right_partition_go.png"
)

go_root_left <- run_partition_go_dotplot(
  gene_list = root_left_partition,
  plot_title = "Enriched GO: Upregulated in WT (ABA) and FER (control) in root",
  output_file_path = "Combo/Go/root_left_partition_go.png"
)

go_root_right <- run_partition_go_dotplot(
  gene_list = root_right_partition,
  plot_title = "Enriched GO: Downregulated in WT (ABA) and FER (control) in root",
  output_file_path = "Combo/Go/root_right_partition_go.png"
)



#### Additional Image Combinations ####
#### Combined GO-only Figures (2 rows x 3 columns) ####
#### NOTE: Venns removed. These are GO panels only. ####

dir.create("Combo/Combined", recursive = TRUE, showWarnings = FALSE)

# Placeholder function (for missing GO results)
no_go_tile <- function(title_text) {
  ggplot() +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
    annotate("text",
             x = 0.5, y = 0.70,
             label = title_text,
             size = 4,
             fontface = "bold",
             hjust = 0.5) +
    annotate("text",
             x = 0.5, y = 0.45,
             label = "No significant GO terms returned\nat selected cutoffs",
             size = 3.8,
             hjust = 0.5) +
    theme_void() +
    theme(
      plot.margin = margin(10, 10, 10, 10),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

#### GO-only Figure (Leaf): WT vs abf3/4 ####

p1 <- image_to_plot("Combo/go2/wt_abf34_leaf/go_up_col0_and_abf34_leaf.png")
p2 <- image_to_plot("Combo/go2/wt_abf34_leaf/go_down_col0_and_abf34_leaf.png")
p3 <- image_to_plot("Combo/go2/wt_abf34_leaf/go_up_col0_only_leaf.png")
p4 <- image_to_plot("Combo/go2/wt_abf34_leaf/go_down_col0_only_leaf.png")
p5 <- image_to_plot("Combo/go2/wt_abf34_leaf/go_up_abf34_only_leaf.png")
p6 <- image_to_plot("Combo/go2/wt_abf34_leaf/go_down_abf34_only_leaf.png")

combined <- plot_grid(
  p1, p2, p3, p4, p5, p6,
  ncol = 3,
  nrow = 2,
  labels = c("A","B","C","D","E","F"),
  label_size = 14,
  label_fontface = "bold"
)

combined <- combined + theme(plot.background = element_rect(fill = "white", color = NA))

save_plot("Combo/Combined/combined_leaf_wt_abf34_go6.png", combined,
          base_width = 14, base_height = 8, dpi = 300, bg = "white")


#### GO-only Figure (Leaf): WT vs fer-4 ####

p1 <- image_to_plot("Combo/go2/wt_fer4_leaf/go_up_col0_and_fer4_leaf.png")
p2 <- image_to_plot("Combo/go2/wt_fer4_leaf/go_down_col0_and_fer4_leaf.png")
p3 <- image_to_plot("Combo/go2/wt_fer4_leaf/go_up_col0_only_leaf.png")
p4 <- image_to_plot("Combo/go2/wt_fer4_leaf/go_down_col0_only_leaf.png")
p5 <- image_to_plot("Combo/go2/wt_fer4_leaf/go_up_fer4_only_leaf.png")
p6 <- image_to_plot("Combo/go2/wt_fer4_leaf/go_down_fer4_only_leaf.png")

combined <- plot_grid(
  p1, p2, p3, p4, p5, p6,
  ncol = 3,
  nrow = 2,
  labels = c("A","B","C","D","E","F"),
  label_size = 14,
  label_fontface = "bold"
)

combined <- combined + theme(plot.background = element_rect(fill = "white", color = NA))

save_plot("Combo/Combined/combined_leaf_wt_fer4_go6.png", combined,
          base_width = 14, base_height = 8, dpi = 300, bg = "white")


#### GO-only Figure (Leaf): WT vs abf3/4 fer-4 ####

p1 <- image_to_plot("Combo/go2/wt_abf34fer4_leaf/go_up_col0_and_abf34fer4_leaf.png")
p2 <- image_to_plot("Combo/go2/wt_abf34fer4_leaf/go_down_col0_and_abf34fer4_leaf.png")
p3 <- image_to_plot("Combo/go2/wt_abf34fer4_leaf/go_up_col0_only_leaf.png")
p4 <- image_to_plot("Combo/go2/wt_abf34fer4_leaf/go_down_col0_only_leaf.png")
p5 <- image_to_plot("Combo/go2/wt_abf34fer4_leaf/go_up_abf34fer4_only_leaf.png")
p6 <- image_to_plot("Combo/go2/wt_abf34fer4_leaf/go_down_abf34fer4_only_leaf.png")

combined <- plot_grid(
  p1, p2, p3, p4, p5, p6,
  ncol = 3,
  nrow = 2,
  labels = c("A","B","C","D","E","F"),
  label_size = 14,
  label_fontface = "bold"
)

combined <- combined + theme(plot.background = element_rect(fill = "white", color = NA))

save_plot("Combo/Combined/combined_leaf_wt_abf34fer4_go6.png", combined,
          base_width = 14, base_height = 8, dpi = 300, bg = "white")


#### GO-only Figure (Root): WT vs abf3/4 ####

p1 <- image_to_plot("Combo/go2/wt_abf34_root/go_up_col0_and_abf34_root.png")
p2 <- image_to_plot("Combo/go2/wt_abf34_root/go_down_col0_and_abf34_root.png")
p3 <- image_to_plot("Combo/go2/wt_abf34_root/go_up_col0_only_root.png")
p4 <- image_to_plot("Combo/go2/wt_abf34_root/go_down_col0_only_root.png")
p5 <- image_to_plot("Combo/go2/wt_abf34_root/go_up_abf34_only_root.png")
p6 <- image_to_plot("Combo/go2/wt_abf34_root/go_down_abf34_only_root.png")

combined <- plot_grid(
  p1, p2, p3, p4, p5, p6,
  ncol = 3,
  nrow = 2,
  labels = c("A","B","C","D","E","F"),
  label_size = 14,
  label_fontface = "bold"
)

combined <- combined + theme(plot.background = element_rect(fill = "white", color = NA))

save_plot("Combo/Combined/combined_root_wt_abf34_go6.png", combined,
          base_width = 14, base_height = 8, dpi = 300, bg = "white")


#### GO-only Figure (Root): WT vs fer-4 (C and E = no GO terms) ####

p1 <- image_to_plot("Combo/go2/wt_fer4_root/go_up_col0_and_fer4_root.png")
p2 <- image_to_plot("Combo/go2/wt_fer4_root/go_down_col0_and_fer4_root.png")

# C = Col0 only up (no enrichment)
p3 <- no_go_tile("Col0 Only (Upregulated) – Root")

p4 <- image_to_plot("Combo/go2/wt_fer4_root/go_down_col0_only_root.png")

# E = fer-4 only up (no enrichment)
p5 <- no_go_tile("fer-4 Only (Upregulated) – Root")

p6 <- image_to_plot("Combo/go2/wt_fer4_root/go_down_fer4_only_root.png")

combined <- plot_grid(
  p1, p2, p3, p4, p5, p6,
  ncol = 3,
  nrow = 2,
  labels = c("A","B","C","D","E","F"),
  label_size = 14,
  label_fontface = "bold"
)

combined <- combined + theme(plot.background = element_rect(fill = "white", color = NA))

save_plot("Combo/Combined/combined_root_wt_fer4_go6.png", combined,
          base_width = 14, base_height = 8, dpi = 300, bg = "white")


#### GO-only Figure (Root): WT vs abf3/4 fer-4 ####

p1 <- image_to_plot("Combo/go2/wt_abf34fer4_root/go_up_col0_and_abf34fer4_root.png")
p2 <- image_to_plot("Combo/go2/wt_abf34fer4_root/go_down_col0_and_abf34fer4_root.png")
p3 <- image_to_plot("Combo/go2/wt_abf34fer4_root/go_up_col0_only_root.png")
p4 <- image_to_plot("Combo/go2/wt_abf34fer4_root/go_down_col0_only_root.png")
p5 <- image_to_plot("Combo/go2/wt_abf34fer4_root/go_up_abf34fer4_only_root.png")
p6 <- image_to_plot("Combo/go2/wt_abf34fer4_root/go_down_abf34fer4_only_root.png")

combined <- plot_grid(
  p1, p2, p3, p4, p5, p6,
  ncol = 3,
  nrow = 2,
  labels = c("A","B","C","D","E","F"),
  label_size = 14,
  label_fontface = "bold"
)

combined <- combined + theme(plot.background = element_rect(fill = "white", color = NA))

save_plot("Combo/Combined/combined_root_wt_abf34fer4_go6.png", combined,
          base_width = 14, base_height = 8, dpi = 300, bg = "white")
#### ####


