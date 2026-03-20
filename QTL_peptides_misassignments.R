#### define parameters ########################################################

setwd("/cellfile/cellnet/LiPQTL/conservation_analysis/")

#### load libraries ##########################################################

library(dplyr)
library(ggplot2)

#### load data ################################################################

SNP_offspring_final <- readRDS("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/SNP_offspring.RDS")
RM_LiP_ratio_final <- readRDS("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/RM_LiP_ratio.RDS")
BY_LiP_ratio_final <- readRDS("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/BY_LiP_ratio.RDS")
peptide_SNP_single <- readRDS("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/peptide_SNP_single_AA.RDS")
TrP_proteotypic_RM <- readRDS("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/TrP_proteotypic_RM.RDS")
TrP_proteotypic_BY <- readRDS("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/TrP_proteotypic_BY.RDS")
LiP_proteotypic_RM <- readRDS("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/LiP_proteotypic_RM.RDS")
LiP_proteotypic_BY <- readRDS("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/LiP_proteotypic_BY.RDS")

LiP_meta <- read.delim("/cellfile/cellnet/lipQTL/data/rawdata/LiP_meta.txt")
TrP_meta <- read.delim("/cellfile/cellnet/lipQTL/data/rawdata/Trp_meta.txt")

#### data analysis ############################################################

## compare false positive with true positive ratios for parental strains
# RM peptide variant
mean_false_BY <- NULL
mean_true_RM <- NULL

for(i in 1:nrow(RM_LiP_ratio_final)){
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_ratio_i <- RM_LiP_ratio_final[i,]
  
  mean_false_BY_i <- mean(RM_ratio_i[SNP_offspring_i == 0], na.rm = T)
  mean_true_RM_i <- mean(RM_ratio_i[SNP_offspring_i == 1], na.rm = T)
  
  mean_false_BY[i] <- mean_false_BY_i
  mean_true_RM[i] <- mean_true_RM_i
}

# plot false against true effect sizes
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/mean_false_BY_ratios.png", 
    width = 800, 
    height = 600)
par(cex=1.7)
plot(mean_false_BY, mean_true_RM)
abline(a=0, b=1)
dev.off()

cor(mean_false_BY, mean_true_RM, use = "pair")

# BY peptide variant
mean_false_RM <- NULL
mean_true_BY <- NULL

for(i in 1:nrow(BY_LiP_ratio_final)){
  SNP_offspring_i <- SNP_offspring_final[i,]
  BY_ratio_i <- BY_LiP_ratio_final[i,]
  
  mean_false_RM_i <- mean(BY_ratio_i[SNP_offspring_i == 1], na.rm = T)
  mean_true_BY_i <- mean(BY_ratio_i[SNP_offspring_i == 0], na.rm = T)
  
  mean_false_RM[i] <- mean_false_RM_i
  mean_true_BY[i] <- mean_true_BY_i
}

# plot false against true effect sizes
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignmentss/mean_false_RM_ratios.png", 
    width = 800, 
    height = 600)
par(cex=1.7)
plot(mean_false_RM, mean_true_BY)
abline(a=0, b=1)
dev.off()

cor(mean_false_RM, mean_true_BY, use = "pair")

## compare false positive with true positive ratios, whole offspring

# true positive ratios
true_fold_change <- NULL

for(i in 1:nrow(peptide_SNP_single)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_ratio_i <- RM_LiP_ratio_final[i,]
  BY_ratio_i <- BY_LiP_ratio_final[i,]
  
  RM_mean_i <- mean(RM_ratio_i[SNP_offspring_i == 1], na.rm = T)
  BY_mean_i <- mean(BY_ratio_i[SNP_offspring_i == 0], na.rm = T)
  
  fold_change_i <- RM_mean_i - BY_mean_i
  
  true_fold_change[i] <- fold_change_i
  
}

# false positive ratios
false_fold_change <- NULL

for(i in 1:nrow(peptide_SNP_single)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_ratio_i <- RM_LiP_ratio_final[i,]
  BY_ratio_i <- BY_LiP_ratio_final[i,]
  
  RM_mean_i <- mean(RM_ratio_i[SNP_offspring_i == 0], na.rm = T)
  BY_mean_i <- mean(BY_ratio_i[SNP_offspring_i == 1], na.rm = T)
  
  fold_change_i <- RM_mean_i - BY_mean_i
  
  false_fold_change[i] <- fold_change_i
  
}

# only retain peptides with false and true fold change
fold_change_both <- !is.na(false_fold_change) & !is.na(true_fold_change)
true_fold_change <- true_fold_change[fold_change_both]
false_fold_change <- false_fold_change[fold_change_both]

# plot false fold changes against true fold changes
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/true_false_fold_changes.png", 
    width = 800, 
    height = 600)
par(cex=1.7)
plot(false_fold_change, true_fold_change)
abline(a=0, b=1)
dev.off()

cor(false_fold_change, true_fold_change)

### compare mean abundances for correct and incorrect peptide variants

## TrP abundances
TrP_RM <- TrP_proteotypic_RM
TrP_BY <- TrP_proteotypic_BY

# adapt RM and BY names
names(TrP_RM)[3:112] <- gsub(x = names(TrP_RM)[3:112], 
                             pattern = "__.*",replacement = "")

names(TrP_BY)[3:112] <- gsub(x = names(TrP_BY)[3:112], 
                             pattern = "__.*",replacement = "")

# adapt BY peptide order and rows to SNP single AA table
TrP_BY_matched <- TrP_BY[match(peptide_SNP_single$BY_Peptide, 
                               TrP_BY$Peptide), ]

# adapt RM peptide order and rows to SNP single AA table
TrP_RM_matched <- TrP_RM[match(peptide_SNP_single$Peptide, 
                               TrP_RM$Peptide), ]

# adapt to same format
TrP_RM_final <- TrP_RM_matched[,3:134]
TrP_BY_final <- TrP_BY_matched[,3:134]
rownames(TrP_RM_final) <- NULL
rownames(TrP_BY_final) <- NULL

# RM correct peptide variants
TrP_RM_mean_true <- NULL

for(i in 1:nrow(TrP_RM_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_abund_i <- TrP_RM_final[i,]
  BY_abund_i <- TrP_BY_final[i,]
  
  RM_i <- RM_abund_i[SNP_offspring_i == 1]
  BY_i <- BY_abund_i[SNP_offspring_i == 1]
  RM_filtered_i <- RM_i[!is.na(RM_i) & is.na(BY_i)]
  RM_mean_i <- mean(RM_filtered_i)
  
  TrP_RM_mean_true[i] <- RM_mean_i
}

# RM incorrect peptide variants
TrP_RM_mean_false <- NULL

for(i in 1:nrow(TrP_BY_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  BY_abund_i <- TrP_BY_final[i,]
  
  RM_mean_i <- mean(BY_abund_i[SNP_offspring_i == 1], na.rm = T)
  
  TrP_RM_mean_false[i] <- RM_mean_i
}

# BY correct peptide variants
TrP_BY_mean_true <- NULL

for(i in 1:nrow(TrP_BY_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  BY_abund_i <- TrP_BY_final[i,]
  RM_abund_i <- TrP_RM_final[i,]
  
  BY_i <- BY_abund_i[SNP_offspring_i == 0]
  RM_i <- RM_abund_i[SNP_offspring_i == 0]
  BY_filtered_i <- BY_i[!is.na(BY_i) & is.na(RM_i)]
  BY_mean_i <- mean(BY_filtered_i)
  
  TrP_BY_mean_true[i] <- BY_mean_i
}

# BY incorrect peptide variants
TrP_BY_mean_false <- NULL

for(i in 1:nrow(TrP_RM_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_abund_i <- TrP_RM_final[i,]
  
  BY_mean_i <- mean(RM_abund_i[SNP_offspring_i == 0], na.rm = T)
  
  TrP_BY_mean_false[i] <- BY_mean_i
}

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/true_false_RM_TrP.png", 
    width = 800, 
    height = 800)
par(cex=1.7)
plot(TrP_RM_mean_true, TrP_RM_mean_false,
     xlab = "Correct Peptides",
     ylab = "Incorrect Peptides",
     main = "Peptide Abundances, RM, TrP")
abline(a=0, b=1, col = "red")
dev.off()

TrP_RM_true_higher <- sum(TrP_RM_mean_true > TrP_RM_mean_false, na.rm = T)
TrP_RM_false_higher <- sum(TrP_RM_mean_true < TrP_RM_mean_false, na.rm = T)

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/true_false_BY_TrP.png", 
    width = 800, 
    height = 800)
par(cex=1.7)
plot(TrP_BY_mean_true, TrP_BY_mean_false,
     xlab = "Correct Peptides",
     ylab = "Incorrect Peptides",
     main = "Peptide Abundances, BY, TrP")
abline(a=0, b=1, col = "red")
dev.off()

TrP_BY_true_higher <- sum(TrP_BY_mean_true > TrP_BY_mean_false, na.rm = T)
TrP_BY_false_higher <- sum(TrP_BY_mean_true < TrP_BY_mean_false, na.rm = T)


## LiP abundances
LiP_RM <- LiP_proteotypic_RM
LiP_BY <- LiP_proteotypic_BY

# adapt RM and BY names
names(LiP_RM)[3:112] <- gsub(x = names(LiP_RM)[3:112], 
                             pattern = "__.*",replacement = "")

names(LiP_BY)[3:112] <- gsub(x = names(LiP_BY)[3:112], 
                             pattern = "__.*",replacement = "")

# adapt BY peptide order and rows to SNP single AA table
LiP_BY_matched <- LiP_BY[match(peptide_SNP_single$BY_Peptide, 
                               LiP_BY$Peptide), ]

# adapt RM peptide order and rows to SNP single AA table
LiP_RM_matched <- LiP_RM[match(peptide_SNP_single$Peptide, 
                               LiP_RM$Peptide), ]

# adapt to same format
LiP_RM_final <- LiP_RM_matched[,3:134]
LiP_BY_final <- LiP_BY_matched[,3:134]
rownames(LiP_RM_final) <- NULL
rownames(LiP_BY_final) <- NULL

# RM correct peptide variants
LiP_RM_mean_true <- NULL

for(i in 1:nrow(LiP_RM_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_abund_i <- LiP_RM_final[i,]
  BY_abund_i <- LiP_BY_final[i,]
  
  RM_i <- RM_abund_i[SNP_offspring_i == 1]
  BY_i <- BY_abund_i[SNP_offspring_i == 1]
  RM_filtered_i <- RM_i[!is.na(RM_i) & is.na(BY_i)]
  RM_mean_i <- mean(RM_filtered_i)
  
  LiP_RM_mean_true[i] <- RM_mean_i
}

# RM incorrect peptide variants
LiP_RM_mean_false <- NULL

for(i in 1:nrow(LiP_BY_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  BY_abund_i <- LiP_BY_final[i,]
  
  RM_mean_i <- mean(BY_abund_i[SNP_offspring_i == 1], na.rm = T)
  
  LiP_RM_mean_false[i] <- RM_mean_i
}

# BY correct peptide variants
LiP_BY_mean_true <- NULL

for(i in 1:nrow(LiP_BY_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  BY_abund_i <- LiP_BY_final[i,]
  RM_abund_i <- LiP_RM_final[i,]
  
  BY_i <- BY_abund_i[SNP_offspring_i == 0]
  RM_i <- RM_abund_i[SNP_offspring_i == 0]
  BY_filtered_i <- BY_i[!is.na(BY_i) & is.na(RM_i)]
  BY_mean_i <- mean(BY_filtered_i)
  
  LiP_BY_mean_true[i] <- BY_mean_i
}

# BY incorrect peptide variants
LiP_BY_mean_false <- NULL

for(i in 1:nrow(LiP_RM_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_abund_i <- LiP_RM_final[i,]
  
  BY_mean_i <- mean(RM_abund_i[SNP_offspring_i == 0], na.rm = T)
  
  LiP_BY_mean_false[i] <- BY_mean_i
}

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/true_false_RM_LiP.png", 
    width = 800, 
    height = 800)
par(cex=1.7)
plot(LiP_RM_mean_true, LiP_RM_mean_false,
     xlab = "Correct Peptides",
     ylab = "Incorrect Peptides",
     main = "Peptide Abundances, RM, LiP")
abline(a=0, b=1, col = "red")
dev.off()

LiP_RM_true_higher <- sum(LiP_RM_mean_true > LiP_RM_mean_false, na.rm = T)
LiP_RM_false_higher <- sum(LiP_RM_mean_true < LiP_RM_mean_false, na.rm = T)

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/true_false_BY_LiP.png", 
    width = 800, 
    height = 800)
par(cex=1.7)
plot(LiP_BY_mean_true, LiP_BY_mean_false,
     xlab = "Correct Peptides",
     ylab = "Incorrect Peptides",
     main = "Peptide Abundances, BY, LiP")
abline(a=0, b=1, col = "red")
dev.off()

LiP_BY_true_higher <- sum(LiP_BY_mean_true > LiP_BY_mean_false, na.rm = T)
LiP_BY_false_higher <- sum(LiP_BY_mean_true < LiP_BY_mean_false, na.rm = T)

### compare mean abundances for single and double assigned peptides

## TrP, RM
RM_single_mean_TrP <- NULL
RM_double_mean_TrP <- NULL

for(i in 1:nrow(TrP_RM_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_abund_i <- TrP_RM_final[i,]
  BY_abund_i <- TrP_BY_final[i,]
  
  RM_i <- RM_abund_i[SNP_offspring_i == 1]
  BY_i <- BY_abund_i[SNP_offspring_i == 1]
  
  RM_single_i <- RM_i[!is.na(RM_i) & is.na(BY_i)]
  RM_double_i <- RM_i[!is.na(RM_i) & !is.na(BY_i)]
  
  RM_single_mean_i <- mean(RM_single_i)
  RM_double_mean_i <- mean(RM_double_i)
  
  RM_single_mean_TrP[i] <- RM_single_mean_i
  RM_double_mean_TrP[i] <- RM_double_mean_i
}

RM_mean_single_double_TrP <- data.frame(RM_single_mean_TrP, RM_double_mean_TrP)
names(RM_mean_single_double_TrP) <- c("Single Called", "Double Called")
RM_mean_single_double_TrP$Distance <- RM_mean_single_double_TrP$`Double Called`- RM_mean_single_double_TrP$`Single Called`

## TrP, BY
BY_single_mean_TrP <- NULL
BY_double_mean_TrP <- NULL

for(i in 1:nrow(TrP_BY_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  BY_abund_i <- TrP_BY_final[i,]
  RM_abund_i <- TrP_RM_final[i,]
  
  BY_i <- BY_abund_i[SNP_offspring_i == 0]
  RM_i <- RM_abund_i[SNP_offspring_i == 0]
  
  BY_single_i <- BY_i[!is.na(BY_i) & is.na(RM_i)]
  BY_double_i <- BY_i[!is.na(BY_i) & !is.na(RM_i)]
  
  BY_single_mean_i <- mean(BY_single_i)
  BY_double_mean_i <- mean(BY_double_i)
  
  BY_single_mean_TrP[i] <- BY_single_mean_i
  BY_double_mean_TrP[i] <- BY_double_mean_i
}

BY_mean_single_double_TrP <- data.frame(BY_single_mean_TrP, BY_double_mean_TrP)
names(BY_mean_single_double_TrP) <- c("Single Called", "Double Called")
BY_mean_single_double_TrP$Distance <- BY_mean_single_double_TrP$`Double Called`- BY_mean_single_double_TrP$`Single Called`

## LiP, RM
RM_single_mean_LiP <- NULL
RM_double_mean_LiP <- NULL

for(i in 1:nrow(LiP_RM_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_abund_i <- LiP_RM_final[i,]
  BY_abund_i <- LiP_BY_final[i,]
  
  RM_i <- RM_abund_i[SNP_offspring_i == 1]
  BY_i <- BY_abund_i[SNP_offspring_i == 1]
  
  RM_single_i <- RM_i[!is.na(RM_i) & is.na(BY_i)]
  RM_double_i <- RM_i[!is.na(RM_i) & !is.na(BY_i)]
  
  RM_single_mean_i <- mean(RM_single_i)
  RM_double_mean_i <- mean(RM_double_i)
  
  RM_single_mean_LiP[i] <- RM_single_mean_i
  RM_double_mean_LiP[i] <- RM_double_mean_i
}

RM_mean_single_double_LiP <- data.frame(RM_single_mean_LiP, RM_double_mean_LiP)
names(RM_mean_single_double_LiP) <- c("Single Called", "Double Called")
RM_mean_single_double_LiP$Distance <- RM_mean_single_double_LiP$`Double Called`- RM_mean_single_double_LiP$`Single Called`

## LiP, BY
BY_single_mean_LiP <- NULL
BY_double_mean_LiP <- NULL

for(i in 1:nrow(LiP_BY_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  BY_abund_i <- LiP_BY_final[i,]
  RM_abund_i <- LiP_RM_final[i,]
  
  BY_i <- BY_abund_i[SNP_offspring_i == 0]
  RM_i <- RM_abund_i[SNP_offspring_i == 0]
  
  BY_single_i <- BY_i[!is.na(BY_i) & is.na(RM_i)]
  BY_double_i <- BY_i[!is.na(BY_i) & !is.na(RM_i)]
  
  BY_single_mean_i <- mean(BY_single_i)
  BY_double_mean_i <- mean(BY_double_i)
  
  BY_single_mean_LiP[i] <- BY_single_mean_i
  BY_double_mean_LiP[i] <- BY_double_mean_i
}

BY_mean_single_double_LiP <- data.frame(BY_single_mean_LiP, BY_double_mean_LiP)
names(BY_mean_single_double_LiP) <- c("Single Called", "Double Called")
BY_mean_single_double_LiP$Distance <- BY_mean_single_double_LiP$`Double Called`- BY_mean_single_double_LiP$`Single Called`

## plots
# TrP, RM
p_TrP_RM <- wilcox.test(RM_mean_single_double_TrP$`Single Called`,
                        RM_mean_single_double_TrP$`Double Called`, 
                        paired = T)$p.value

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/single_double_RM_TrP.png", 
    width = 800, 
    height = 600)
par(cex=1.7)
hist(RM_mean_single_double_TrP$Distance, 
     breaks = 20, 
     main = "TrP Abundances, RM", 
     xlab = "Double assigned - Single assigned",
     xlim = c(-3,3),
     ylim = c(0,100),
     col = "azure3")
text(x = -1.5, y = 80, labels = paste0("p = ", signif(p_TrP_RM, 3)))
dev.off()

# TrP, BY
p_TrP_BY <- wilcox.test(BY_mean_single_double_TrP$`Single Called`,
                        BY_mean_single_double_TrP$`Double Called`, 
                        paired = T)$p.value

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/single_double_BY_TrP.png", 
    width = 800, 
    height = 600)
par(cex=1.7)
hist(BY_mean_single_double_TrP$Distance, 
     breaks = 10, 
     main = "TrP Abundances, BY", 
     xlab = "Double assigned - Single assigned",
     xlim = c(-3,3),
     ylim = c(0,100),
     col = "azure3")
text(x = -1.5, y = 80, labels = paste0("p = ", signif(p_TrP_BY, 3)))
dev.off()

# LiP, RM
p_LiP_RM <- wilcox.test(RM_mean_single_double_LiP$`Single Called`,
                        RM_mean_single_double_LiP$`Double Called`, 
                        paired = T)$p.value

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/single_double_RM_LiP.png", 
    width = 800, 
    height = 600)
par(cex=1.7)
hist(RM_mean_single_double_LiP$Distance, 
     breaks = 20, 
     main = "LiP Abundances, RM", 
     xlab = "Double assigned - Single assigned",
     xlim = c(-3,3),
     ylim = c(0,100),
     col = "azure3")
text(x = -1.5, y = 80, labels = paste0("p = ", signif(p_LiP_RM, 3)))
dev.off()

# LiP, BY
p_LiP_BY <- wilcox.test(BY_mean_single_double_LiP$`Single Called`,
                        BY_mean_single_double_LiP$`Double Called`, 
                        paired = T)$p.value

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/single_double_BY_LiP.png", 
    width = 800, 
    height = 600)
par(cex=1.7)
hist(BY_mean_single_double_LiP$Distance, 
     breaks = 15,
     main = "LiP Abundances, BY", 
     xlab = "Double assigned - Single assigned",
     xlim = c(-3,3),
     ylim = c(0,100),
     col = "azure3")
text(x = -1.5, y = 80, labels = paste0("p = ", signif(p_LiP_BY, 3)))
dev.off()

### correlation between ratio and TrP abundances

## RM peptide
cor_ratio_TrP_RM <- NULL

for(i in 1:nrow(RM_LiP_ratio_final)){
  
  offspring_i <- SNP_offspring_final[i,]
  ratio_i <- RM_LiP_ratio_final[i,]
  TrP_i <- TrP_RM_final[i,]
  
  RM_ratio_i <- ratio_i[offspring_i == 1]
  RM_TrP_i <- TrP_i[offspring_i == 1]
  
  cor_i <- cor(RM_ratio_i, RM_TrP_i)
  
  cor_ratio_TrP_RM[i] <- cor_i
}

## BY peptide
cor_ratio_TrP_BY <- NULL

for(i in 1:nrow(BY_LiP_ratio_final)){
  
  offspring_i <- SNP_offspring_final[i,]
  ratio_i <- BY_LiP_ratio_final[i,]
  TrP_i <- TrP_BY_final[i,]
  
  BY_ratio_i <- ratio_i[offspring_i == 0]
  BY_TrP_i <- TrP_i[offspring_i == 0]
  
  cor_i <- cor(BY_ratio_i, BY_TrP_i)
  
  cor_ratio_TrP_BY[i] <- cor_i
}

## compare RM and BY peptide correlations
# calculate distances in correlation
diff_cor_TrP_ratio <- abs(cor_ratio_TrP_RM - cor_ratio_TrP_BY)

# set first threshold to >85%
threshold_TrP_ratio <- quantile(diff, 0.85, na.rm=T)

# set second threshold to <15%
threshold_TrP_ratio_small <- quantile(diff, 0.15, na.rm=T)

# detect indices of outliers
outliers_TrP_ratio <- which(diff_cor_TrP_ratio > threshold_TrP_ratio)

# detect indices of best aligned values
best_aligned_TrP_ratio <- which(diff_cor_TrP_ratio < threshold_TrP_ratio_small)

# plot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/TrP_ratio_corr.png", 
    width = 800, 
    height = 800)
par(cex=1.7)
plot(cor_ratio_TrP_RM, cor_ratio_TrP_BY,
     xlab = "RM Peptide",
     ylab = "BY Peptide",
     main = "Correlation TrP-Abundance, Ratio")
abline(a=0, b=1)
points(cor_ratio_TrP_RM[outliers_TrP_ratio], 
       cor_ratio_TrP_BY[outliers_TrP_ratio], 
       pch = 21, col = "red")
points(cor_ratio_TrP_RM[best_aligned_TrP_ratio], 
       cor_ratio_TrP_BY[best_aligned_TrP_ratio], 
       pch = 21, col = "green")
dev.off()

# compare p values of outliers and best aligned values
wilcox_outliers <- wilcox.test(LiP_ratios_result[outliers_TrP_ratio,"p_value"], 
                               LiP_ratios_result[best_aligned_TrP_ratio, "p_value"])

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/TrP_ratio_corr_wilcox.png", 
    width = 800, 
    height = 800)
par(cex=1.7)
boxplot(-log10(LiP_ratios_result[outliers_TrP_ratio,"p_value"]), 
        -log10(LiP_ratios_result[best_aligned_TrP_ratio, "p_value"]), 
        outline = F, names = c("Outliers", "Best Aligned"),
        col = c("darkred", "darkgreen"), ylab = "-log10(p-values)",
        main = "Wilcoxon Test")
text(x = 1.5, y = 20,
     labels = paste("p =", signif(wilcox_outliers$p.value, 3)),
     cex = 1.2)
dev.off()

### check for carry overs

## LiP
# only retain wrong peptide values in RM table
LiP_RM_false_peptides <- LiP_RM_final
for (i in 1:nrow(LiP_RM_false_peptides)) {
  for (j in 1:ncol(LiP_RM_false_peptides)) {
    if (SNP_offspring_final[i, j] != 0 | is.na(SNP_offspring_final[i, j])) {
      LiP_RM_false_peptides[i, j] <- NA
    }
  }
}

# only retain wrong peptide values in BY table
LiP_BY_false_peptides <- LiP_BY_final
for (i in 1:nrow(LiP_BY_false_peptides)) {
  for (j in 1:ncol(LiP_BY_false_peptides)) {
    
    if (SNP_offspring_final[i, j] != 1 | is.na(SNP_offspring_final[i, j])) {
      LiP_BY_false_peptides[i, j] <- NA
    }
  }
}

# adapt strain IDs in meta data
for(i in 1:nrow(LiP_meta)){
  strain_i <- LiP_meta[i, "Strain"]
  batch_i <- LiP_meta[i, "Batch"]
  
  if(strain_i == "BY4716" | strain_i == "RM11-1a"){
    LiP_meta[i, "Strain"] <- paste(strain_i, "__", batch_i, sep = "")
  }
}

# create strain order vektor
LiP_strain_order <- unique(LiP_meta$Strain)

# adapt strain orders
LiP_RM_false_peptides_ordered <- LiP_RM_false_peptides[, LiP_strain_order]
LiP_BY_false_peptides_ordered <- LiP_BY_false_peptides[, LiP_strain_order]
LiP_offspring_ordered <- SNP_offspring_final[, LiP_strain_order]

# add information, if previous strain was another genotype
LiP_RM_false_peptides_sorted <- LiP_RM_false_peptides_ordered
LiP_BY_false_peptides_sorted <- LiP_BY_false_peptides_ordered
LiP_offspring_sorted <- LiP_offspring_ordered
# RM peptides, BY genotypes
for(i in 1:nrow(LiP_RM_false_peptides_sorted)){
  peptide_i <- LiP_RM_false_peptides_sorted[i,]
  offspring_i <- LiP_offspring_sorted[i,]
  
  for(j in 2:length(peptide_i)){
    if(!is.na(peptide_i[j])){
      if(offspring_i[j] != offspring_i[j-1]){
        LiP_RM_false_peptides_sorted[i,j] <- T
      } else {
        LiP_RM_false_peptides_sorted[i,j] <- F
      }
    } 
  }
}

# BY peptides, RM genotypes
for(i in 1:nrow(LiP_BY_false_peptides_sorted)){
  peptide_i <- LiP_BY_false_peptides_sorted[i,]
  offspring_i <- LiP_offspring_sorted[i,]
  
  for(j in 2:length(peptide_i)){
    if(!is.na(peptide_i[j])){
      if(offspring_i[j] != offspring_i[j-1]){
        LiP_BY_false_peptides_sorted[i,j] <- T
      } else {
        LiP_BY_false_peptides_sorted[i,j] <- F
      }
    } 
  }
}

# number of genotype changes per peptide, RM
LiP_RM_genotype_changes <- apply(LiP_RM_false_peptides_sorted, 1, function(x) sum(x == T, na.rm = T))
# number of no genotype changes per peptide, RM
LiP_RM_no_changes <- apply(LiP_RM_false_peptides_sorted, 1, function(x) sum(x == F, na.rm = T))

# number of genotype changes per peptide, BY
LiP_BY_genotype_changes <- apply(LiP_BY_false_peptides_sorted, 1, function(x) sum(x == T, na.rm = T))
# number of no genotype changes per peptide, RM
LiP_BY_no_changes <- apply(LiP_BY_false_peptides_sorted, 1, function(x) sum(x == F, na.rm = T))

## TrP
# only retain wrong peptide values in RM table
TrP_RM_false_peptides <- TrP_RM_final
for (i in 1:nrow(TrP_RM_false_peptides)) {
  for (j in 1:ncol(TrP_RM_false_peptides)) {
    
    if (SNP_offspring_final[i, j] != 0 | is.na(SNP_offspring_final[i, j])) {
      TrP_RM_false_peptides[i, j] <- NA
    }
  }
}

# only retain wrong peptide values in BY table
TrP_BY_false_peptides <- TrP_BY_final
for (i in 1:nrow(TrP_BY_false_peptides)) {
  for (j in 1:ncol(TrP_BY_false_peptides)) {
    
    if (SNP_offspring_final[i, j] != 1 | is.na(SNP_offspring_final[i, j])) {
      TrP_BY_false_peptides[i, j] <- NA
    }
  }
}

# adapt strain IDs in meta data
for(i in 1:nrow(TrP_meta)){
  strain_i <- TrP_meta[i, "Strain"]
  batch_i <- TrP_meta[i, "Batch"]
  
  if(strain_i == "BY4716" | strain_i == "RM11-1a"){
    TrP_meta[i, "Strain"] <- paste(strain_i, "__", batch_i, sep = "")
  }
}

# create strain order vektor
TrP_strain_order <- unique(TrP_meta$Strain)

# adapt strain orders
TrP_RM_false_peptides_ordered <- TrP_RM_false_peptides[, TrP_strain_order]
TrP_BY_false_peptides_ordered <- TrP_BY_false_peptides[, TrP_strain_order]
TrP_offspring_ordered <- SNP_offspring_final[, TrP_strain_order]

# add information, if previous strain was another genotype
TrP_RM_false_peptides_sorted <- TrP_RM_false_peptides_ordered
TrP_BY_false_peptides_sorted <- TrP_BY_false_peptides_ordered
TrP_offspring_sorted <- TrP_offspring_ordered
# RM peptides, BY genotypes
for(i in 1:nrow(TrP_RM_false_peptides_sorted)){
  peptide_i <- TrP_RM_false_peptides_sorted[i,]
  offspring_i <- TrP_offspring_sorted[i,]
  
  for(j in 2:length(peptide_i)){
    if(!is.na(peptide_i[j])){
      if(offspring_i[j] != offspring_i[j-1]){
        TrP_RM_false_peptides_sorted[i,j] <- T
      } else {
        TrP_RM_false_peptides_sorted[i,j] <- F
      }
    } 
  }
}

# BY peptides, RM genotypes
for(i in 1:nrow(TrP_BY_false_peptides_sorted)){
  peptide_i <- TrP_BY_false_peptides_sorted[i,]
  offspring_i <- TrP_offspring_sorted[i,]
  
  for(j in 2:length(peptide_i)){
    if(!is.na(peptide_i[j])){
      if(offspring_i[j] != offspring_i[j-1]){
        TrP_BY_false_peptides_sorted[i,j] <- T
      } else {
        TrP_BY_false_peptides_sorted[i,j] <- F
      }
    } 
  }
}

# number of genotype changes per peptide, RM
TrP_RM_genotype_changes <- apply(TrP_RM_false_peptides_sorted, 1, function(x) sum(x == T, na.rm = T))
# number of no genotype changes per peptide, RM
TrP_RM_no_changes <- apply(TrP_RM_false_peptides_sorted, 1, function(x) sum(x == F, na.rm = T))

# number of genotype changes per peptide, BY
TrP_BY_genotype_changes <- apply(TrP_BY_false_peptides_sorted, 1, function(x) sum(x == T, na.rm = T))
# number of no genotype changes per peptide, RM
TrP_BY_no_changes <- apply(TrP_BY_false_peptides_sorted, 1, function(x) sum(x == F, na.rm = T))

## plot counts for genotype changes/ no genotype changes for false peptides
# calculate sums per digestion type
values_genotype_changes <- c(sum(LiP_RM_genotype_changes)+sum(LiP_BY_genotype_changes), 
                             sum(LiP_RM_no_changes)+sum(LiP_BY_no_changes),
                             sum(TrP_RM_genotype_changes)+sum(TrP_BY_genotype_changes), 
                             sum(TrP_RM_no_changes)+sum(TrP_BY_no_changes))

# group names
names_genotype_changes <- c("LiP\nchanges", "LiP\nno changes",
                            "TrP\nchanges", "TrP\nno changes")

# colors
colors_genotype_changes <- c("darkblue", "lightblue",  # LiP
                             "darkgreen", "lightgreen") # TrP

# barplot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/genotype_changes_false_peptides.png", 
    width = 1200, 
    height = 800)
par(cex=1.7)
barplot(values_genotype_changes, 
        names.arg = names_genotype_changes, 
        col = colors_genotype_changes, 
        las = 1,
        ylab = "Count",
        main = "Genotype Changes vs. No Changes\nfor False Peptide Measurements",
        ylim = c(0,3500))
dev.off()

## plot RM-peptide LiP abundances for peptide with most false measurements, color-coded by genotype change
# peptide with most false measurements
genotype_LiP_RM_example <- unname(unlist(LiP_RM_false_peptides_sorted[
  which.min(rowSums(is.na(LiP_RM_false_peptides_sorted))), ]))
abund_LiP_RM_example <- unname(unlist(LiP_RM_false_peptides_ordered[
  which.min(rowSums(is.na(LiP_RM_false_peptides_sorted))), ]))

# remove NAs
valid_idx <- which(!is.na(genotype_LiP_RM_example) & !is.na(abund_LiP_RM_example))
genotype_LiP_RM_example <- genotype_LiP_RM_example[valid_idx]
abund_LiP_RM_example <- abund_LiP_RM_example[valid_idx]

# color coding
colors_LiP_RM_example <- ifelse(genotype_LiP_RM_example == 1, "darkred", "lightcoral")

# barplot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/LiP_RM_abund_false_peptides.png", 
    width = 1200, 
    height = 800)
par(cex=1.7)
barplot(abund_LiP_RM_example, col = colors_LiP_RM_example, border = NA, 
        main = "Abundances by Genotype-Change",
        ylab = "Abundance", xlab = "Index",
        ylim = c(0,20))
legend("topright",
       legend = c("Previous measurement different genotype", 
                  "Previous measurement same genotype"),
       fill = c("darkred", "lightcoral"),
       border = NA,
       bty = "n")
dev.off()

### compare abundances between true/false sums and only true means

## LiP, RM
RM_single_mean_LiP <- NULL
RM_double_mean_LiP <- NULL
RM_sum_mean_LiP <- NULL

for(i in 1:nrow(LiP_RM_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_abund_i <- LiP_RM_final[i,]
  BY_abund_i <- LiP_BY_final[i,]
  
  RM_i <- RM_abund_i[SNP_offspring_i == 1]
  BY_i <- BY_abund_i[SNP_offspring_i == 1]
  
  RM_single_i <- RM_i[!is.na(RM_i) & is.na(BY_i)]
  RM_double_i <- RM_i[!is.na(RM_i) & !is.na(BY_i)]
  BY_double_i <- BY_i[!is.na(RM_i) & !is.na(BY_i)]
  
  RM_double_nat_i <- 2^RM_double_i
  BY_double_nat_i <- 2^BY_double_i
  RM_sum_nat_i <- RM_double_nat_i + BY_double_nat_i
  RM_sum_log_i <- log2(RM_sum_nat_i)
  
  RM_single_mean_i <- mean(RM_single_i)
  RM_double_mean_i <- mean(RM_double_i)
  RM_sum_mean_i <- mean(RM_sum_log_i)
  
  RM_single_mean_LiP[i] <- RM_single_mean_i
  RM_double_mean_LiP[i] <- RM_double_mean_i
  RM_sum_mean_LiP[i] <- RM_sum_mean_i
}

RM_LiP_mean_comp <- data.frame(RM_single_mean_LiP, RM_double_mean_LiP, RM_sum_mean_LiP)
names(RM_LiP_mean_comp) <- c("Single Called", "Double Called", "Double Called Sums")
RM_LiP_mean_comp$Distance_no_sums <- abs(RM_LiP_mean_comp$`Single Called` - RM_LiP_mean_comp$`Double Called`)
RM_LiP_mean_comp$Distance_sums <- abs(RM_LiP_mean_comp$`Single Called` - RM_LiP_mean_comp$`Double Called Sums`)

## LiP, BY
BY_single_mean_LiP <- NULL
BY_double_mean_LiP <- NULL
BY_sum_mean_LiP <- NULL

for(i in 1:nrow(LiP_BY_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  BY_abund_i <- LiP_BY_final[i,]
  RM_abund_i <- LiP_RM_final[i,]
  
  BY_i <- BY_abund_i[SNP_offspring_i == 0]
  RM_i <- RM_abund_i[SNP_offspring_i == 0]
  
  BY_single_i <- BY_i[!is.na(BY_i) & is.na(RM_i)]
  BY_double_i <- BY_i[!is.na(BY_i) & !is.na(RM_i)]
  RM_double_i <- RM_i[!is.na(BY_i) & !is.na(RM_i)]
  
  BY_double_nat_i <- 2^BY_double_i
  RM_double_nat_i <- 2^RM_double_i
  BY_sum_nat_i <- BY_double_nat_i + RM_double_nat_i
  BY_sum_log_i <- log2(BY_sum_nat_i)
  
  BY_single_mean_i <- mean(BY_single_i)
  BY_double_mean_i <- mean(BY_double_i)
  BY_sum_mean_i <- mean(BY_sum_log_i)
  
  BY_single_mean_LiP[i] <- BY_single_mean_i
  BY_double_mean_LiP[i] <- BY_double_mean_i
  BY_sum_mean_LiP[i] <- BY_sum_mean_i
}

BY_LiP_mean_comp <- data.frame(BY_single_mean_LiP, BY_double_mean_LiP, BY_sum_mean_LiP)
names(BY_LiP_mean_comp) <- c("Single Called", "Double Called", "Double Called Sums")
BY_LiP_mean_comp$Distance_no_sums <- abs(BY_LiP_mean_comp$`Single Called` - BY_LiP_mean_comp$`Double Called`)
BY_LiP_mean_comp$Distance_sums <- abs(BY_LiP_mean_comp$`Single Called` - BY_LiP_mean_comp$`Double Called Sums`)

## TrP, RM
RM_single_mean_TrP <- NULL
RM_double_mean_TrP <- NULL
RM_sum_mean_TrP <- NULL

for(i in 1:nrow(TrP_RM_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_abund_i <- TrP_RM_final[i,]
  BY_abund_i <- TrP_BY_final[i,]
  
  RM_i <- RM_abund_i[SNP_offspring_i == 1]
  BY_i <- BY_abund_i[SNP_offspring_i == 1]
  
  RM_single_i <- RM_i[!is.na(RM_i) & is.na(BY_i)]
  RM_double_i <- RM_i[!is.na(RM_i) & !is.na(BY_i)]
  BY_double_i <- BY_i[!is.na(RM_i) & !is.na(BY_i)]
  
  RM_double_nat_i <- 2^RM_double_i
  BY_double_nat_i <- 2^BY_double_i
  RM_sum_nat_i <- RM_double_nat_i + BY_double_nat_i
  RM_sum_log_i <- log2(RM_sum_nat_i)
  
  RM_single_mean_i <- mean(RM_single_i)
  RM_double_mean_i <- mean(RM_double_i)
  RM_sum_mean_i <- mean(RM_sum_log_i)
  
  RM_single_mean_TrP[i] <- RM_single_mean_i
  RM_double_mean_TrP[i] <- RM_double_mean_i
  RM_sum_mean_TrP[i] <- RM_sum_mean_i
}

RM_TrP_mean_comp <- data.frame(RM_single_mean_TrP, RM_double_mean_TrP, RM_sum_mean_TrP)
names(RM_TrP_mean_comp) <- c("Single Called", "Double Called", "Double Called Sums")
RM_TrP_mean_comp$Distance_no_sums <- abs(RM_TrP_mean_comp$`Single Called` - RM_TrP_mean_comp$`Double Called`)
RM_TrP_mean_comp$Distance_sums <- abs(RM_TrP_mean_comp$`Single Called` - RM_TrP_mean_comp$`Double Called Sums`)

## TrP, BY
BY_single_mean_TrP <- NULL
BY_double_mean_TrP <- NULL
BY_sum_mean_TrP <- NULL

for(i in 1:nrow(TrP_BY_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  BY_abund_i <- TrP_BY_final[i,]
  RM_abund_i <- TrP_RM_final[i,]
  
  BY_i <- BY_abund_i[SNP_offspring_i == 0]
  RM_i <- RM_abund_i[SNP_offspring_i == 0]
  
  BY_single_i <- BY_i[!is.na(BY_i) & is.na(RM_i)]
  BY_double_i <- BY_i[!is.na(BY_i) & !is.na(RM_i)]
  RM_double_i <- RM_i[!is.na(BY_i) & !is.na(RM_i)]
  
  BY_double_nat_i <- 2^BY_double_i
  RM_double_nat_i <- 2^RM_double_i
  BY_sum_nat_i <- BY_double_nat_i + RM_double_nat_i
  BY_sum_log_i <- log2(BY_sum_nat_i)
  
  BY_single_mean_i <- mean(BY_single_i)
  BY_double_mean_i <- mean(BY_double_i)
  BY_sum_mean_i <- mean(BY_sum_log_i)
  
  BY_single_mean_TrP[i] <- BY_single_mean_i
  BY_double_mean_TrP[i] <- BY_double_mean_i
  BY_sum_mean_TrP[i] <- BY_sum_mean_i
}

BY_TrP_mean_comp <- data.frame(BY_single_mean_TrP, BY_double_mean_TrP, BY_sum_mean_TrP)
names(BY_TrP_mean_comp) <- c("Single Called", "Double Called", "Double Called Sums")
BY_TrP_mean_comp$Distance_no_sums <- abs(BY_TrP_mean_comp$`Single Called` - BY_TrP_mean_comp$`Double Called`)
BY_TrP_mean_comp$Distance_sums <- abs(BY_TrP_mean_comp$`Single Called` - BY_TrP_mean_comp$`Double Called Sums`)

## Paired Wilcoxon Test

# LiP, RM
p_LiP_RM_sums <- wilcox.test(RM_LiP_mean_comp$Distance_no_sums,
                             RM_LiP_mean_comp$Distance_sums,
                             paired = T)$p.value

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/LiP_RM_Abundance_sums.png", 
    width = 800, 
    height = 600)
par(cex=1.7)
hist(RM_LiP_mean_comp$Distance_no_sums - RM_LiP_mean_comp$Distance_sums, 
     breaks = 20, 
     main = "LiP Abundances, RM", 
     xlab = "Distance no Sums - Distance Sums",
     xlim = c(-6,2),
     ylim = c(0, 80),
     col = "azure3")
text(x = -3, y = 60, labels = paste0("p = ", signif(p_LiP_RM_sums, 3)))
dev.off()

# LiP, BY
p_LiP_BY_sums <- wilcox.test(BY_LiP_mean_comp$Distance_no_sums,
                             BY_LiP_mean_comp$Distance_sums,
                             paired = T)$p.value

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/LiP_BY_Abundance_sums.png", 
    width = 800, 
    height = 600)
par(cex=1.7)
hist(BY_LiP_mean_comp$Distance_no_sums - BY_LiP_mean_comp$Distance_sums, 
     breaks = 15, 
     main = "LiP Abundances, BY", 
     xlab = "Distance no Sums - Distance Sums",
     xlim = c(-4,2),
     ylim = c(0, 80),
     col = "azure3")
text(x = -2.5, y = 60, labels = paste0("p = ", signif(p_LiP_BY_sums, 3)))
dev.off()

# TrP, RM
p_TrP_RM_sums <- wilcox.test(RM_TrP_mean_comp$Distance_no_sums,
                             RM_TrP_mean_comp$Distance_sums,
                             paired = T)$p.value

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/TrP_RM_Abundance_sums.png", 
    width = 800, 
    height = 600)
par(cex=1.7)
hist(RM_TrP_mean_comp$Distance_no_sums - RM_TrP_mean_comp$Distance_sums, 
     breaks = 20, 
     main = "TrP Abundances, RM", 
     xlab = "Distance no Sums - Distance Sums",
     xlim = c(-6,2),
     ylim = c(0, 150),
     col = "azure3")
text(x = -3, y = 100, labels = paste0("p = ", signif(p_TrP_RM_sums, 3)))
dev.off()

# TrP, BY
p_TrP_BY_sums <- wilcox.test(BY_TrP_mean_comp$Distance_no_sums,
                             BY_TrP_mean_comp$Distance_sums,
                             paired = T)$p.value

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptides_misassignments/TrP_BY_Abundance_sums.png", 
    width = 800, 
    height = 600)
par(cex=1.7)
hist(BY_TrP_mean_comp$Distance_no_sums - BY_TrP_mean_comp$Distance_sums, 
     breaks = 15, 
     main = "TrP Abundances, BY", 
     xlab = "Distance no Sums - Distance Sums",
     xlim = c(-4,2),
     ylim = c(0, 100),
     col = "azure3")
text(x = -2.5, y = 80, labels = paste0("p = ", signif(p_TrP_BY_sums, 3)))
dev.off()

