#### define parameters ########################################################

setwd("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/")

#### load libraries ##########################################################

library(dplyr)
library(ggplot2)

#### load data ################################################################

# old file: LiPPep <- readRDS("/cellfile/cellnet/LiPQTL/Data/RMBYcross/02_lip_merged.rds")
LiPPep <- readRDS("/cellfile/PROJECTS/stQTL/qtlmapping_Erik/Output/process_until_merged/all_lip_merged.rds")
LiPPep <- LiPPep$lip_pep_merged_ft
# old file: TrPPep <- readRDS("/cellfile/cellnet/LiPQTL/Data/RMBYcross/02_trp_merged.rds")
TrPPep <- readRDS("/cellfile/PROJECTS/stQTL/qtlmapping_Erik/Output/process_until_merged/all_trp_merged.rds")
TrPPep <- TrPPep$trp_pep_merged_ft
# old file: TrPProt <- readRDS("/cellfile/cellnet/LiPQTL/Data/RMBYcross/02_trpprot_merged.rds")
TrPProt <- readRDS("/cellfile/PROJECTS/stQTL/qtlmapping_Erik/Output/process_until_merged/all_trp_merged.rds")
TrPProt <- TrPProt$trp_prot_merged

# old file: LiP_Analyzed <- readRDS("/cellfile/cellnet/LiPQTL/Data/RMBYcross/LiPAnalyzeR4QTL/Data/LiPAnalyzeR_annotPepProt_spectroLiP_spectroTrP_combined29012025.rds")
LiP_proteotypic <- readRDS("/cellfile/PROJECTS/stQTL/qtlmapping_Erik/Output/LiPAnalyzeR4QTLmapping/LiPAnalyzeR_annotPepProt_27012026.rds")
LiP_proteotypic <- LiP_proteotypic[LiP_proteotypic$isProteotypic == T, ]

SNP_offspring <- read.table("/cellfile/DATASETS/Yeast/Multiomics/phosphoQTL_data/strain_genotype.tsv", header = T)
allele_freq_filtered <- readRDS(file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/allele_frequencies_filtered.RDS")
SNP_information <- allele_freq_filtered[, !names(allele_freq_filtered) %in% c("freq_distance", "peptide_count", "peptide_count_comb", "group", "abund")]
localQTL <- readRDS("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation/localQTL_updated.RDS")

# LiP_meta <- read.delim("/cellfile/cellnet/lipQTL/data/rawdata/LiP_meta.txt")
# TrP_meta <- read.delim("/cellfile/cellnet/lipQTL/data/rawdata/Trp_meta.txt")

#### data analysis ############################################################

## Only proteotypic peptides found in LiP and TrP

# proteotypic peptides detected in LiPPep
LiPPep_hit <- intersect(LiP_proteotypic$Peptide, LiPPep$Peptide)
# proteotypic peptides detected in TrPPep
TrPPep_hit <- intersect(LiP_proteotypic$Peptide, TrPPep$Peptide)
# proteotypic peptides detected in LiPPep und TrPPep
LiP_proteotypic_hit <- intersect(LiPPep_hit, TrPPep_hit)
LiP_proteotypic_all <- LiP_proteotypic[LiP_proteotypic$Peptide %in% LiP_proteotypic_hit, ]

## only proteotypic peptides with RM and BY version

# filter for common start and end position in same protein (Missense Mutations)
LiP_proteotypic_all$AllProtein <- gsub(x = LiP_proteotypic_all$AllProtein ,
                                       pattern = "_.*",replacement = "")
LiP_proteotypic_all$PeptidePosition <- paste(LiP_proteotypic_all$AllProtein, 
                                             LiP_proteotypic_all$startPosition,
                                             LiP_proteotypic_all$endPosition) # create new column
LiP_proteotypic_compl <- LiP_proteotypic_all[which(duplicated(LiP_proteotypic_all$PeptidePosition) 
                                                   | duplicated(LiP_proteotypic_all$PeptidePosition, fromLast = T)), ] # only peptides with two versions

# add strain column
LiP_proteotypic_compl$Strain <- LiP_proteotypic_compl$Protein
LiP_proteotypic_compl$Strain <- gsub(x = LiP_proteotypic_compl$Strain,
                                   pattern = "[^_]*_",replacement = "") 

## Only non-proteotypic peptides found in LiP and TrP
LiP_nonproteotypic <- LiP_Analyzed[LiP_Analyzed$isProteotypic == F, ]

for(i in 1:nrow(LiP_nonproteotypic)){
  LiP_nonproteotypic$Peptide[i] <- paste0("_", LiP_nonproteotypic[i, "Peptide"], "_")
}

LiPPep_hit_nonp <- intersect(LiP_nonproteotypic$Peptide, LiPPep$Peptide)
TrPPep_hit_nonp <- intersect(LiP_nonproteotypic$Peptide, TrPPep$Peptide)
LiP_nonproteotypic_hit <- intersect(LiPPep_hit_nonp, TrPPep_hit_nonp)

## create LiP and TrP specific RM and BY tables

# LiP tables
LiP_tables_out <- LiP_tables(LiPPep = LiPPep, ProteotypicPep = LiP_proteotypic_compl)
LiP_proteotypic_RM <- LiP_tables_out[["RM"]]
LiP_proteotypic_BY <- LiP_tables_out[["BY"]]

# TrP tables
TrP_tables_out <- TrP_tables(TrPPep = TrPPep, ProteotypicPep = LiP_proteotypic_compl)
TrP_proteotypic_RM <- TrP_tables_out[["RM"]]
TrP_proteotypic_BY <- TrP_tables_out[["BY"]]

## create unproteotypic LiP and TrP tables

# LiP table
LiP_unproteotypic <- LiPPep[LiPPep$Peptide %in% LiP_nonproteotypic_hit, ]

# TrP table
TrP_unproteotypic <- TrPPep[TrPPep$Peptide %in% LiP_nonproteotypic_hit, ]

## create ratio tables for RM and BY

# RM
RM_LiP_ratio <- TrP_proteotypic_RM
RM_LiP_ratio[ ,3:ncol(RM_LiP_ratio)] <- RM_LiP_ratio[ ,3:ncol(RM_LiP_ratio)] - LiP_proteotypic_RM[ ,3:ncol(RM_LiP_ratio)]

# BY
BY_LiP_ratio <- TrP_proteotypic_BY
BY_LiP_ratio[ ,3:ncol(BY_LiP_ratio)] <- BY_LiP_ratio[ ,3:ncol(BY_LiP_ratio)] - LiP_proteotypic_BY[ ,3:ncol(BY_LiP_ratio)]

## table content

# number of peptides
LiP_peptide_count <- nrow(RM_LiP_ratio)

# define RM and BY columns
RM_col <- grep(pattern = "RM", x = names(RM_LiP_ratio))
BY_col <- grep(pattern = "BY", x = names(BY_LiP_ratio))

# numbers of missing RM and BY values
missing_RM_ratios <- sum(is.na(RM_LiP_ratio[,RM_col]))
missing_BY_ratios <- sum(is.na(BY_LiP_ratio[,BY_col]))
fraction_missing_RM_ratios <- missing_RM_ratios / (missing_RM_ratios + sum(!is.na(RM_LiP_ratio[,RM_col])))
fraction_missing_BY_ratios <- missing_BY_ratios / (missing_BY_ratios + sum(!is.na(BY_LiP_ratio[,BY_col])))

# numbers of false BY and RM detections
false_BY_ratios <- sum(!is.na(RM_LiP_ratio[,BY_col]))
false_RM_ratios <- sum(!is.na(BY_LiP_ratio[,RM_col]))
fraction_false_BY_ratios <- false_BY_ratios / (false_BY_ratios + sum(is.na(RM_LiP_ratio[,BY_col])))
fraction_false_RM_ratios <- false_RM_ratios / (false_RM_ratios + sum(is.na(BY_LiP_ratio[,RM_col])))

# distribution of replicate numbers of false BY detections
BY_sum_false_ratios <- NULL

for (i in 1:nrow(RM_LiP_ratio)){
  BY_sum_false_ratios[i] <- sum(!is.na(RM_LiP_ratio[i,BY_col]))
}

ggplot(data.frame(BY_sum_false_ratios), aes(x = BY_sum_false_ratios)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "white") +
  labs(title = "False BY Measurements",
       x = "Number of Replicates",
       y = "Number of Peptides") +
  scale_x_continuous(breaks = 1:11) +
  coord_cartesian(xlim = c(1, 11), ylim = c(0,20)) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

# distribution of replicate numbers of false RM detections
RM_sum_false_ratios <- NULL

for (i in 1:nrow(BY_LiP_ratio)){
  RM_sum_false_ratios[i] <- sum(!is.na(BY_LiP_ratio[i,RM_col]))
}

ggplot(data.frame(RM_sum_false_ratios), aes(x = RM_sum_false_ratios)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "white") +
  labs(title = "False RM Measurements",
       x = "Number of Replicates",
       y = "Number of Peptides") +
  scale_x_continuous(breaks = 1:11) +
  coord_cartesian(xlim = c(1, 11), ylim = c(0,20)) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

# number of false measurements per BY replicate
BY_sum_false_ratios_replicates <- NULL

for (i in 1:length(BY_col)){
  BY_sum_false_ratios_replicates[i] <- sum(!is.na(RM_LiP_ratio[,BY_col[i]]))
}

names(BY_sum_false_ratios_replicates) <- 1:11
BY_replicates <- data.frame(
  Replicate = as.integer(names(BY_sum_false_ratios_replicates)),
  False = BY_sum_false_ratios_replicates)

ggplot(BY_replicates, aes(x = Replicate, y = False)) +
  geom_bar(stat = "identity", fill = "steelblue", color = "white") +
  scale_x_continuous(breaks = 1:11, limits = c(0, 12)) +
  coord_cartesian(ylim = c(0, max(BY_replicates$False) + 3)) +
  labs(title = "False BY Measurements per Replicate",
       x = "Replicate Number",
       y = "Number of Peptides") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

# number of false measurements per RM replicate
RM_sum_false_ratios_replicates <- NULL

for (i in 1:length(RM_col)){
  RM_sum_false_ratios_replicates[i] <- sum(!is.na(BY_LiP_ratio[,RM_col[i]]))
}

names(RM_sum_false_ratios_replicates) <- 1:11
RM_replicates <- data.frame(
  Replicate = as.integer(names(RM_sum_false_ratios_replicates)),
  False = RM_sum_false_ratios_replicates)

ggplot(RM_replicates, aes(x = Replicate, y = False)) +
  geom_bar(stat = "identity", fill = "steelblue", color = "white") +
  scale_x_continuous(breaks = 1:11, limits = c(0, 12)) +
  coord_cartesian(ylim = c(0, max(RM_replicates$False) + 10)) +
  labs(title = "False RM Measurements per Replicate",
       x = "Replicate Number",
       y = "Number of Peptides") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

## create peptide specififc SNP table

# copy proteins and peptides
peptide_SNP <- RM_LiP_ratio[,1:2]

peptide_SNP$Protein <- gsub(x = peptide_SNP$Protein, 
                            pattern = "_.*",replacement = "")
peptide_SNP$Protein <- gsub(x = peptide_SNP$Protein, 
                            pattern = ">",replacement = "")

# detect polymorphic AA positions in LiP table
LiP_proteotypic_compl <- polymorphic_AS(peptide_table = LiP_proteotypic_compl)

# add start positions to peptide SNP table
startPosition <- NULL

for (i in 1:nrow(peptide_SNP)){
  peptide_i <- peptide_SNP[i, "Peptide"]
  peptide_row_i <- which(LiP_proteotypic_compl$Peptide == peptide_i)
  startPosition[i] <- LiP_proteotypic_compl[peptide_row_i, "startPosition"]
}

peptide_SNP$startPosition <- startPosition

# add end positions to peptide SNP table
endPosition <- NULL

for (i in 1:nrow(peptide_SNP)){
  peptide_i <- peptide_SNP[i, "Peptide"]
  peptide_row_i <- which(LiP_proteotypic_compl$Peptide == peptide_i)
  endPosition[i] <- LiP_proteotypic_compl[peptide_row_i, "endPosition"]
}

peptide_SNP$endPosition <- endPosition

# add peptide positions of polymorphic amino acids to SNP table
AS_pos_peptide <- NULL

for (i in 1:nrow(peptide_SNP)){
  peptide_i <- peptide_SNP[i, "Peptide"]
  peptide_row_i <- which(LiP_proteotypic_compl$Peptide == peptide_i)
  AS_pos_peptide[i] <- LiP_proteotypic_compl[peptide_row_i, "AS_pos"]
}

peptide_SNP$AS_pos_peptide <- AS_pos_peptide

# split polymorphic AA positions in columns
multiple_AS_pos <- data.frame(matrix(ncol = max(lengths(peptide_SNP$AS_pos_peptide)), 
                                     nrow = nrow(peptide_SNP)))

for(i in 1:nrow(peptide_SNP)){
  AS_pos_i <- peptide_SNP[i, "AS_pos_peptide"]
  multiple_AS_pos[i,1] <- AS_pos_i[[1]][1]
  if(lengths(AS_pos_i) > 1){
    multiple_AS_pos[i,2] <- AS_pos_i[[1]][2]
  } 
  if(lengths(AS_pos_i) > 2){
    multiple_AS_pos[i,3] <- AS_pos_i[[1]][3]
  }
}

names(multiple_AS_pos) <- c("AS_pos_1", "AS_pos_2")

peptide_SNP <- cbind(peptide_SNP, multiple_AS_pos)
peptide_SNP$AS_pos_peptide <- NULL

# add codon positions of polymorphic amino acids for whole protein
peptide_SNP$startPosition <- as.numeric(peptide_SNP$startPosition)
peptide_SNP$endPosition <- as.numeric(peptide_SNP$endPosition)

peptide_SNP$codon1_protein <- (peptide_SNP$startPosition + peptide_SNP$AS_pos_1) # first polymorphic AA
peptide_SNP$codon2_protein <- (peptide_SNP$startPosition + peptide_SNP$AS_pos_2) # second polymorphic AA
# peptide_SNP$codon3_protein <- (peptide_SNP$startPosition + peptide_SNP$AS_pos_3) - 1 # third polymorphic AA

# add chromosome positions
SNP_information$chrom_pos <- paste(SNP_information$chromosome, SNP_information$pos)

# first polymorphic amino acid
chrom_pos_1 <- NULL

for(i in 1:nrow(peptide_SNP)){
  protein_i <- peptide_SNP[i, "Protein"]
  codon_pos_i <- peptide_SNP[i, "codon1_protein"]
  chrom_pos_row_i <- which(SNP_information$genes == protein_i 
                           & SNP_information$codon == codon_pos_i)
  chrom_pos_1_i <- SNP_information[chrom_pos_row_i, "chrom_pos"]
  if(length(chrom_pos_1_i) > 0){
    chrom_pos_1[i] <- chrom_pos_1_i[1]
  } else {
    chrom_pos_1[i] <- NA
  }
}

peptide_SNP$chrom_pos_1 <- chrom_pos_1

# second polymorphic amino acid
chrom_pos_2 <- NULL

for(i in 1:nrow(peptide_SNP)){
  protein_i <- peptide_SNP[i, "Protein"]
  codon_pos_i <- peptide_SNP[i, "codon2_protein"]
  chrom_pos_row_i <- which(SNP_information$genes == protein_i 
                           & SNP_information$codon == codon_pos_i)
  chrom_pos_2_i <- SNP_information[chrom_pos_row_i, "chrom_pos"]
  if(length(chrom_pos_2_i) > 0){
    chrom_pos_2[i] <- chrom_pos_2_i[1]
  } else {
    chrom_pos_2[i] <- NA
  }
}

peptide_SNP$chrom_pos_2 <- chrom_pos_2

# third polymorphic amino acid
# chrom_pos_3 <- NULL
# 
# for(i in 1:nrow(peptide_SNP)){
#   protein_i <- peptide_SNP[i, "Protein"]
#   codon_pos_i <- peptide_SNP[i, "codon3_protein"]
#   chrom_pos_row_i <- which(SNP_information$genes == protein_i 
#                            & SNP_information$codon == codon_pos_i)
#   chrom_pos_3_i <- SNP_information[chrom_pos_row_i, "chrom_pos"]
#   if(length(chrom_pos_3_i) > 0){
#     chrom_pos_3[i] <- chrom_pos_3_i[1]
#   } else {
#     chrom_pos_3[i] <- NA
#   }
# }
# 
# peptide_SNP$chrom_pos_3 <- chrom_pos_3

# add MAF for polymorhic positions
peptide_SNP$MAF_1 <- SNP_information$MAF[match(peptide_SNP$chrom_pos_1, 
                                               SNP_information$chrom_pos)] # first AA
peptide_SNP$MAF_2 <- SNP_information$MAF[match(peptide_SNP$chrom_pos_2, 
                                               SNP_information$chrom_pos)] # second AA
# peptide_SNP$MAF_3 <- SNP_information$MAF[match(peptide_SNP$chrom_pos_3, 
#                                                SNP_information$chrom_pos)] # third AA

# add RM and BY AA columns
peptide_SNP$RM_AA_1 <- SNP_information$RM_AA[match(peptide_SNP$chrom_pos_1, 
                                                   SNP_information$chrom_pos)] # first RM AA
peptide_SNP$BY_AA_1 <- SNP_information$BY_AA[match(peptide_SNP$chrom_pos_1, 
                                                   SNP_information$chrom_pos)] # first BY AA
peptide_SNP$RM_AA_2 <- SNP_information$RM_AA[match(peptide_SNP$chrom_pos_2, 
                                                   SNP_information$chrom_pos)] # second RM AA
peptide_SNP$BY_AA_2 <- SNP_information$BY_AA[match(peptide_SNP$chrom_pos_2, 
                                                   SNP_information$chrom_pos)] # second BY AA
# peptide_SNP$RM_AA_3 <- SNP_information$RM_AA[match(peptide_SNP$chrom_pos_3, 
#                                                    SNP_information$chrom_pos)] # third RM AA
# peptide_SNP$BY_AA_3 <- SNP_information$BY_AA[match(peptide_SNP$chrom_pos_3, 
#                                                    SNP_information$chrom_pos)] # third BY AA

# add BY peptide
BY_Peptide <- NULL

for(i in 1:nrow(peptide_SNP)){
  start_i <- peptide_SNP[i, "startPosition"]
  end_i <- peptide_SNP[i, "endPosition"]
  protein_i <- peptide_SNP[i, "Protein"]
  peptide_row_i <- which(LiP_proteotypic_compl$startPosition == start_i 
                         & LiP_proteotypic_compl$endPosition == end_i 
                         & LiP_proteotypic_compl$Strain == "BY"
                         & grepl(protein_i, LiP_proteotypic_compl$AllProtein))
  BY_Peptide[i] <- LiP_proteotypic_compl[peptide_row_i, "Peptide"]
}

peptide_SNP$BY_Peptide <- BY_Peptide

# add local QTL information
# for whole protein
peptide_SNP$local_QTL_protein <- SNP_information$local_QTL[match(peptide_SNP$Protein, 
                                                                 SNP_information$genes)]

# number of peptides with missing MAF
length(which(is.na(peptide_SNP$MAF_1) 
             & is.na(peptide_SNP$MAF_2) 
             & is.na(peptide_SNP$MAF_3)))

# filter for peptides with only one polymorphic AA
peptide_SNP_single <- peptide_SNP[is.na(peptide_SNP$AS_pos_2),]

## offspring genotyping
# adapt RM and BY names
names(RM_LiP_ratio)[3:112] <- gsub(x = names(RM_LiP_ratio)[3:112], 
                                   pattern = "__.*",replacement = "")

names(BY_LiP_ratio)[3:112] <- gsub(x = names(BY_LiP_ratio)[3:112], 
                                   pattern = "__.*",replacement = "")
# convert offspring chromosome
SNP_offspring$CHROM <- sapply(SNP_offspring$CHROM, convert_chromosome)

# adapt offspring names
names(SNP_offspring) <- gsub(x = names(SNP_offspring), 
                             pattern = "X", replacement = "")
names(SNP_offspring) <- gsub(x = names(SNP_offspring), 
                             pattern = "\\.", replacement = "_")

# adapt offspring column order to LiP tables
target_order <- names(RM_LiP_ratio)[3:112]
reordered_block <- SNP_offspring[, target_order]
SNP_offspring[, 5:114] <- reordered_block
names(SNP_offspring)[5:114] <- target_order

# adapt offspring row order to LiP and SNP tables
SNP_offspring$chrom_pos <- paste(SNP_offspring$CHROM, SNP_offspring$POS)
SNP_offspring_filtered <- SNP_offspring[SNP_offspring$chrom_pos 
                                        %in% peptide_SNP_single$chrom_pos_1,]
SNP_offspring_filtered <- left_join(
  peptide_SNP_single["chrom_pos_1"],
  SNP_offspring_filtered,
  by = c("chrom_pos_1" = "chrom_pos"))

# copy BY columns
copies_BY <- as.data.frame(replicate(10, SNP_offspring_filtered$BY4716))
colnames(copies_BY) <- paste0("BY4716__", 2:11)
BY_pos <- which(names(SNP_offspring_filtered) == "BY4716")
SNP_offspring_filtered <- cbind(SNP_offspring_filtered[1:BY_pos], 
                                copies_BY, 
                                SNP_offspring_filtered[(BY_pos + 1):ncol(SNP_offspring_filtered)])
names(SNP_offspring_filtered)[names(SNP_offspring_filtered) == "BY4716"] <- "BY4716__1"

# copy RM columns
copies_RM <- as.data.frame(replicate(10, SNP_offspring_filtered$RM11_1a))
colnames(copies_RM) <- paste0("RM11_1a__", 2:11)
RM_pos <- which(names(SNP_offspring_filtered) == "RM11_1a")
SNP_offspring_filtered <- cbind(SNP_offspring_filtered[1:RM_pos], 
                                copies_RM)
names(SNP_offspring_filtered)[names(SNP_offspring_filtered) == "RM11_1a"] <- "RM11_1a__1"
names(SNP_offspring_filtered) <- gsub(x = names(SNP_offspring_filtered), 
                                      pattern = "RM11_1a", replacement = "RM11-1a")

## create final tables for analysis

# adapt BY peptide order and rows to SNP single AA table
BY_LiP_ratio_matched <- BY_LiP_ratio[match(peptide_SNP_single$BY_Peptide, 
                                   BY_LiP_ratio$Peptide), ]

# adapt RM peptide order and rows to SNP single AA table
RM_LiP_ratio_matched <- RM_LiP_ratio[match(peptide_SNP_single$Peptide, 
                                   RM_LiP_ratio$Peptide), ]

# adapt to same format
SNP_offspring_final <- SNP_offspring_filtered[,6:137]
RM_LiP_ratio_final <- RM_LiP_ratio_matched[,3:134]
BY_LiP_ratio_final <- BY_LiP_ratio_matched[,3:134]
rownames(SNP_offspring_final) <- NULL
rownames(RM_LiP_ratio_final) <- NULL
rownames(BY_LiP_ratio_final) <- NULL
rownames(peptide_SNP_single) <- NULL


### create wilcoxon test result table
## all measurements
# result table
LiP_ratios_result <- data.frame(matrix(NA, 
                                       nrow = nrow(SNP_offspring_final), 
                                       ncol = 9))
colnames(LiP_ratios_result) <- c("RM_Peptide", "RM_AA", "BY_Peptide", "BY_AA", "p_value", "RM_mean", "BY_mean", 
                                 "local_QTL_protein", "MAF")

for(i in 1:nrow(peptide_SNP_single)){
  
  RM_peptide_i <- peptide_SNP_single[i, "Peptide"]
  BY_peptide_i <- peptide_SNP_single[i, "BY_Peptide"]
  RM_AA_i <- peptide_SNP_single[i, "RM_AA_1"]
  BY_AA_i <- peptide_SNP_single[i, "BY_AA_1"]
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_ratio_i <- RM_LiP_ratio_final[i,]
  BY_ratio_i <- BY_LiP_ratio_final[i,]
  local_QTL_protein_i <- peptide_SNP_single[i, "local_QTL_protein"]
  MAF_i <- peptide_SNP_single[i, "MAF_1"]
  
  RM_i <- RM_ratio_i[SNP_offspring_i == 1]
  BY_i <- BY_ratio_i[SNP_offspring_i == 0]
  
  if(sum(!is.na(RM_i)) >= 5 
     & sum(!is.na(BY_i)) >= 5){
    p_value_i <- wilcox.test(RM_i, BY_i)$p.value
  } else {
    p_value_i <- NA
  }
  
  LiP_ratios_result[i, "RM_Peptide"] <- RM_peptide_i
  LiP_ratios_result[i, "RM_AA"] <- RM_AA_i
  LiP_ratios_result[i, "BY_Peptide"] <- BY_peptide_i
  LiP_ratios_result[i, "BY_AA"] <- BY_AA_i
  LiP_ratios_result[i, "p_value"] <- p_value_i
  LiP_ratios_result[i, "RM_mean"] <- mean(RM_i, na.rm = T)
  LiP_ratios_result[i, "BY_mean"] <- mean(BY_i, na.rm = T)
  LiP_ratios_result[i, "local_QTL_protein"] <- local_QTL_protein_i
  LiP_ratios_result[i, "MAF"] <- MAF_i
}

significant_ratios <- sum(LiP_ratios_result$p_value <= 0.05, na.rm = T)
nonsignificant_ratios <- sum(LiP_ratios_result$p_value > 0.05, na.rm = T)
no_ratios <- sum(is.na(LiP_ratios_result$p_value))

p_values_final <- LiP_ratios_result$p_value
p_values_sign <- p_values_final[p_values_final <= 0.05]
median_sign_p_values <- median(p_values_sign, na.rm = T)
mean_sign_p_values <- mean(p_values_sign, na.rm = T)

# compare MAF between effect and no-effect mutations
boxplot(LiP_ratios_result[LiP_ratios_result$p_value <= 0.05, "MAF"],
        LiP_ratios_result[LiP_ratios_result$p_value > 0.05, "MAF"],
        names = c("effect", "no effect"),
        ylab = "MAF")

wilcox.test(LiP_ratios_result[LiP_ratios_result$p_value <= 0.05, "MAF"],
            LiP_ratios_result[LiP_ratios_result$p_value > 0.05, "MAF"])

# plot effect sizes against MAFs
LiP_ratios_result$effect_size <- abs(LiP_ratios_result$RM_mean - LiP_ratios_result$BY_mean)

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/effect_size_MAF_corr.png", 
    width = 800, 
    height = 600)
par(cex=1.7)
plot(LiP_ratios_result$effect_size, 
     LiP_ratios_result$MAF,
     xlab = "Effect Size",
     ylab = "MAF",
     main = "Relationship between MAF and Effect Size")
abline(a=0, b=1)
dev.off()

cor(LiP_ratios_result$effect_size, LiP_ratios_result$MAF, use = "complete.obs")

## compare QTL and no QTL p values
LiP_ratios_result_QTL <- LiP_ratios_result[LiP_ratios_result$local_QTL_protein == T, ]
LiP_ratios_result_noQTL <- LiP_ratios_result[LiP_ratios_result$local_QTL_protein == F, ]

boxplot(-log10(LiP_ratios_result_QTL$p_value), 
        -log10(LiP_ratios_result_noQTL$p_value), 
        names = c("QTL", "no QTL"),
        ylab = "p-value",
        outline = F)

wilcox.test(-log10(LiP_ratios_result_QTL$p_value), 
            -log10(LiP_ratios_result_noQTL$p_value))

## only single assigned measurements
# remove double assigned measurements
RM_ratio_single <- RM_LiP_ratio_final
BY_ratio_single <- BY_LiP_ratio_final

for(i in 1:nrow(SNP_offspring_final)){
  
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_ratio_i <- RM_ratio_single[i,]
  BY_ratio_i <- BY_ratio_single[i,]
  
  RM_ratio_RM_i <- RM_ratio_i[SNP_offspring_i == 1]
  BY_ratio_RM_i <- BY_ratio_i[SNP_offspring_i == 1]
  
  BY_ratio_BY_i <- BY_ratio_i[SNP_offspring_i == 0]
  RM_ratio_BY_i <- RM_ratio_i[SNP_offspring_i == 0]
  
  RM_double_i <- which(!is.na(RM_ratio_RM_i) & !is.na(BY_ratio_RM_i))
  BY_double_i <- which(!is.na(BY_ratio_BY_i) & !is.na(RM_ratio_BY_i))
  
  RM_ratio_single[i,RM_double_i] <- NA
  BY_ratio_single[i,BY_double_i] <- NA
  
}

# result table
LiP_ratios_result_single <- data.frame(matrix(NA, 
                                       nrow = nrow(SNP_offspring_final), 
                                       ncol = 9))
colnames(LiP_ratios_result_single) <- c("RM_Peptide", "RM_AA", "BY_Peptide", 
                                        "BY_AA", "p_value", "RM_mean", 
                                        "BY_mean", "local_QTL_protein", "MAF")

for(i in 1:nrow(peptide_SNP_single)){
  
  RM_peptide_i <- peptide_SNP_single[i, "Peptide"]
  BY_peptide_i <- peptide_SNP_single[i, "BY_Peptide"]
  RM_AA_i <- peptide_SNP_single[i, "RM_AA_1"]
  BY_AA_i <- peptide_SNP_single[i, "BY_AA_1"]
  SNP_offspring_i <- SNP_offspring_final[i,]
  RM_ratio_i <- RM_ratio_single[i,]
  BY_ratio_i <- BY_ratio_single[i,]
  local_QTL_protein_i <- peptide_SNP_single[i, "local_QTL_protein"]
  MAF_i <- peptide_SNP_single[i, "MAF_1"]
  
  RM_i <- RM_ratio_i[SNP_offspring_i == 1]
  BY_i <- BY_ratio_i[SNP_offspring_i == 0]
  
  if(sum(!is.na(RM_i)) >= 5 
     & sum(!is.na(BY_i)) >= 5){
    p_value_i <- wilcox.test(RM_i, BY_i)$p.value
  } else {
    p_value_i <- NA
  }
  
  LiP_ratios_result_single[i, "RM_Peptide"] <- RM_peptide_i
  LiP_ratios_result_single[i, "RM_AA"] <- RM_AA_i
  LiP_ratios_result_single[i, "BY_Peptide"] <- BY_peptide_i
  LiP_ratios_result_single[i, "BY_AA"] <- BY_AA_i
  LiP_ratios_result_single[i, "p_value"] <- p_value_i
  LiP_ratios_result_single[i, "RM_mean"] <- mean(RM_i, na.rm = T)
  LiP_ratios_result_single[i, "BY_mean"] <- mean(BY_i, na.rm = T)
  LiP_ratios_result_single[i, "local_QTL_protein"] <- local_QTL_protein_i
  LiP_ratios_result_single[i, "MAF"] <- MAF_i
}

significant_ratios_single <- sum(LiP_ratios_result_single$p_value <= 0.05, na.rm = T)
nonsignificant_ratios_single <- sum(LiP_ratios_result_single$p_value > 0.05, na.rm = T)
no_ratios_single <- sum(is.na(LiP_ratios_result_single$p_value))

p_values_final_single <- LiP_ratios_result_single$p_value
p_values_sign_single <- p_values_final_single[p_values_final <= 0.05]
median_sign_p_values_single <- median(p_values_sign_single, na.rm = T)
mean_sign_p_values_single <- mean(p_values_sign_single, na.rm = T)


# plot effect sizes against MAFs
LiP_ratios_result_single$effect_size <- abs(LiP_ratios_result_single$RM_mean 
                                            - LiP_ratios_result_single$BY_mean)

plot(LiP_ratios_result_single$effect_size, 
     LiP_ratios_result_single$MAF,
     xlab = "Effect Size",
     ylab = "MAF",
     main = "Relationship between MAF and Effect Size")
abline(a=0, b=1)

cor(LiP_ratios_result_single$effect_size, 
    LiP_ratios_result_single$MAF, use = "complete.obs")

### group AA substitution types
## create list with effect sizes per substitution type
# create column with both AA
LiP_ratios_result$AA_substitutions <- paste(LiP_ratios_result$RM_AA, 
                                            LiP_ratios_result$BY_AA, 
                                            sep = "")

# sort AA per entry
AA_sorted <- sapply(strsplit(LiP_ratios_result$AA_substitutions, ""), 
                    function(chars) paste0(sort(chars), collapse = ""))

# create list
AA_subs_effects <- split(LiP_ratios_result$effect_size, AA_sorted)
AA_subs_effects <- AA_subs_effects[-1] # remove NA entry

## test for differences in effect sizes
# all AA with more than 5 values
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/effect_AA_subst_all.png", 
    width = 1400, 
    height = 600)
par(cex=1.7)
boxplot(AA_subs_effects[sapply(AA_subs_effects, length)>=5],
        ylab = "Effect Size", 
        main = "Effect Sizes of specific Amino Acid Substitutions\n≥ 5 Values",
        col = "azure3")
dev.off()

# filtered for AA with more than 15 values
p_kruskal_comb <- kruskal.test(AA_subs_effects[sapply(AA_subs_effects, length)>=15])$p.value

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/effect_AA_subst_filtered.png", 
    width = 800, 
    height = 600)
par(cex=1.7)
boxplot(AA_subs_effects[sapply(AA_subs_effects, length)>=15], 
        ylab = "Effect Size", 
        main = "Effect Sizes of specific Amino Acid Substitutions\n≥ 15 Values",
        col = "azure3")
text(x = 6.5, y = 4, labels = paste0("p = ", signif(p_kruskal_comb, 3)))
dev.off()

# convert List into data frame
AA_subs_effects_df <- stack(AA_subs_effects)
colnames(AA_subs_effects_df) <- c("effect_size", "substitution")

# filter data frame for >= 15 measurement per AA
table_AA_subs <- table(AA_subs_effects_df$substitution)
filtered_AA_subs <- names(table_AA_subs[table_AA_subs >= 15])
AA_subs_effects_df <- AA_subs_effects_df[AA_subs_effects_df$substitution 
                                         %in% filtered_AA_subs,]

# pairwise wilcoxon test
pairwise.wilcox.test(AA_subs_effects_df$effect_size, 
                     AA_subs_effects_df$substitution, 
                     p.adjust.method = "BH")

#### save data ################################################################

# save frequency peptide SNP table as RDS
saveRDS(object = peptide_SNP, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/peptide_SNP.RDS")
saveRDS(object = SNP_offspring_final, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/SNP_offspring.RDS")
saveRDS(object = RM_LiP_ratio_final, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/RM_LiP_ratio.RDS")
saveRDS(object = BY_LiP_ratio_final, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/BY_LiP_ratio.RDS")
saveRDS(object = peptide_SNP_single, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/peptide_SNP_single_AA.RDS")
saveRDS(object = TrP_proteotypic_RM, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/TrP_proteotypic_RM.RDS")
saveRDS(object = TrP_proteotypic_BY, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/TrP_proteotypic_BY.RDS")
saveRDS(object = LiP_proteotypic_RM, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/LiP_proteotypic_RM.RDS")
saveRDS(object = LiP_proteotypic_BY, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/LiP_proteotypic_BY.RDS")
saveRDS(object = LiP_ratios_result, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/ratios_result_table.RDS")
