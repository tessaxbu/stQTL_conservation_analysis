#### define parameters ########################################################

setwd("/cellfile/cellnet/LiPQTL/conservation_analysis/")

#### load libraries ##########################################################


#### load data ################################################################

LiP_Analyzed <- readRDS("/cellfile/cellnet/LiPQTL/Data/RMBYcross/LiPAnalyzeR4QTL/Data/LiPAnalyzeR_annotPepProt_spectroLiP_spectroTrP_combined29012025.rds")
localQTL <- readRDS("/cellfile/cellnet/LiPQTL/Data/RMBYcross/QTL_mapping/Data/investigations/local_qtl_ft.rds")
SNP_offspring <- read.table("/cellfile/cellnet/phosphoQTL/data/strain_genotype.tsv", header = T)
LiP_raw <- readRDS("/cellfile/cellnet/LiPQTL/Data/RMBYcross/LiPAnalyzeR4QTL/Data/LiPAnalyzeR_LiPPep_RUV_TrPPep_TrPProt_max66NAs29012025.rds")
LiP_raw <- LiP_raw[[1]]

allele_freq <- readRDS(file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation/allele_frequencies.RDS")
gene_length <- readRDS(file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/gene_length_LiP.RDS")

#### data analysis ############################################################

# add proteins to LiP table
LiP_raw$Protein <- LiP_Analyzed$Protein[match(rownames(LiP_raw), 
                                              LiP_Analyzed$quantID)]
LiP_raw$Protein <- gsub(x = LiP_raw$Protein , pattern = "_.*",replacement = "")
LiP_raw$Protein <- gsub(x = LiP_raw$Protein , pattern = ">",replacement = "")

# add gene length to allele_freq table
allele_freq$gene_length <- gene_length$length[match(allele_freq$genes, 
                                                    gene_length$genes)]

# create protein vector
allele_freq_proteins <- unique(allele_freq$genes)

# combine proteins with middle SNP position
chrom_pos_middle_pos <- NULL

for(i in 1:length(allele_freq_proteins)){
  protein_i <- allele_freq_proteins[i]
  gene_length_i <- mean(allele_freq[allele_freq$genes == protein_i, "gene_length"])
  gene_table_i <- allele_freq[allele_freq$genes == protein_i, ]
  middle_pos_i <- which.min(abs(gene_table_i[, "pos_gene"] - gene_length_i/2))
  chrom_pos_i <- paste(gene_table_i[middle_pos_i, "chromosome"], 
                       gene_table_i[middle_pos_i, "pos"])
  
  chrom_pos_middle_pos[i] <- chrom_pos_i
}

chrom_pos_middle_pos <- data.frame(allele_freq_proteins, chrom_pos_middle_pos)

# filter for proteins in LiP and SNP table
LiP_raw_filtered <- LiP_raw[LiP_raw$Protein %in% allele_freq_proteins,]

# add chromosome position to LiP table
LiP_raw_filtered$chrom_pos <- chrom_pos_middle_pos$chrom_pos_middle_pos[match(LiP_raw_filtered$Protein, 
                                                                              chrom_pos_middle_pos$allele_freq_proteins)]

SNP_offspring_test <- SNP_offspring[SNP_offspring$chrom_pos 
                                    %in% LiP_raw_filtered$chrom_pos,]
SNP_offspring_test <- left_join(
  LiP_raw_filtered["chrom_pos"],
  SNP_offspring_test,
  by = c("chrom_pos" = "chrom_pos"))

# copy BY columns in offspring table
copies_BY_test <- as.data.frame(replicate(10, SNP_offspring_test$BY4716))
colnames(copies_BY_test) <- paste0("BY4716__", 2:11)
BY_pos_test <- which(names(SNP_offspring_test) == "BY4716")
SNP_offspring_test <- cbind(SNP_offspring_test[1:BY_pos_test], 
                                copies_BY_test, 
                                SNP_offspring_test[(BY_pos_test + 1):ncol(SNP_offspring_test)])
names(SNP_offspring_test)[names(SNP_offspring_test) == "BY4716"] <- "BY4716__1"

# copy RM columns in offspring table
copies_RM_test <- as.data.frame(replicate(10, SNP_offspring_test$RM11_1a))
colnames(copies_RM_test) <- paste0("RM11_1a__", 2:11)
RM_pos_test <- which(names(SNP_offspring_test) == "RM11_1a")
SNP_offspring_test <- cbind(SNP_offspring_test[1:RM_pos_test], 
                                copies_RM_test)
names(SNP_offspring_test)[names(SNP_offspring_test) == "RM11_1a"] <- "RM11_1a__1"
names(SNP_offspring_test) <- gsub(x = names(SNP_offspring_test), 
                                      pattern = "RM11_1a", replacement = "RM11-1a")

# adapt strain names
names(LiP_raw_filtered)[1:110] <- gsub(x = names(LiP_raw_filtered)[1:110],
                                pattern = "__.*",replacement = "")

# create correct dimensions
SNP_offspring_test_final <- SNP_offspring_test[,6:137]
LiP_raw_final <- LiP_raw_filtered[,1:132]

# detect mean differences between RM and BY peptides
mean_difference <- NULL

for(i in 1:nrow(LiP_raw_final)){
  LiP_i <- LiP_raw_final[i,]
  offspring_i <- SNP_offspring_test_final[i,]
  
  RM_mean_i <- mean(LiP_i[offspring_i == 1], na.rm = T)
  BY_mean_i <- mean(LiP_i[offspring_i == 0], na.rm = T)
  
  mean_difference[i] <- abs(RM_mean_i - BY_mean_i)
}

names(mean_difference) <- rownames(LiP_raw_final)

# filter for non-polymorphic peptides
LiP_nonproteotypic <- LiP_Analyzed[LiP_Analyzed$isProteotypic == F, ]

mean_difference_non_polymorph <- mean_difference[names(mean_difference) 
                                                 %in% rownames(LiP_nonproteotypic)]

# non-polymorphic peptides with QTL
mean_difference_QTL <- mean_difference_non_polymorph[names(mean_difference_non_polymorph) 
                                                     %in% names(localQTL[localQTL])]

# non-polymorphic peptides without QTL
mean_difference_noQTL <- mean_difference_non_polymorph[names(mean_difference_non_polymorph) 
                                                       %in% names(localQTL[localQTL ==F])]

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_mapping_troubleshoot/mean_difference_non_polymorphic.png", 
    width = 800, 
    height = 600) # create file
par(cex=1.7)
boxplot((mean_difference_QTL), 
        (mean_difference_noQTL), 
        outline = F, names = c("QTL", "no QTL"), 
        ylab = "mean difference")
dev.off()
