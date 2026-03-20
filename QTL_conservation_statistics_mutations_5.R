#### define parameters ########################################################

setwd("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/")

#### load libraries ##########################################################

library(ggplot2)
library(ggpubr)

#### load data ################################################################

allele_freq_filtered <- readRDS(file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/allele_frequencies_filtered.RDS")
protein_abundance <- readRDS(file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/protein_abundance.RDS")

#### data analysis ############################################################

# filter for silent and missense mutations
allele_freq_silent <- allele_freq_filtered[which(allele_freq_filtered$BY_AA 
                                                 == allele_freq_filtered$RM_AA),]
nrow(allele_freq_silent)

# filter for missense and nonsense mutations
allele_freq_missense <- allele_freq_filtered[which(allele_freq_filtered$BY_AA 
                                                   != allele_freq_filtered$RM_AA),]
nrow(allele_freq_missense)

## violin plots MAF, local QTL detection
# silent mutations
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics_mutations/violin_plot_MAF_localQTL_silent.png", 
    width = 800, 
    height = 600)
ggplot(allele_freq_silent, 
       aes(x = local_QTL, y = MAF, fill = local_QTL)) +
  geom_violin(trim = F, adjust = 0.7, color = "black") +  
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  labs(x = "QTL Status", y = "Minor Allele Frequency", 
       title = "Silent Mutations") +
  scale_fill_manual(values = c("cadetblue4", "cadetblue3")) +  
  theme_minimal() +
  theme(legend.position = "none",
        axis.title = element_text(size = 28),
        axis.text = element_text(size = 26),
        plot.title = element_text(size = 28, hjust = 0.5)
  ) +
  stat_compare_means(           # add wilcoxon test
    method = "wilcox.test",
    label.y = 0.55,
    label.x = 1.3,
    size= 12,
    label = "p.format"
  )
dev.off()

# missense mutations
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics_mutations/violin_plot_MAF_localQTL_missense.png", 
    width = 800, 
    height = 600)
ggplot(allele_freq_missense, 
       aes(x = local_QTL, y = MAF, fill = local_QTL)) +
  geom_violin(trim = F, adjust = 0.7, color = "black") +  
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  labs(x = "QTL Status", y = "Minor Allele Frequency", 
       title = "Missense and Nonsense Mutations") +
  scale_fill_manual(values = c("cadetblue4", "cadetblue3")) +  
  theme_minimal() +
  theme(legend.position = "none",
        axis.title = element_text(size = 28),
        axis.text = element_text(size = 26),
        plot.title = element_text(size = 28, hjust = 0.5)
  ) +
  stat_compare_means(           # add wilcoxon test
    method = "wilcox.test",
    label.y = 0.55,
    label.x = 1.3,
    size= 12,
    label = "p.format"
  )
dev.off()

## boxplot MAF, local QTL with high/low abundance
# plot silent mutations
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics_mutations/MAF_localQTL_abundance_silent.png", 
    width = 1200, 
    height = 675)
ggboxplot(allele_freq_silent, x = "group", y = "MAF",
          fill = "group", palette = "Blues", 
          xlab = "local QTL Status : Abundance", 
          ylab = "Minor Allele Frequency")+
          ggtitle("Silent Mutations")+
  theme_minimal() +
  theme(legend.position = "none",
        axis.title = element_text(size = 28),
        axis.text = element_text(size = 26),
        plot.title = element_text(size = 28, face = "bold", hjust = 0.5)
  )
dev.off()

# wilcoxon test silent mutations
pairwise.wilcox.test(allele_freq_silent$MAF, allele_freq_silent$group)

# plot missense mutations
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics_mutations/MAF_localQTL_abundance_missense.png", 
    width = 1200, 
    height = 675)
ggboxplot(allele_freq_missense, x = "group", y = "MAF",
          fill = "group", palette = "Blues", 
          xlab = "local QTL Status : Abundance", 
          ylab = "Minor Allele Frequency")+
  ggtitle("Missense and Nonsense Mutations")+
  theme_minimal() +
  theme(legend.position = "none",
        axis.title = element_text(size = 28),
        axis.text = element_text(size = 26),
        plot.title = element_text(size = 28, face = "bold", hjust = 0.5)
  )
dev.off()

# wilcoxon test missense mutations
pairwise.wilcox.test(allele_freq_missense$MAF, allele_freq_missense$group)

## boxplot MAF, abundance
# silent mutations
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics_mutations/MAF_abundance_silent.png", 
    width = 1200, 
    height = 675)
ggboxplot(allele_freq_silent, x = "abund", y = "MAF",
          fill = "abund", palette = "Blues", 
          xlab = "Abundance", 
          ylab = "Minor Allele Frequency") +
  ggtitle("Silent Mutations") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title = element_text(size = 28),
        axis.text = element_text(size = 26),
        plot.title = element_text(size = 28, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(           # add wilcoxon test
    method = "wilcox.test",
    label.y = 0.45,
    label.x = 1.4,
    size= 12,
    label = "p.format"
  )
dev.off()

# missense mutations
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics_mutations/MAF_abundance_missense.png", 
    width = 1200, 
    height = 675)
ggboxplot(allele_freq_missense, x = "abund", y = "MAF",
          fill = "abund", palette = "Blues", 
          xlab = "Abundance", 
          ylab = "Minor Allele Frequency") +
  ggtitle("Missense and Nonsense Mutations") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title = element_text(size = 28),
        axis.text = element_text(size = 26),
        plot.title = element_text(size = 28, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(           # add wilcoxon test
    method = "wilcox.test",
    label.y = 0.45,
    label.x = 1.4,
    size= 12,
    label = "p.format"
  )
dev.off()

## boxplot SNP counts, protein abundance
# no silent mutations
genes_SNP_count_missense <- as.data.frame(table(allele_freq_missense$genes)) # create data frame with SNP counts for each protein
names(genes_SNP_count_missense) <- c("Protein", "SNP_count")
genes_SNP_count_missense$mean_abundance <- protein_abundance$mean_abundance[
  match(genes_SNP_count_missense$Protein, protein_abundance$Protein)] # add mean abundance for each protein

# create boxplot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics_mutations/protein_abundance_SNP_count_missense.png", 
    width = 800, 
    height = 600)
par(mar=c(4,8,2,2))
boxplot(mean_abundance ~ SNP_count, 
        data = genes_SNP_count_missense, 
        main = "Missense and Nonsense Mutations",
        col = "lightsteelblue", 
        xlab = "SNP Count", 
        ylab = "Mean Protein Abundance",
        cex.lab = 2,
        cex.axis = 2)
dev.off()

# no silent mutations
genes_SNP_count_silent <- as.data.frame(table(allele_freq_silent$genes)) # create data frame with SNP counts for each protein
names(genes_SNP_count_silent) <- c("Protein", "SNP_count")
genes_SNP_count_silent$mean_abundance <- protein_abundance$mean_abundance[
  match(genes_SNP_count_silent$Protein, protein_abundance$Protein)] # add mean abundance for each protein

# create boxplot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics_mutations/protein_abundance_SNP_count_silent.png", 
    width = 800, 
    height = 600)
par(mar=c(4,8,2,2))
boxplot(mean_abundance ~ SNP_count, 
        data = genes_SNP_count_silent,
        main = "Silent Mutations",
        col = "lightsteelblue", 
        xlab = "SNP Count", 
        ylab = "Mean Protein Abundance",
        cex.lab = 2,
        cex.axis = 2)
dev.off()


## mean SNP counts for different groups in silent mutations
# create group protein vectors
no_qtl_low_rows_silent <- which(allele_freq_silent$group == "no QTL.low")
no_qtl_low_proteins_silent <- allele_freq_silent[no_qtl_low_rows_silent, "genes"]
no_qtl_low_proteins_silent <- unique(no_qtl_low_proteins_silent)

no_qtl_high_rows_silent <- which(allele_freq_silent$group == "no QTL.high")
no_qtl_high_proteins_silent <- allele_freq_silent[no_qtl_high_rows_silent, "genes"]
no_qtl_high_proteins_silent <- unique(no_qtl_high_proteins_silent)

qtl_low_rows_silent <- which(allele_freq_silent$group == "with QTL.low")
qtl_low_proteins_silent <- allele_freq_silent[qtl_low_rows_silent, "genes"]
qtl_low_proteins_silent <- unique(qtl_low_proteins_silent)

qtl_high_rows_silent <- which(allele_freq_silent$group == "with QTL.high")
qtl_high_proteins_silent <- allele_freq_silent[qtl_high_rows_silent, "genes"]
qtl_high_proteins_silent <- unique(qtl_high_proteins_silent)

# create vectors with SNP counts per group
SNP_no_qtl_low_silent <- NULL
SNP_no_qtl_high_silent <- NULL
SNP_qtl_low_silent <- NULL
SNP_qtl_high_silent <- NULL

for(i in 1:nrow(genes_SNP_count_silent)){
  gene_i <- genes_SNP_count_silent[i, "Protein"]
  SNP_count_i <- genes_SNP_count_silent[i, "SNP_count"]
  if(gene_i %in% no_qtl_low_proteins_silent){
    SNP_no_qtl_low_silent[i] <- SNP_count_i
  } else if(gene_i %in% no_qtl_high_proteins_silent){
    SNP_no_qtl_high_silent[i] <- SNP_count_i
  } else if(gene_i %in% qtl_low_proteins_silent){
    SNP_qtl_low_silent[i] <- SNP_count_i
  } else {
    SNP_qtl_high_silent[i] <- SNP_count_i
  }
}

# mean SNP count of each group
SNP_no_qtl_low_silent <- mean(SNP_no_qtl_low_silent, na.rm = T)
SNP_no_qtl_high_silent <- mean(SNP_no_qtl_high_silent, na.rm = T)
SNP_qtl_low_silent <- mean(SNP_qtl_low_silent, na.rm = T)
SNP_qtl_high_silent <- mean(SNP_qtl_high_silent, na.rm = T)

SNP_count_grouped_silent <- c(SNP_no_qtl_low_silent, 
                              SNP_no_qtl_high_silent, 
                              SNP_qtl_low_silent, 
                              SNP_qtl_high_silent)
names(SNP_count_grouped_silent) <- c("SNP_no_qtl_low", 
                                     "SNP_no_qtl_high", 
                                     "SNP_qtl_low", 
                                     "SNP_qtl_high")

# barplot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics_mutations/Barplot_SNP_QTL_Abund_silent.png", 
    width = 800, 
    height = 600)
par(mar=c(8,8,2,2))
labels <- c("No QTL\nlow abundance", 
            "No QTL\nhigh abundance", 
            "QTL\nlow abundance", 
            "QTL\nhigh abundance")
bp <- barplot(SNP_count_grouped_silent, 
              main = "Silent Mutations", 
              ylim = c(0, 8), 
              col = "lightsteelblue", 
              ylab = "Mean SNP Count", 
              names.arg = rep("", length(labels)),
              cex.axis = 2, 
              cex.lab = 2, 
              cex.main = 2)
text(x = bp, 
     y = -0.5, 
     labels = labels, 
     xpd = TRUE, 
     srt = 0, 
     adj = 0.5,
     cex = 1.6)
dev.off()

# fisher's exact test
with_qtl_con_silent <- c(length(qtl_high_rows_silent), length(qtl_low_rows_silent))
without_qtl_con_silent <- c(length(no_qtl_high_rows_silent), length(no_qtl_low_rows_silent))
con_table_groups_silent <- data.frame(without_qtl_con_silent, with_qtl_con_silent)
colnames(con_table_groups_silent) <- c("no QTL", "QTL")
rownames(con_table_groups_silent) <- c("high Abundance", "low Abundance")

fisher.test(as.matrix(con_table_groups_silent))

## binomial test

gene_length_included_silent <- gene_length[gene_length$genes %in% allele_freq_silent$genes,] # genes included in SNP analysis
gene_length_QTL_silent <- gene_length[gene_length$genes %in% qtl_low_proteins_silent 
                                        | gene_length$genes %in% qtl_high_proteins_silent,] # genes with detected QTL
gene_length_no_QTL_silent <- gene_length[gene_length$genes %in% no_qtl_low_proteins_silent 
                                           | gene_length$genes %in% no_qtl_high_proteins_silent,] # genes without detected QTL

# SNP counts for all, QTL and no QTL proteins
total_SNP_count_silent <- nrow(allele_freq_silent)
SNP_count_QTL_silent <- sum(allele_freq_silent$local_QTL)
SNP_count_no_QTL_missense <- total_SNP_count_silent - SNP_count_QTL_silent

# protein count for all, QTL and no QTL proteins
total_protein_count_silent <- length(unique(allele_freq_silent$genes))
protein_count_QTL_silent <- length(gene_length_QTL_silent$genes)
protein_count_no_QTL_silent <- total_protein_count_silent - protein_count_QTL_silent

# nucleotide count for all, QTL and no QTL proteins
total_nucleotide_count <- sum(gene_length_included$length)
nucleotide_count_qtl <- sum(gene_length_QTL$length)
nucleotide_count_no_qtl <- sum(gene_length_no_QTL$length)

# binomial test
binom.test(x = SNP_count_QTL_silent, 
           n = total_SNP_count_silent, 
           p = nucleotide_count_qtl/total_nucleotide_count, 
           alternative = "two.sided")


## mean SNP counts for different groups in missense mutations
# create group protein vectors
no_qtl_low_rows_missense <- which(allele_freq_missense$group == "no QTL.low")
no_qtl_low_proteins_missense <- allele_freq_missense[no_qtl_low_rows_missense, "genes"]
no_qtl_low_proteins_missense <- unique(no_qtl_low_proteins_missense)

no_qtl_high_rows_missense <- which(allele_freq_missense$group == "no QTL.high")
no_qtl_high_proteins_missense <- allele_freq_missense[no_qtl_high_rows_missense, "genes"]
no_qtl_high_proteins_missense <- unique(no_qtl_high_proteins_missense)

qtl_low_rows_missense <- which(allele_freq_missense$group == "with QTL.low")
qtl_low_proteins_missense <- allele_freq_missense[qtl_low_rows_missense, "genes"]
qtl_low_proteins_missense <- unique(qtl_low_proteins_missense)

qtl_high_rows_missense <- which(allele_freq_missense$group == "with QTL.high")
qtl_high_proteins_missense <- allele_freq_missense[qtl_high_rows_missense, "genes"]
qtl_high_proteins_missense <- unique(qtl_high_proteins_missense)

# create vectors with SNP counts per group
SNP_no_qtl_low_missense <- NULL
SNP_no_qtl_high_missense <- NULL
SNP_qtl_low_missense <- NULL
SNP_qtl_high_missense <- NULL

for(i in 1:nrow(genes_SNP_count_missense)){
  gene_i <- genes_SNP_count_missense[i, "Protein"]
  SNP_count_i <- genes_SNP_count_missense[i, "SNP_count"]
  if(gene_i %in% no_qtl_low_proteins_missense){
    SNP_no_qtl_low_missense[i] <- SNP_count_i
  } else if(gene_i %in% no_qtl_high_proteins_missense){
    SNP_no_qtl_high_missense[i] <- SNP_count_i
  } else if(gene_i %in% qtl_low_proteins_missense){
    SNP_qtl_low_missense[i] <- SNP_count_i
  } else {
    SNP_qtl_high_missense[i] <- SNP_count_i
  }
}

# mean SNP count of each group
SNP_no_qtl_low_missense <- mean(SNP_no_qtl_low_missense, na.rm = T)
SNP_no_qtl_high_missense <- mean(SNP_no_qtl_high_missense, na.rm = T)
SNP_qtl_low_missense <- mean(SNP_qtl_low_missense, na.rm = T)
SNP_qtl_high_missense <- mean(SNP_qtl_high_missense, na.rm = T)

SNP_count_grouped_missense <- c(SNP_no_qtl_low_missense, 
                                SNP_no_qtl_high_missense, 
                                SNP_qtl_low_missense, 
                                SNP_qtl_high_missense)
names(SNP_count_grouped_missense) <- c("SNP_no_qtl_low", 
                                       "SNP_no_qtl_high", 
                                       "SNP_qtl_low", 
                                       "SNP_qtl_high")

# barplot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics_mutations/Barplot_SNP_QTL_Abund_missense.png", 
    width = 800, 
    height = 600)
par(mar=c(8,8,2,2))
labels <- c("No QTL\nlow abundance", 
            "No QTL\nhigh abundance", 
            "QTL\nlow abundance", 
            "QTL\nhigh abundance")
bp <- barplot(SNP_count_grouped_missense, 
              main = "Missense and Nonsense Mutations", 
              ylim = c(0, 6), 
              col = "lightsteelblue", 
              ylab = "Mean SNP Count", 
              names.arg = rep("", length(labels)),
              cex.axis = 2, 
              cex.lab = 2, 
              cex.main = 2)
text(x = bp, 
     y = -0.5, 
     labels = labels, 
     xpd = TRUE, 
     srt = 0, 
     adj = 0.5,
     cex = 1.6)
dev.off()

# barplot for comparing fraction of SNPs in high abundant QTL proteins
fraction_high_abund_silent <- SNP_count_grouped_silent["SNP_qtl_high"]/(SNP_count_grouped_silent["SNP_qtl_high"] + SNP_count_grouped_silent["SNP_qtl_low"])
fraction_high_abund_missense <- SNP_count_grouped_missense["SNP_qtl_high"]/(SNP_count_grouped_missense["SNP_qtl_high"] + SNP_count_grouped_missense["SNP_qtl_low"])
fraction_high_abund <- c(fraction_high_abund_silent, fraction_high_abund_missense)
names(fraction_high_abund) <- c("Silent Mutations", "Missense and Nonsense Mutations")

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics_mutations/Barplot_SNP_fraction_high_abund.png", 
    width = 800, 
    height = 600)
par(mar=c(8,8,6,2))
barplot(fraction_high_abund, 
        main = "Fraction of SNPs\nin high abundant Proteins", 
        ylim = c(0, 0.7), 
        col = "lightsteelblue", 
        ylab = "Fraction",
        cex.axis = 2, 
        cex.lab = 2, 
        cex.main = 2,
        cex.names = 2)
dev.off()

## fisher's exact test
with_qtl_con_missense <- c(length(qtl_high_rows_missense), length(qtl_low_rows_missense))
without_qtl_con_missense <- c(length(no_qtl_high_rows_missense), length(no_qtl_low_rows_missense))
con_table_groups_missense <- data.frame(without_qtl_con_missense, with_qtl_con_missense)
colnames(con_table_groups_missense) <- c("no QTL", "QTL")
rownames(con_table_groups_missense) <- c("high Abundance", "low Abundance")

fisher.test(as.matrix(con_table_groups_missense))

## binomial test

gene_length_included_missense <- gene_length[gene_length$genes %in% allele_freq_missense$genes,] # genes included in SNP analysis
gene_length_QTL_missense <- gene_length[gene_length$genes %in% qtl_low_proteins_missense 
                                        | gene_length$genes %in% qtl_high_proteins_missense,] # genes with detected QTL
gene_length_no_QTL_missense <- gene_length[gene_length$genes %in% no_qtl_low_proteins_missense 
                                             | gene_length$genes %in% no_qtl_high_proteins_missense,] # genes without detected QTL

# SNP counts for all, QTL and no QTL proteins
total_SNP_count_missense <- nrow(allele_freq_missense)
SNP_count_QTL_missense <- sum(allele_freq_missense$local_QTL)
SNP_count_no_QTL_missense <- total_SNP_count_missense - SNP_count_QTL_missense

# protein count for all, QTL and no QTL proteins
total_protein_count_missense <- length(unique(allele_freq_missense$genes))
protein_count_QTL_missense <- length(gene_length_QTL_missense$genes)
protein_count_no_QTL_missense <- total_protein_count_missense - protein_count_QTL_missense

# nucleotide count for all, QTL and no QTL proteins
total_nucleotide_count <- sum(gene_length_included$length)
nucleotide_count_qtl <- sum(gene_length_QTL$length)
nucleotide_count_no_qtl <- sum(gene_length_no_QTL$length)

# binomial test
binom.test(x = SNP_count_QTL_missense, 
           n = total_SNP_count_missense, 
           p = nucleotide_count_qtl/total_nucleotide_count, 
           alternative = "two.sided")
