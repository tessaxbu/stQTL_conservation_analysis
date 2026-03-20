#### define parameters ########################################################

setwd("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/")

columns_BY_CDS <- c("chromosome", "source", "type", "start", "end", 
                    "score", "strand", "frame", "gene")

#### load libraries ###########################################################

install.packages("ggplot2")
install.packages("ggpubr")
install.packages("ggVennDiagram")

library(ggplot2)
library(ggpubr)
library(purrr)
library(ggVennDiagram)

#### load data ################################################################

localQTLs <- readRDS(file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation/localQTL_proteins.RDS")
allele_freq <- readRDS(file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation/allele_frequencies.RDS")
peptide_annotation <- readRDS(file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation/peptide_annotation.RDS")
localQTL_peptides <- readRDS("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation/localQTL_updated.RDS")
# old file: protein_abundance <- readRDS("/cellfile/cellnet/LiPQTL/Data/RMBYcross/02_trpprot_merged.rds")
protein_abundance <- readRDS("/cellfile/PROJECTS/stQTL/qtl_preprocessing_Lara/Output/recalculating_prot_abundance/all_trp_merged_filtered_new_prot_quant.rds")
protein_abundance <- protein_abundance$trp_prot_merged_maxlfq
BY_CDS <- read.table(file = "/cellfile/DATASETS/Yeast/Multiomics/phosphoQTL_data/S288C_R6411_CDSonly.gff",
                     sep = "\t", col.names = columns_BY_CDS)

#### data analysis ############################################################

## local QTL and conservation
# remove NA rows for local QTL column
allele_freq_filtered <- allele_freq[!is.na(allele_freq$local_QTL), ]

# add column with minor allele frequency
allele_freq_filtered$MAF <- pmin(allele_freq_filtered$RM_freq, allele_freq_filtered$BY_freq)

# boxplot frequency distance, local QTL detection
boxplot(freq_distance ~ local_QTL, 
        data = allele_freq_filtered,
        xlab = "QTL Status", 
        ylab = "Conservation Score", 
        col = c("cadetblue4", "cadetblue3"))

# violin plot frequency distance, local QTL detection
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/violin_plot_freq_QTL.png", 
    width = 800, 
    height = 600)
ggplot(allele_freq_filtered, 
       aes(x = local_QTL, y = freq_distance, fill = local_QTL)) +
  geom_violin(trim = F, adjust = 0.7, color = "black") +  
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  labs(x = "QTL Status", y = "Conservation Score") +
  scale_fill_manual(values = c("cadetblue4", "cadetblue3")) +  
  theme_minimal() +
  theme(legend.position = "none",
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 16)
  ) +
  stat_compare_means(           # add wilcoxon test
    method = "wilcox.test",
    label.y = 1.1,
    label.x = 1.4,
    size= 6,
    label = "p.format"
  )
dev.off()

# wilcoxon test MAF, local QTL detection
wilcox.test(MAF ~ local_QTL, 
            data = allele_freq_filtered)
wilcox_W <- as.numeric(wilcox.test(MAF ~ local_QTL, 
                                   data = allele_freq_filtered)$statistic)

# violin plots MAF, local QTL detection
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/violin_plot_MAF_localQTL.png", 
    width = 800, 
    height = 600)
ggplot(allele_freq_filtered, 
       aes(x = local_QTL, y = MAF, fill = local_QTL)) +
  geom_violin(trim = F, adjust = 0.7, color = "black") +  
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  labs(x = "QTL Status", y = "Minor Allele Frequency",
       title = "All Mutation Types") +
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

# permutation to exclude coincidences
localQTL_peptides <- localQTL_peptides[rownames(peptide_annotation)] # adjust peptide order
localQTL_proteins <- data.frame(peptide_annotation$Protein, 
                                localQTL_peptides) # create data frame with proteins and local QTL result
names(localQTL_proteins) <- c("Protein", "localQTL")

all_proteins <- peptide_annotation$Protein # create vector with all proteins
all_proteins <- unique(all_proteins) # just keep one entry per protein
all_proteins <- na.omit(all_proteins) # remove entries with >1 proteins
all_proteins_logical <- setNames(rep(FALSE, length(all_proteins)), 
                                 all_proteins) # create logical vector for proteins

wilcox_permutation <- NULL
set.seed(1)

for (i in 1:1000) {
  localQTL_proteins_permut <- localQTL_proteins # copy protein/local QTL data frame
  localQTL_proteins_permut$localQTL <- sample(localQTL_proteins$localQTL) # permutation for local QTL detection
  localQTL_proteins_permut <- localQTL_proteins_permut[localQTL_proteins_permut$localQTL == T,] # only retain proteins with local QTL
  localQTL_proteins_permut <- unique(localQTL_proteins_permut) # just keep one entry per protein
  
  all_proteins_logical_permut <- all_proteins_logical # copy logical protein vector
  all_proteins_logical_permut[names(all_proteins_logical_permut) 
                              %in% localQTL_proteins_permut$Protein] <- T # put T for proteins which can be found in local QTL data frame
  
  localQTL_permut_freq <- all_proteins_logical_permut[allele_freq_filtered$genes] # assign proteins from frequency table to local QTL detection
  
  permutation_table <- data.frame(allele_freq_filtered$MAF, 
                                  localQTL_permut_freq) # create data frame with MAF and local QTL detection
  names(permutation_table) <- c("MAF", 
                                "localQTL_permut_freq")
  wilcox_permutation[i] <- as.numeric(wilcox.test(MAF ~ localQTL_permut_freq, 
                                                  data = permutation_table)$statistic) # perform wilcoxon test and put statistic into vector
}

# histogram permutation analysis MAF
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/peptide_permutation_MAF.png", 
    width = 800, 
    height = 600)
par(cex=2)
hist(wilcox_permutation, 
     xlim = c(1000000,8000000), 
     main = "permutation analysis", 
     xlab = "Wilcoxon Statistics",
     col = "cadetblue") # create histogram with permutation results
abline(v = wilcox_W, col = "red", lwd = 2, lty = 1) # mark actual statistic result
dev.off()

## peptide counts and conservation
# add peptide count column to allele frequency table
table_peptides <- table(peptide_annotation$Protein) # table of different protein abundances = peptide counts per protein

peptide_count <- NULL

for (i in 1:nrow(allele_freq_filtered)){
  gene_i <- allele_freq_filtered[i, "genes"]
  peptide_count[i] <- table_peptides[gene_i] # create vector with peptide counts for genes in frequency table
}

allele_freq_filtered$peptide_count <- peptide_count # add vector as new column to frequency table

# round peptide counts to steps of 5
peptide_count_comb <- NULL

for (i in 1:nrow(allele_freq_filtered)){
  count_i <- allele_freq_filtered[i, "peptide_count"]
  peptide_count_comb[i] <- ceiling(count_i / 5) * 5
}
allele_freq_filtered$peptide_count_comb <- peptide_count_comb

# substitute numbers > 30 with highest value
high_numbers <- which(allele_freq_filtered$peptide_count_comb > 30)
allele_freq_filtered[high_numbers, "peptide_count_comb"] <- max(allele_freq_filtered$peptide_count_comb)

# get table of rounded peptide counts
table_peptides_round <- table(allele_freq_filtered$peptide_count_comb)
table_peptides_round

# boxplot MAF, peptide number
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/boxplot_freq_peptide_count_MAF.png", 
    width = 800, 
    height = 600)
ggboxplot(allele_freq_filtered, x = "peptide_count_comb", y = "MAF",
          fill = "peptide_count_comb", palette = "Blues") +
  stat_compare_means(method = "kruskal.test", 
                     label.y = 0.45, 
                     label.x = 2,
                     size = 12,
                     label = "p.format") +
  labs(x = "Maximum Peptide Count", y = "Minor Allele Frequency",
       title = "MAF for Proteins with different Numbers of Peptides") +
  theme(legend.position = "none",
        axis.title = element_text(size = 28),
        axis.text = element_text(size = 26),
        plot.title = element_text(size = 28, hjust = 0.5))
dev.off()

kruskal.test(MAF ~ peptide_count_comb, data = allele_freq_filtered)

## mean protein abundances
# add mean abundance for each protein
protein_abundance$mean_abundance <- rowMeans(protein_abundance[,2:133], na.rm = T)

# only retain protein and mean abundance information
protein_abundance[,2:133] <- NULL

# convert protein column
# protein_abundance$Protein <- gsub(x = protein_abundance$Protein, 
#                               pattern = ">", 
#                               replacement = "") # remove >
# 
# for (i in 1:nrow(protein_abundance)) {
#   protein_i <- unlist(strsplit(x = protein_abundance[i, "Protein"], 
#                                split = ";")) # convert protein string in row i into vector
#   protein_i <- gsub(x = protein_i, 
#                     pattern = "_.*", 
#                     replacement = "") # remove RM and BY indices
#   protein_i <- unique(x = protein_i) # only keep one entry per protein
#   if (length(protein_i) == 1) {
#     protein_abundance[i, "Protein"] <- protein_i # if only one protein is left, put protein into protein column
#   } else {
#     protein_abundance[i, "Protein"] <- NA # if more than one protein is left, put NA into protein column
#   }
# }

# map local QTL information to mean protein abundances
protein_abundance$localQTL <- localQTLs[protein_abundance$Protein]

# delete rows with missing local QTL information
protein_abundance <- protein_abundance[!is.na(protein_abundance$localQTL),]

# only keep retain protein once
protein_abundance <- protein_abundance[!duplicated(protein_abundance$Protein),]

# boxplot protein abundance, local QTL detection
boxplot(mean_abundance ~ localQTL, 
        data = protein_abundance,
        xlab = "QTL Status", 
        ylab = "Mean Protein Abundance", 
        col = c("cyan4", "cyan3"))

# violin plot protein abundance, local QTL detection
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/protein_abundance_localQTL.png", 
    width = 800, 
    height = 600)
ggplot(protein_abundance, 
       aes(x = localQTL, y = mean_abundance, fill = localQTL)) +
  geom_violin(trim = F, adjust = 0.7, color = "black") +  
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  labs(x = "QTL Status", y = "Mean Protein Abundance",
       title = "All Mutation Types") +
  scale_fill_manual(values = c("cyan4", "cyan3")) +  
  theme_minimal() +
  theme(legend.position = "none",
        axis.title = element_text(size = 28),
        axis.text = element_text(size = 26),
        plot.title = element_text(size = 28, hjust = 0.5)
  ) +
  stat_compare_means(           # add wilcoxon test
    method = "wilcox.test",
    label.y = 25,
    label.x = 1.3,
    size= 12,
    label = "p.format"
  )
dev.off()

# boxplot SNP counts, mean abundance

# all mutations
genes_SNP_count <- as.data.frame(table(allele_freq_filtered$genes)) # create data frame with SNP counts for each protein
names(genes_SNP_count) <- c("Protein", "SNP_count")
genes_SNP_count$mean_abundance <- protein_abundance$mean_abundance[
  match(genes_SNP_count$Protein, protein_abundance$Protein)] # add mean abundance for each protein

genes_SNP_count_filtered <- genes_SNP_count[genes_SNP_count$SNP_count <= 30, ] # remove values with 1-2 counts

# create boxplot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/protein_abundance_SNP_count.png", 
    width = 800, 
    height = 600)
par(mar=c(4,8,2,2))
boxplot(mean_abundance ~ SNP_count, 
        data = genes_SNP_count_filtered, 
        col = "lightsteelblue", 
        xlab = "SNP Count", 
        ylab = "Mean Protein Abundance",
        cex.lab = 2,
        cex.axis = 2)
dev.off()

# no silent mutations
allele_freq_missense <- allele_freq_filtered[which(allele_freq_filtered$BY_AA 
                                                   != allele_freq_filtered$RM_AA),] # filter for missense and nonsense mutations
genes_SNP_count_missense <- as.data.frame(table(allele_freq_missense$genes)) # create data frame with SNP counts for each protein
names(genes_SNP_count_missense) <- c("Protein", "SNP_count")
genes_SNP_count_missense$mean_abundance <- protein_abundance$mean_abundance[
  match(genes_SNP_count_missense$Protein, protein_abundance$Protein)] # add mean abundance for each protein

# create boxplot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/protein_abundance_SNP_count_missense.png", 
    width = 800, 
    height = 600)
par(mar=c(4,8,2,2))
boxplot(mean_abundance ~ SNP_count, 
        data = genes_SNP_count_missense, 
        col = "lightsteelblue", 
        xlab = "SNP Count", 
        ylab = "Mean Protein Abundance",
        cex.lab = 2,
        cex.axis = 2)
dev.off()

# boxplot MAF, local QTL with high/low abundance
protein_abundance <- cbind(protein_abundance, 
                           high_abundance = protein_abundance$mean_abundance 
                           >= median(protein_abundance$mean_abundance, 
                                     na.rm = T)) # add column with high/low abundance information
rownames(protein_abundance) <- protein_abundance$Protein # convert protein column to row names

hasQTL <- protein_abundance[allele_freq_filtered$genes, "localQTL"] # create vector with local QTL information
hasQTL <- ifelse(hasQTL, "with QTL", "no QTL") # change T to with QTL and F to no QTL

abund <- protein_abundance[allele_freq_filtered$genes, "high_abundance"] # create vector with abundance information
abund <- ifelse(abund, "high", "low") # change T to high and F to low

allele_freq_filtered$group <- interaction(hasQTL, abund) # combine QTL and abundance vectors to new column

pairwise.wilcox.test(allele_freq_filtered$MAF, allele_freq_filtered$group) # pairwise wilcoxon test

# create boxplot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/MAF_localQTL_abundance.png", 
    width = 1200, 
    height = 675)
ggboxplot(allele_freq_filtered, x = "group", y = "MAF",
          fill = "group", palette = "Blues", 
          xlab = "local QTL Status : Abundance", 
          ylab = "Minor Allele Frequency",
          title = "MAF grouped by local QTL Status and Protein Abundance") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title = element_text(size = 28),
        axis.text = element_text(size = 26),
        plot.title = element_text(size = 28, hjust = 0.5)
  )
dev.off()

# boxplot MAF, abundance
allele_freq_filtered$abund <- as.factor(abund)

pairwise.wilcox.test(allele_freq_filtered$MAF, allele_freq_filtered$abund)

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/MAF_abundance.png", 
    width = 1200, 
    height = 675)
ggboxplot(allele_freq_filtered, x = "abund", y = "MAF",
          fill = "abund", palette = "Blues", 
          xlab = "Abundance", 
          ylab = "Minor Allele Frequency") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title = element_text(size = 28),
        axis.text = element_text(size = 26)
  ) +
  stat_compare_means(           # add wilcoxon test
    method = "wilcox.test",
    label.y = 0.45,
    label.x = 1.4,
    size= 12,
    label = "p.format"
  )
dev.off()

# Venn Diagramm
high_abund <- data.frame(allele_freq_filtered$genes, allele_freq_filtered$abund)
names(high_abund) <- c("Protein", "abund")
high_abund <- high_abund[high_abund$abund == "high", ]
high_abund <- high_abund$Protein
high_abund <- unique(high_abund)

has_QTL <- data.frame(allele_freq_filtered$genes, allele_freq_filtered$local_QTL)
names(has_QTL) <- c("Protein", "QTL")
has_QTL <- has_QTL[has_QTL$QTL == T, ]
has_QTL <- has_QTL$Protein
has_QTL <- unique(has_QTL)

high_MAF <- data.frame(allele_freq_filtered$genes, allele_freq_filtered$MAF)
names(high_MAF) <- c("Protein", "MAF")
high_MAF <- aggregate(MAF ~ Protein, data = high_MAF, FUN = mean, na.rm = TRUE)
high_MAF <- high_MAF[high_MAF$MAF >= median(high_MAF$MAF),]
high_MAF <- high_MAF$Protein


venn_data <- list(
  "High MAF" = high_MAF,
  "Local QTL" = has_QTL,
  "High Abundance" = high_abund
)

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/venn_MAF_QTL_abund.png", 
    width = 1200, 
    height = 675)
ggVennDiagram(venn_data)
dev.off()

# Barplot
# copy venn list
sets <- venn_data

# save all possible combinations
combos <- unlist(lapply(1:length(sets), function(i) {
  combn(names(sets), i, simplify = FALSE)
}), recursive = FALSE)

# calculate overlaps
group_counts <- map_df(combos, function(groups) {
  group_name <- paste(groups, collapse = " + ")
  proteins <- Reduce(intersect, sets[groups])
  data.frame(Group = group_name, Count = length(unique(proteins)))
})

# calculate number of groups per combination
group_counts$GroupSize <- sapply(strsplit(group_counts$Group, " \\+ "), length)

# sort number of groups per combination
group_counts <- group_counts[order(-group_counts$GroupSize, group_counts$Group), ]

# convert group to factor
group_counts$Group <- factor(group_counts$Group, levels = group_counts$Group)
group_counts$Group <- gsub(" \\+ ", "\n", group_counts$Group)
group_counts$Group <- factor(group_counts$Group, levels = group_counts$Group)

# create plot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/Barplot_MAF_QTL_Abund.png", 
    width = 1700, 
    height = 900)
ggplot(group_counts, aes(x = Group, y = Count)) +
  geom_bar(stat = "identity", fill = "lightsteelblue") +
  geom_text(aes(label = Count), vjust = -0.2, size = 10) +
  labs(
    x = "Group Combination",
    y = "Protein Count",
    title = "Overlap of High MAF, Local QTL, and High Abundance"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.margin = margin(t = 20, r = 10, b = 10, l = 10),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 22),
    axis.title = element_text(size = 32),
    plot.title = element_text(size = 32, hjust = 0.5)
  )
dev.off()

## mean SNP counts for different groups
# create group protein vectors
no_qtl_low_rows <- which(allele_freq_filtered$group == "no QTL.low")
no_qtl_low_proteins <- allele_freq_filtered[no_qtl_low_rows, "genes"]
no_qtl_low_proteins <- unique(no_qtl_low_proteins)

no_qtl_high_rows <- which(allele_freq_filtered$group == "no QTL.high")
no_qtl_high_proteins <- allele_freq_filtered[no_qtl_high_rows, "genes"]
no_qtl_high_proteins <- unique(no_qtl_high_proteins)

qtl_low_rows <- which(allele_freq_filtered$group == "with QTL.low")
qtl_low_proteins <- allele_freq_filtered[qtl_low_rows, "genes"]
qtl_low_proteins <- unique(qtl_low_proteins)

qtl_high_rows <- which(allele_freq_filtered$group == "with QTL.high")
qtl_high_proteins <- allele_freq_filtered[qtl_high_rows, "genes"]
qtl_high_proteins <- unique(qtl_high_proteins)

# create vectors with SNP counts per group
SNP_no_qtl_low <- NULL
SNP_no_qtl_high <- NULL
SNP_qtl_low <- NULL
SNP_qtl_high <- NULL

for(i in 1:nrow(genes_SNP_count)){
  gene_i <- genes_SNP_count[i, "Protein"]
  SNP_count_i <- genes_SNP_count[i, "SNP_count"]
  if(gene_i %in% no_qtl_low_proteins){
    SNP_no_qtl_low[i] <- SNP_count_i
  } else if(gene_i %in% no_qtl_high_proteins){
    SNP_no_qtl_high[i] <- SNP_count_i
  } else if(gene_i %in% qtl_low_proteins){
    SNP_qtl_low[i] <- SNP_count_i
  } else {
    SNP_qtl_high[i] <- SNP_count_i
  }
}

# mean SNP count of each group
SNP_no_qtl_low <- mean(SNP_no_qtl_low, na.rm = T)
SNP_no_qtl_high <- mean(SNP_no_qtl_high, na.rm = T)
SNP_qtl_low <- mean(SNP_qtl_low, na.rm = T)
SNP_qtl_high <- mean(SNP_qtl_high, na.rm = T)

SNP_count_grouped <- c(SNP_no_qtl_low, 
                       SNP_no_qtl_high, 
                       SNP_qtl_low, 
                       SNP_qtl_high)
names(SNP_count_grouped) <- c("SNP_no_qtl_low", 
                              "SNP_no_qtl_high", 
                              "SNP_qtl_low", 
                              "SNP_qtl_high")

# barplot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/Barplot_SNP_QTL_Abund.png", 
    width = 800, 
    height = 600)
par(mar=c(8,8,2,2))
labels <- c("No QTL\nlow abundance", 
            "No QTL\nhigh abundance", 
            "QTL\nlow abundance", 
            "QTL\nhigh abundance")
bp <- barplot(SNP_count_grouped, 
              main = "All Mutation Types", 
              ylim = c(0, 12), 
              col = "lightsteelblue", 
              ylab = "Mean SNP Count", 
              names.arg = rep("", length(labels)),  # keine Labels hier
              cex.axis = 2, 
              cex.lab = 2, 
              cex.main = 2)
text(x = bp, 
     y = -0.8, 
     labels = labels, 
     xpd = TRUE, 
     srt = 0, 
     adj = 0.5, 
     cex = 1.6)
dev.off()

## fisher's exact test for total SNP counts per group
with_qtl_con <- c(length(qtl_high_rows), length(qtl_low_rows))
without_qtl_con <- c(length(no_qtl_high_rows), length(no_qtl_low_rows))
con_table_groups <- data.frame(without_qtl_con, with_qtl_con)
colnames(con_table_groups) <- c("no QTL", "QTL")
rownames(con_table_groups) <- c("high Abundance", "low Abundance")

fisher.test(as.matrix(con_table_groups))

## binomial test for total SNP counts
# create table with gene length
gene_length <- data.frame(BY_CDS$start, BY_CDS$end, BY_CDS$gene)
names(gene_length) <- c("start", "end", "gene")
gene_length$exon_length <- gene_length$end - gene_length$start # calculate exon length

gene_length_column <- NULL
for(i in 1:nrow(gene_length)){
  gene_i <- gene_length[i, "gene"]
  gene_length_column[i] <- sum(gene_length[which(gene_length$gene == gene_i), 
                                           "exon_length"])
}
gene_length$gene_length_column <- gene_length_column # calculate gene length

gene_length <- data.frame(gene_length$gene, gene_length$gene_length_column)
names(gene_length) <- c("genes", "length")
gene_length <- unique(gene_length) # create table with gene and gene length

gene_length_included <- gene_length[gene_length$genes %in% allele_freq_filtered$genes,] # genes included in SNP analysis
gene_length_QTL <- gene_length[gene_length$genes %in% has_QTL,] # genes with detected QTL
gene_length_no_QTL <- gene_length_included[!(gene_length_included$genes %in% has_QTL),] # genes without detected QTL

allele_freq_filtered$gene_length <- gene_length$length[match(allele_freq_filtered$genes, 
                                                             gene_length$genes)] # add gene length to SNP table
# SNP counts for all, QTL and no QTL proteins
total_SNP_count <- nrow(allele_freq_filtered)
SNP_count_QTL <- sum(allele_freq_filtered$local_QTL)
SNP_count_no_QTL <- total_SNP_count - SNP_count_QTL

# protein count for all, QTL and no QTL proteins
total_protein_count <- length(unique(allele_freq_filtered$genes))
protein_count_QTL <- length(has_QTL)
protein_count_no_QTL <- total_protein_count - protein_count_QTL

# nucleotide count for all, QTL and no QTL proteins
total_nucleotide_count <- sum(gene_length_included$length)
nucleotide_count_qtl <- sum(gene_length_QTL$length)
nucleotide_count_no_qtl <- sum(gene_length_no_QTL$length)

# binomial test
binom.test(x = SNP_count_QTL, 
           n = total_SNP_count, 
           p = nucleotide_count_qtl/total_nucleotide_count, 
           alternative = "two.sided")

#### save data ################################################################

# save frequency table as RDS
saveRDS(object = allele_freq_filtered, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/allele_frequencies_filtered.RDS")

# save abundance table as RDS
saveRDS(object = protein_abundance, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/protein_abundance.RDS")

# save local QTL proteins as RDS
localQTL_protein_vec <- c(qtl_high_proteins, qtl_low_proteins)
saveRDS(object= localQTL_protein_vec, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/localQTL_proteins_analyzed.RDS")

# save gene lengths as RDS
saveRDS(object= gene_length, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/gene_length_LiP.RDS")
