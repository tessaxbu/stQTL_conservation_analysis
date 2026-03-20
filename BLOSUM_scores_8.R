#### define parameters ########################################################

setwd("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/")

#### load libraries ##########################################################

install.packages("BiocManager")
BiocManager::install("Biostrings")

library(Biostrings)

data(BLOSUM62)

#### load data ################################################################

allele_freq_filtered <- readRDS(file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation_statistics/allele_frequencies_filtered.RDS")
LiP_ratios_result <- readRDS(file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_peptide_effect_sizes/ratios_result_table.RDS")

#### data analysis ############################################################

## protein data set
# add BLOSUM scores
allele_freq_filtered$BLOSUM_score <- mapply(function(x, y) BLOSUM62[x, y], 
                                            allele_freq_filtered$RM_AA, 
                                            allele_freq_filtered$BY_AA)

# compare BLOSUM for proteins with and without local QTL
p <- wilcox.test(BLOSUM_score ~ local_QTL, data = allele_freq_filtered)$p.value

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/BLOSUM_scores/histogramm_BLOSUM_localQTL.png", 
    width = 800, 
    height = 600)
ggplot(allele_freq_filtered, 
       aes(x = BLOSUM_score, fill = local_QTL)) +
  geom_histogram(aes(y = after_stat(count / tapply(count, group, sum)[group])),
                 position = "identity", alpha = 0.5, bins = 30, color = "black") +
  labs(x = "BLOSUM62 Score", y = "Relative Frequency per Group",
       title = "BLOSUM Scores by QTL Status") +
  scale_fill_manual(values = c("red3", "azure4")) +  
  theme_minimal() +
  theme(legend.position = "top",
        axis.title = element_text(size = 28),
        axis.text = element_text(size = 26),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  annotate("text", x = 0, y = 0.22, label = paste0("p = ", signif(p, 3)), size = 8)
dev.off()

## peptide data set
# remove NA rows
LiP_ratios_result_filtered <- LiP_ratios_result[!is.na(LiP_ratios_result$RM_AA) 
                                                & !is.na(LiP_ratios_result$BY_AA),]

# add BLOSUM scores
LiP_ratios_result_filtered$BLOSUM_score <- mapply(function(x, y) BLOSUM62[x, y],
                                                  LiP_ratios_result_filtered$RM_AA,
                                                  LiP_ratios_result_filtered$BY_AA)

# BLOSUM score and MAF
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/BLOSUM_scores/boxplots_BLOSUM_MAF.png", 
    width = 800, 
    height = 600)
ggplot(LiP_ratios_result_filtered, 
       aes(x = factor(BLOSUM_score), 
           y = MAF, fill = BLOSUM_score)) +
  geom_boxplot() +
  scale_fill_gradient(low = "pink", high = "red4") +
  labs(x = "BLOSUM62 Score", y = "Minor Allele Frequency",
       title = "Minor Allele Frequencies\nby BLOSUM Scores") +
  coord_cartesian(xlim = c(1, 7)) +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title = element_text(size = 28),
        axis.text = element_text(size = 26),
        plot.title = element_text(size = 28, hjust = 0.5))
dev.off()

# calculate median MAF per BLOSUM score
BLOSUM_MAF <- data.frame(LiP_ratios_result_filtered$BLOSUM_score,
                         LiP_ratios_result_filtered$MAF)
names(BLOSUM_MAF) <- c("BLOSUM_score", "MAF")

BLOSUM_MAF <- aggregate(MAF ~ BLOSUM_score,
                        data = BLOSUM_MAF,
                        FUN = median, na.rm = TRUE)

# spearman correlation
cor(BLOSUM_MAF$BLOSUM_score, 
    BLOSUM_MAF$MAF, 
    method = "spearman")

# BLOSUM score and effect size
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/BLOSUM_scores/boxplots_BLOSUM_effect_size.png", 
    width = 800, 
    height = 600)
ggplot(LiP_ratios_result_filtered, 
       aes(x = factor(BLOSUM_score), 
           y = effect_size, fill = BLOSUM_score)) +
  geom_boxplot(outlier.shape = NA) +
  scale_fill_gradient(low = "pink", high = "red4") +
  labs(x = "BLOSUM62 Score", y = "Effect Size",
       title = "Effect Sizes\nby BLOSUM Scores") +
  coord_cartesian(ylim = c(0, 3), xlim = c(1, 7)) +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title = element_text(size = 28),
        axis.text = element_text(size = 26),
        plot.title = element_text(size = 28, hjust = 0.5))
dev.off()

# calculate median effect size per BLOSUM score
BLOSUM_effect <- data.frame(LiP_ratios_result_filtered$BLOSUM_score, 
                            LiP_ratios_result_filtered$effect_size)
names(BLOSUM_effect) <- c("BLOSUM_score", "effect_size")

BLOSUM_effect <- aggregate(effect_size ~ BLOSUM_score, 
                                 data = BLOSUM_effect, 
                                 FUN = median, na.rm = TRUE)

# spearman correlation
cor(BLOSUM_effect$BLOSUM_score, 
    BLOSUM_effect$effect_size, 
    method = "spearman")
