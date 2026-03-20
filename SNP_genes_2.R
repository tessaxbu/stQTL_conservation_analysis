#### define parameters ########################################################

setwd("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/")

columns_BY_CDS <- c("chromosome", "source", "type", "start", "end", 
                    "score", "strand", "frame", "gene")


#### load libraries ###########################################################

install.packages("readxl")
install.packages("tidyr")

library(readxl)
library(writexl)
library(tidyr)
library(seqinr)


#### load data ################################################################

## import files

BY_CDS <- read.table(file = "/cellfile/DATASETS/Yeast/Multiomics/phosphoQTL_data/S288C_R6411_CDSonly.gff",
                     sep = "\t",
                     col.names = columns_BY_CDS)

SNP <- as.data.frame(read_excel("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/allele_frequencies/allele_frequencies.xlsx"))

SNP_all <- as.data.frame(read_excel("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/allele_frequencies/allele_overview.xlsx"))

BY_genes <- read.fasta(file = "/cellfile/DATASETS/Yeast/Multiomics/phosphoQTL_data/orf_coding_all_R64-1-1_20110203.fasta")

## convert files

# convert chromosome in BY_CDS
BY_CDS$chromosome <- sapply(BY_CDS$chromosome, convert_chromosome)

# convert SNPs to lower case
SNP$ref_allele <- tolower(SNP$ref_allele)
SNP$genotype <- tolower(SNP$genotype)

SNP_all$ref_allele <- tolower(SNP_all$ref_allele)
SNP_all$AAA_allele <- tolower(SNP_all$AAA_allele)
SNP_all$RM_allele <- tolower(SNP_all$RM_allele)

# split chrom_pos_all column in SNP_all
SNP_all <- SNP_all %>% separate(col = "chrom_pos_all", into = c("chromosome", "pos"))
SNP_all$pos <- as.numeric(SNP_all$pos)

#### data analysis ############################################################

### only common alt_alleles
## number of all SNPs
number_SNP <- nrow(SNP)
number_SNP

## add genes and codons to SNP
SNP <- detect_codons(gff = BY_CDS, SNPs = SNP)

# number of genes affected by a SNP
genes_SNP <- sum(!is.na(SNP$genes))
genes_SNP

## number of SNPs affecting different gene counts

# create new column with chromosome and position
SNP$chrom_pos <- paste(SNP$chromosome, SNP$pos, sep = " ")

# get table of different frequencies
gene_freq <- table(SNP$chrom_pos)

# number of SNPs affecting one gene
gene_freq_one <- names(gene_freq[gene_freq == 1])
SNP_one_gene <- nrow(SNP[SNP$chrom_pos %in% gene_freq_one & !is.na(SNP$genes), ])
SNP_one_gene

# number of SNPs affecting two genes
SNP_two_genes <- sum(gene_freq == 2)
SNP_two_genes

# number of SNPs affecting three genes
SNP_three_genes <- sum(gene_freq == 3)
SNP_three_genes

# delete chrom_pos column
SNP$chrom_pos <- NULL

## add BY AA to SNP

# add BY triplets
SNP <- triplets(SNPs = SNP, genes = BY_genes)

# add BY AA
SNP <- amino_acids(SNPs = SNP)

# specify BY columns
colnames(SNP)[colnames(SNP) == "triplet"] <- "BY_triplets"
colnames(SNP)[colnames(SNP) == "amino_acid"] <- "BY_AA"

## add RM AA to SNP

# add RM triplets
SNP <- RM_triplets(SNPs = SNP)

# add RM AA
SNP <- amino_acids(SNPs = SNP)

# specify RM columns
colnames(SNP)[colnames(SNP) == "triplet"] <- "RM_triplets"
colnames(SNP)[colnames(SNP) == "amino_acid"] <- "RM_AA"

## detect mutations

# number of silent mutations
silent_mutations <- length(which(SNP$BY_AA == SNP$RM_AA))
silent_mutations

# number of non silent mutations
nonsilent_mutations <- length(which(SNP$BY_AA != SNP$RM_AA))
nonsilent_mutations

# number of nonsense mutations
nonsense_mutations <- length(which(SNP$BY_AA != "*" & SNP$RM_AA == "*"))
nonsense_mutations

# number of stop-loss mutations
stoploss_mutations <- length(which(SNP$BY_AA == "*" & SNP$RM_AA != "*"))
stoploss_mutations

# number of missense mutations
missense_mutations <- nonsilent_mutations - (nonsense_mutations + stoploss_mutations)
missense_mutations

# create table
mutations <- data.frame(c("silent", "nonsense", "stop-loss", "missense"),
                        c(silent_mutations, nonsense_mutations, 
                          stoploss_mutations, missense_mutations))
names(mutations) <- c("mutation", "count")

### only different alt_alleles
## filter SNP_all for different alt_alleles

# detect common alt_alleles
remove_common <- which(SNP_all$AAA_allele == SNP_all$RM_allele)

# remove common alt_alleles
SNP_diff <- SNP_all[-remove_common, ]

## add genes and codons
SNP_diff <- detect_codons(gff = BY_CDS, SNPs = SNP_diff)

## filter for different datasets

# AAA
keep_AAA <- which(SNP_diff$AAA_allele != SNP_diff$ref_allele) # detect alt_alleles for AAA
AAA_diff_alleles <- SNP_diff[keep_AAA, ] # keep only rows with alt_alleles for AAA

number_AAA <- nrow(AAA_diff_alleles)
number_AAA # number of AAA SNPs

# RM
keep_RM <- which(SNP_diff$RM_allele != SNP_diff$ref_allele) # detect alt_alleles for RM
RM_diff_alleles <- SNP_diff[keep_RM, ] # keep only rows with alt_alleles for RM

number_RM <- nrow(RM_diff_alleles)
number_RM # number of RM SNPs

#### save data ################################################################

### distribution of affected codon position

## common results dataset
# create table
codon_pos_dis <- data.frame(c(1, 2, 3), 
                            c(sum(SNP$codon_pos == 1, na.rm = T), 
                              sum(SNP$codon_pos == 2, na.rm = T), 
                              sum(SNP$codon_pos == 3, na.rm = T)))
names(codon_pos_dis) <- c("codon position", "mutation count")

# create plot codon positions
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/SNP_genes/codon_positions_common_alleles.png", 
    width = 800, 
    height = 600) # create file
par(cex=1.7)
barplot(codon_pos_dis$`mutation count`, 
        names.arg = codon_pos_dis$`codon position`, 
        col = "azure4",
        main = "All Mutations",
        xlab = "codon position", 
        ylab = "mutation count", 
        ylim = c(0, max(codon_pos_dis$`mutation count`) * 1.2))
dev.off() # save and close file

# create plot mutation types
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/SNP_genes/mutation_types.png", 
    width = 800, 
    height = 600) # create file
par(cex=1.7)
barplot(mutations$`count`, 
        names.arg = mutations$`mutation`, 
        col = "azure4",
        main = "Counts of all Mutation Types",
        xlab = "types of mutation", 
        ylab = "count", 
        ylim = c(0, 20000))
dev.off() # save and close file

## different results dataset

# AAA
# create table
codon_pos_dis_AAA <- data.frame(c(1, 2, 3), 
                            c(sum(AAA_diff_alleles$codon_pos == 1, na.rm = T), 
                              sum(AAA_diff_alleles$codon_pos == 2, na.rm = T), 
                              sum(AAA_diff_alleles$codon_pos == 3, na.rm = T)))
names(codon_pos_dis_AAA) <- c("codon position", "mutation count")

# create plot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/SNP_genes/codon_positions_AAA_alleles.png", 
    width = 800, 
    height = 600) # create file
par(cex=1.7)
barplot(codon_pos_dis_AAA$`mutation count`, 
        names.arg = codon_pos_dis_AAA$`codon position`, 
        col = "cadetblue", 
        main = "unique AAA alternative alleles",
        xlab = "codon position", 
        ylab = "mutation count", 
        ylim = c(0, max(codon_pos_dis_AAA$`mutation count`) * 1.2))
dev.off() # save and close file

# RM
# create table
codon_pos_dis_RM <- data.frame(c(1, 2, 3), 
                                c(sum(RM_diff_alleles$codon_pos == 1, na.rm = T), 
                                  sum(RM_diff_alleles$codon_pos == 2, na.rm = T), 
                                  sum(RM_diff_alleles$codon_pos == 3, na.rm = T)))
names(codon_pos_dis_RM) <- c("codon position", "mutation count")

# create plot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/SNP_genes/codon_positions_RM_alleles.png", 
    width = 800, 
    height = 600) # create file
par(cex=1.7)
barplot(codon_pos_dis_RM$`mutation count`, 
        names.arg = codon_pos_dis_RM$`codon position`, 
        col = "cadetblue", 
        main = "unique RM alternative alleles",
        xlab = "codon position", 
        ylab = "mutation count", 
        ylim = c(0, max(codon_pos_dis_RM$`mutation count`) * 1.2))
dev.off() # save and close file

## save tables as one excel sheet

# create list of different tables
different_codon_positions <- list("common alleles" = codon_pos_dis, 
                                  "unique AAA alleles" = codon_pos_dis_AAA, 
                                  "unique RM alleles" = codon_pos_dis_RM,
                                  "count of mutation types" = mutations)

# save as excel sheet
write_xlsx(x = different_codon_positions, path = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/SNP_genes/codon_positions.xlsx")

### updated SNP table

# save as excel sheet
write_xlsx(x = SNP, path = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/SNP_genes/BY_RM_gene_annot.xlsx")
