#### define parameters ########################################################

setwd("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/")

#### load libraries ##########################################################


#### load data ################################################################

allele_freq <- readRDS(file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation/allele_frequencies.RDS") # SNP table with only gene affecting SNPs

#### data analysis ############################################################

## define RM and BY specific SNPs with 0.05 frequency threshold
# RM
RM_spec_SNP <- allele_freq[allele_freq$RM_freq <= 0.05, ]
RM_spec_SNP_count <- nrow(RM_spec_SNP)
RM_spec_SNP_count

# BY
BY_spec_SNP <- allele_freq[allele_freq$BY_freq <= 0.05, ]
BY_spec_SNP_count <- nrow(BY_spec_SNP)
BY_spec_SNP_count

## codon positions

# RM
# create table
RM_spec_codon_pos <- data.frame(c(1, 2, 3), 
                               c(sum(RM_spec_SNP$codon_pos == 1, na.rm = T), 
                                 sum(RM_spec_SNP$codon_pos == 2, na.rm = T), 
                                 sum(RM_spec_SNP$codon_pos == 3, na.rm = T)))
names(RM_spec_codon_pos) <- c("codon position", "mutation count")

# create plot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/RM_BY_specific_analysis/codon_positions_RM_specific.png", 
    width = 800, 
    height = 600) # create file
par(cex=1.7)
barplot(RM_spec_codon_pos$`mutation count`, 
        names.arg = RM_spec_codon_pos$`codon position`, 
        col = "azure2", 
        main = "RM specific Mutations",
        xlab = "codon position", 
        ylab = "mutation count", 
        ylim = c(0, max(RM_spec_codon_pos$`mutation count`) * 1.2))
dev.off() # save and close file

# BY
# create table
BY_spec_codon_pos <- data.frame(c(1, 2, 3), 
                                c(sum(BY_spec_SNP$codon_pos == 1, na.rm = T), 
                                  sum(BY_spec_SNP$codon_pos == 2, na.rm = T), 
                                  sum(BY_spec_SNP$codon_pos == 3, na.rm = T)))
names(BY_spec_codon_pos) <- c("codon position", "mutation count")

# create plot
png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/RM_BY_specific_analysis/codon_positions_BY_specific.png", 
    width = 800, 
    height = 600) # create file
par(cex=1.7)
barplot(BY_spec_codon_pos$`mutation count`, 
        names.arg = BY_spec_codon_pos$`codon position`, 
        col = "azure3", 
        main = "BY specific Mutations",
        xlab = "codon position", 
        ylab = "mutation count", 
        ylim = c(0, max(BY_spec_codon_pos$`mutation count`) * 1.2))
dev.off() # save and close file

## mutation types

# RM
# number of silent mutations
silent_mutations_RM <- length(which(RM_spec_SNP$BY_AA == RM_spec_SNP$RM_AA))
silent_mutations_RM

# number of non silent mutations
nonsilent_mutations_RM <- length(which(RM_spec_SNP$BY_AA != RM_spec_SNP$RM_AA))
nonsilent_mutations_RM

# number of nonsense mutations
nonsense_mutations_RM <- length(which(RM_spec_SNP$BY_AA != "*" & RM_spec_SNP$RM_AA == "*"))
nonsense_mutations_RM

# number of stop-loss mutations
stoploss_mutations_RM <- length(which(RM_spec_SNP$BY_AA == "*" & RM_spec_SNP$RM_AA != "*"))
stoploss_mutations_RM

# number of missense mutations
missense_mutations_RM <- nonsilent_mutations_RM - (nonsense_mutations_RM + stoploss_mutations_RM)
missense_mutations_RM

# create table
mutations_RM <- data.frame(c("silent", "nonsense", "stop-loss", "missense"),
                        c(silent_mutations_RM, nonsense_mutations_RM, 
                          stoploss_mutations_RM, missense_mutations_RM))
names(mutations_RM) <- c("mutation", "count")

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/RM_BY_specific_analysis/mutation_types_RM.png", 
    width = 800, 
    height = 600) # create file
par(cex=1.7)
barplot(mutations_RM$`count`, 
        names.arg = mutations_RM$`mutation`, 
        col = "azure2",
        main = "Counts of RM specific Mutation Types",
        xlab = "types of mutation", 
        ylab = "count", 
        ylim = c(0, 1500))
dev.off() # save and close file

# BY
# number of silent mutations
silent_mutations_BY <- length(which(BY_spec_SNP$BY_AA == BY_spec_SNP$RM_AA))
silent_mutations_BY

# number of non silent mutations
nonsilent_mutations_BY <- length(which(BY_spec_SNP$BY_AA != BY_spec_SNP$RM_AA))
nonsilent_mutations_BY

# number of nonsense mutations
nonsense_mutations_BY <- length(which(BY_spec_SNP$BY_AA != "*" & BY_spec_SNP$RM_AA == "*"))
nonsense_mutations_BY

# number of stop-loss mutations
stoploss_mutations_BY <- length(which(BY_spec_SNP$BY_AA == "*" & BY_spec_SNP$RM_AA != "*"))
stoploss_mutations_BY

# number of missense mutations
missense_mutations_BY <- nonsilent_mutations_BY - (nonsense_mutations_BY + stoploss_mutations_BY)
missense_mutations_BY

# create table
mutations_BY <- data.frame(c("silent", "nonsense", "stop-loss", "missense"),
                           c(silent_mutations_BY, nonsense_mutations_BY, 
                             stoploss_mutations_BY, missense_mutations_BY))
names(mutations_BY) <- c("mutation", "count")

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/RM_BY_specific_analysis/mutation_types_BY.png", 
    width = 800, 
    height = 600) # create file
par(cex=1.7)
barplot(mutations_BY$`count`, 
        names.arg = mutations_BY$`mutation`, 
        col = "azure3",
        main = "Counts of BY specific Mutation Types",
        xlab = "types of mutation", 
        ylab = "count", 
        ylim = c(0, 2500))
dev.off() # save and close file

