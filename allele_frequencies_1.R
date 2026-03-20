#### define parameters ########################################################

setwd("/cellfile/cellnet/LiPQTL/conservation_analysis/")

# AAA refers to the data extracted for RM11-1a from Peter et al., 2018
# all_strains refers to the whole data extracted from Peter et al., 2018

columns_AAA <- c("chromosome", "pos", "n_alleles", "n_chr", "ref_allele", 
             "alt_allele_1","alt_allele_2", "alt_allele_3", 
             "alt_allele_4", "alt_allele_5", "alt_allele_6")

columns_RM <- c("chromosome", "pos", "ID", "ref_allele", "alt_allele", "qual", 
                "filter", "info", "format", "result")

#### load libraries ###########################################################

install.packages("dplyr")
install.packages("gtools")
install.packages("writexl")

library(tidyr)
library(dplyr)
library(writexl)
library(gtools)

#### load data ################################################################

### import files

AAA <- read.table("/cellfile/DATASETS/Yeast/Genomics/Public/peter2018_vcf/out_AAA.frq.count",
                  sep = "\t",
                  fill = T,
                  row.names = NULL,
                  skip = 1,
                  col.names = columns_AAA,
                  na.strings = "")

all_strains <- read.table("/cellfile/DATASETS/Yeast/Genomics/Public/peter2018_vcf/out.frq.count", 
                          sep = "\t", 
                          fill = T, 
                          row.names = NULL,
                          skip = 1, 
                          col.names = columns_AAA,
                          na.strings = "")

RM <- read.table("/cellfile/DATASETS/Yeast/Multiomics/phosphoQTL_data/RM.vcf",
                 sep = "\t",
                 row.names = NULL,
                 col.names = columns_RM)

### convert files

## convert chromosome in RM

# delete mitochondrial chromosomes
RM <- RM[-grep("chrM", RM$chromosome), ]

# apply convert_chromosome function on column "chromosome"
RM$chromosome <- sapply(RM$chromosome, convert_chromosome)

## remove heterozygous results in RM

# convert result column to only keep GT and remove PL and GQ
RM$result <- gsub(x = RM$result,pattern = ":.*",replacement = "")

# remove heterozygous results
RM_homoz <- filter(RM, result == "1/1") # only keep homozygous genotype
RM_homoz$alt_allele <- gsub(x = RM_homoz$alt_allele, 
                            pattern = ",.*", 
                            replacement = "") # only keep the first and correct alt_allele

RM_homoz$genotype <- RM_homoz$alt_allele # create genotype column


## combine alt_allele_x columns in AAA into one

# define alt_allele_x columns
alt_allele_columns_AAA <- grep(pattern = "alt_allele",
                               colnames(AAA),
                               value = T)

# remove :0 entries with missing in alt_allele_x columns values for AAA
AAA[,alt_allele_columns_AAA] <- lapply(AAA[, alt_allele_columns_AAA], 
                                       function(x) ifelse(grepl(":0$", x), 
                                                          NA, x))


# combine alt_allele_x columns
AAA <- AAA %>% unite("alt_allele", all_of(alt_allele_columns_AAA), na.rm = T)

## remove heterozygous results in AAA

# detect homozygous genotype in AAA
AAA$genotype <- ifelse(grepl(":2", AAA$ref_allele), AAA$ref_allele,
                       ifelse(grepl(":2", AAA$alt_allele), AAA$alt_allele, 
                              "")) # create genotype column only with homozygous genotype in alt_allele or ref_allele
AAA$genotype <- gsub(x = AAA$genotype, pattern = ":.*", replacement = "") # remove allele counts and only keep the alleles in genotype
AAA$ref_allele <- gsub(x = AAA$ref_allele, pattern = ":.*", replacement = "") # remove allele counts and only keep the alleles in ref_allele
AAA$alt_allele <- gsub(x = AAA$alt_allele, pattern = ":.*", replacement = "") # remove allele counts and only keep the alleles in alt_allele

# remove rows with missing entries in genotype
AAA_homoz <- AAA %>% filter(!is.na(genotype) & genotype != "") 

#### data analysis ############################################################

### filter for common results in RM and AAA

## get allele counts in AAA and RM

# get allele counts
nrow(AAA_homoz)
nrow(RM_homoz)

## reduce duplicates to only allele matches

# combine chromosome and pos in a new column
AAA_homoz$chrom_pos <- paste(AAA_homoz$chromosome, 
                             AAA_homoz$pos)

RM_homoz$chrom_pos <- paste(RM_homoz$chromosome, 
                            RM_homoz$pos)

# combine chrom_pos and genotype in a new column
AAA_homoz$chrom_pos_allele <- paste(AAA_homoz$chrom_pos, 
                                    AAA_homoz$genotype)

RM_homoz$chrom_pos_allele <- paste(RM_homoz$chrom_pos,
                                   RM_homoz$genotype)

# get duplicates in RM_common_pos
duplicates_RM <- RM_homoz[duplicated(RM_homoz$chrom_pos) 
                               | duplicated(RM_homoz$chrom_pos, 
                                            fromLast = T), ]
print(duplicates_RM)

# create vector with not matching allele version
remove_alleles_RM <- character(nrow(duplicates_RM)) # create vector

for (i in 1:nrow(duplicates_RM)) { # define length of for loop
  allele_RM_i <- duplicates_RM[i,"chrom_pos_allele"] # define allele at position i
  remove_allele_RM_i <- if(any(grepl(pattern = allele_RM_i, 
                                     x = AAA_homoz$chrom_pos_allele))){
    NA
  } else {
    allele_RM_i # if allele is not in AAA_common_pos, add to remove_alleles_RM
  }
  remove_alleles_RM[i] <- remove_allele_RM_i
}

# delete rows with not matching allele version in RM_common_pos
RM_homoz <- RM_homoz %>% filter(!chrom_pos_allele %in% remove_alleles_RM)

# get duplicates in AAA_common_pos
duplicates_AAA <- AAA_homoz[duplicated(AAA_homoz$chrom_pos) 
                                 | duplicated(AAA_homoz$chrom_pos, 
                                              fromLast = T), ]
print(duplicates_AAA)

# create vector with not matching allele version
remove_alleles_AAA <- character(nrow(duplicates_AAA)) # create vector

for (i in seq_len(nrow(duplicates_AAA))) { # define length of for loop
  allele_AAA_i <- duplicates_AAA[i,"chrom_pos_allele"] # define allele at position i
  remove_allele_AAA_i <- if(any(grepl(pattern = allele_AAA_i, 
                                      x = RM_homoz$chrom_pos_allele))){ 
    NA
  } else {
    allele_AAA_i #if allele is not in AAA_common_pos, add to remove_alleles_RM
  }
  remove_alleles_AAA[i] <- remove_allele_AAA_i
}

# delete rows with not matching allele version in RM_common_pos
AAA_homoz <- AAA_homoz %>% filter(!chrom_pos_allele %in% remove_alleles_AAA)

# get allele counts
nrow(AAA_homoz)
nrow(RM_homoz)

## filter for common positions in AAA and RM

# get common positions
common_positions <- AAA_homoz$chrom_pos[AAA_homoz$chrom_pos 
                                        %in% RM_homoz$chrom_pos]

# filter for common positions in RM and AAA
RM_common_pos <- RM_homoz[RM_homoz$chrom_pos %in% common_positions, ]
AAA_common_pos <- AAA_homoz[AAA_homoz$chrom_pos %in% common_positions, ]

# get numbers of common positions
nrow(AAA_common_pos)
nrow(RM_common_pos)

## remove different ref_alleles in homoz tables

# create table with common positions
positions_diff_ref <- data.frame(RM_common_pos$chrom_pos, 
                                 RM_common_pos$ref_allele, 
                                 AAA_common_pos$ref_allele)

# filter for different ref_alleles
positions_diff_ref <- positions_diff_ref[positions_diff_ref$RM_common_pos.ref_allele 
                                         != positions_diff_ref$AAA_common_pos.ref_allele, ]
nrow(positions_diff_ref)

# remove columns with different ref_alleles
RM_homoz <- RM_homoz %>% filter(! RM_homoz$chrom_pos %in% 
                                            positions_diff_ref$RM_common_pos.chrom_pos)

AAA_homoz <- AAA_homoz %>% filter(! AAA_homoz$chrom_pos %in% 
                                            positions_diff_ref$RM_common_pos.chrom_pos)

nrow(RM_homoz)
nrow(AAA_homoz)

# filter for detected alt_alleles in AAA_homoz
AAA_homoz_alt <- AAA_homoz[AAA_homoz$alt_allele == AAA_homoz$genotype, ]

nrow(AAA_homoz_alt)

## detect numbers of common and different alleles

# filter for common genotype
common_genotype <- RM_homoz$chrom_pos_allele[RM_homoz$chrom_pos_allele 
                                                   %in% AAA_homoz_alt$chrom_pos_allele]
RM_common_genotype <- RM_homoz[RM_homoz$chrom_pos_allele 
                                   %in% common_genotype, ]

# number of common alt_alleles
nrow(RM_common_genotype)

# number of alt_alleles only in RM
nrow(RM_homoz) - nrow(RM_common_genotype)

# number of alt_alleles only in AAA
nrow(AAA_homoz_alt) - nrow(RM_common_genotype)

  
### get allele frequencies of RM and BY in all strains

## filter for common positions in RM and all_strains

# combine chromosome and pos in a new column
all_strains$chrom_pos <- paste(all_strains$chromosome, all_strains$pos)

# filter for common positions in all strains
all_strains_common_pos <- all_strains[all_strains$chrom_pos 
                                      %in% RM_common_genotype$chrom_pos, ]

## calculate allele frequencies

# add total number of chromosomes
RM_common_genotype$total_number <- all_strains_common_pos$n_chr

# add RM allele counts from all_strains
alt_allele_columns <- grep(pattern = "alt_allele",
                         colnames(all_strains_common_pos),
                         value = T) # define alt_allele_x columns in all_strains
total_allele_count <- NULL # create vector
for (i in 1:nrow(RM_common_genotype)) { # define length of for loop
  genotype_i <- RM_common_genotype[i,"genotype"] # define RM allele at position i
  alt_alleles_i <- unlist(all_strains_common_pos[i,alt_allele_columns]) # define all alt_alleles at position i
  total_allele_count_i <- grep(pattern = paste0("^",genotype_i,":"), 
                               x = alt_alleles_i, 
                               value = T) # get RM allele with count in all alt_alleles at position i
  total_allele_count_i <- gsub(pattern = ".*:",
                               replacement = "",
                               x = total_allele_count_i) # remove RM allele to only keep allele count
  total_allele_count_i <- as.numeric(total_allele_count_i) # convert RM allele count to numeric
  total_allele_count[i] <- total_allele_count_i # write RM allele count into vector
}

RM_common_genotype$RM_allele_count <- total_allele_count # create new column with RM allele counts

# add BY allele counts from all_strains
RM_common_genotype$BY_allele_count <- all_strains_common_pos$ref_allele # create new column with BY allele counts extracted from ref_allele
RM_common_genotype$BY_allele_count <- gsub(pattern = ".*:",
                                          replacement = "", 
                                          x = RM_common_genotype$BY_allele_count) # remove BY allele to only keep allele count
RM_common_genotype$BY_allele_count <- as.numeric(RM_common_genotype$BY_allele_count) # convert BY allele count to numeric

# add new columns with calculated frequencies
RM_common_genotype$RM_freq <- RM_common_genotype$RM_allele_count/RM_common_genotype$total_number # RM allele frequencies
RM_common_genotype$BY_freq <- RM_common_genotype$BY_allele_count/RM_common_genotype$total_number # BY allele frequencies


#### save data ################################################################

## generate result tables

# allele frequencies
result_table_RM <- RM_common_genotype[, c("chromosome", "pos", "ref_allele", 
                                         "genotype", "total_number", 
                                         "RM_allele_count", "BY_allele_count", 
                                         "RM_freq", "BY_freq")]

write_xlsx(x = result_table_RM, path = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/allele_frequencies/allele_frequencies.xlsx") # save result table as Excel sheet

# overview of different allele calls
chrom_pos_all <- c(RM_homoz$chrom_pos, AAA_homoz_alt$chrom_pos) # combine positions from RM and AAA
chrom_pos_all <- unique(chrom_pos_all) # only keep each position once
chrom_pos_all <-  mixedsort(chrom_pos_all) # sort positions

AAA_allele <- rep(NA, length(chrom_pos_all)) # create AAA_allele column
RM_allele <- rep(NA, length(chrom_pos_all)) # create RM_allele column
ref_allele <- rep(NA, length(chrom_pos_all)) # create ref_allele column

allele_overview <- data.frame(chrom_pos_all, ref_allele, AAA_allele, RM_allele)

ref_AAA <- match(allele_overview$chrom_pos_all, AAA_homoz$chrom_pos) # filter for matches of AAA and overview positions
ref_RM <- match(allele_overview$chrom_pos_all, RM_homoz$chrom_pos) # filter for matches of RM and overview positions

allele_overview$AAA_allele <- AAA_homoz$genotype[ref_AAA] # fill out AAA_alleles
allele_overview$RM_allele <- RM_homoz$genotype[ref_RM] # fill out RM_alleles

allele_overview$ref_allele <- ifelse(!is.na(ref_AAA), 
                                     AAA_homoz$ref_allele[ref_AAA], 
                                     allele_overview$ref_allele) # fill out AAA ref_alleles

allele_overview$ref_allele <- ifelse(!is.na(ref_RM), 
                                     RM_homoz$ref_allele[ref_RM], 
                                     allele_overview$ref_allele) # fill out RM ref_alleles

nrow(allele_overview) # total number of positions
sum(is.na(allele_overview$AAA_allele)) # missing positions for AAA
sum(is.na(allele_overview$RM_allele)) # missing positions for RM
sum(allele_overview$AAA_allele != 
      allele_overview$RM_allele, na.rm = T) # different alleles at same position

write_xlsx(x = allele_overview, path = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/allele_frequencies/allele_overview.xlsx") # save result table as Excel sheet

## generate plots

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/allele_frequencies/Hist_RM_frequencies.png", 
    width = 800, 
    height = 600) # create file
par(cex=2)
hist(x = result_table_RM$RM_freq, 
     xlab = "Frequency", 
     ylab = "Number of Alleles", 
     main = "Frequencies of RM Alleles",
     col = "azure2") # histogram for RM frequencies
dev.off() # save and close file

png(filename = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/allele_frequencies/Hist_BY_frequencies.png", 
    width = 800, 
    height = 600) # create file
par(cex=2)
hist(x = result_table_RM$BY_freq,
     xlab = "Frequency",
     ylab = "Number of Alleles",
     main = "Frequencies of BY Alleles",
     col = "azure3") # histogram for BY frequencies
dev.off() # save and close file


