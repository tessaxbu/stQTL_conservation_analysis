#### define parameters ########################################################

setwd("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/")

#### load libraries ##########################################################

library(readxl)

#### load data ################################################################

## import files

SNP <- as.data.frame(read_excel("/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/SNP_genes/BY_RM_gene_annot.xlsx"))

# old file: LiP_Analyzed <- readRDS("/cellfile/cellnet/LiPQTL/Data/RMBYcross/LiPAnalyzeR4QTL/Data/LiPAnalyzeR_annotPepProt_spectroLiP_spectroTrP_combined29012025.rds")
LiP_Analyzed_cleaned <- readRDS("/cellfile/PROJECTS/stQTL/qtl_preprocessing_Lara/Output/LiPAnalyzeR4QTLmapping_new_prot/LiPAnalyzeR_LiPPepFT_12032026.rds")
LiP_Analyzed_cleaned <- LiP_Analyzed_cleaned$modelCoeff
LiP_Analyzed <- readRDS("/cellfile/PROJECTS/stQTL/qtlmapping_Erik/Output/LiPAnalyzeR4QTLmapping/LiPAnalyzeR_annotPepProt_27012026.rds")
LiP_Analyzed <- LiP_Analyzed[LiP_Analyzed$Peptide %in% rownames(LiP_Analyzed_cleaned),]

# old file: peptide_annot <- readRDS("/cellfile/cellnet/LiPQTL/Data/RMBYcross/LiPAnalyzeR4QTL/Data/LiPAnalyzeR_annotPepProt_spectroLiP_spectroTrP_combined29012025.rds")
peptide_annot <- LiP_Analyzed

# old file: localQTL <- readRDS("/cellfile/cellnet/LiPQTL/Data/RMBYcross/QTL_mapping/Data/investigations/local_qtl_ft.rds")
localQTL_df <- read.delim("/cellfile/PROJECTS/stQTL/qtlmapping_Jan/Output/stQTL_analysis/stQTL.tsv")
localQTL_pep <- localQTL_df[localQTL_df$peptide_type == "FT" & localQTL_df$local == TRUE, "peptide"]
localQTL_names <- peptide_annot[, "Peptide"]
localQTL <- localQTL_names %in% localQTL_pep
names(localQTL) <- localQTL_names

## convert files

# protein column
peptide_annot$Protein <- gsub(x = peptide_annot$Protein, 
                              pattern = ">", 
                              replacement = "") # remove >

for (i in 1:nrow(peptide_annot)) {
  protein_i <- unlist(strsplit(x = peptide_annot[i, "Protein"], 
                               split = ";")) # convert protein string in row i into vector
  protein_i <- gsub(x = protein_i, 
                    pattern = "_.*", 
                    replacement = "") # remove RM and BY indices
  protein_i <- unique(x = protein_i) # only keep one entry per protein
  if (length(protein_i) == 1) {
    peptide_annot[i, "Protein"] <- protein_i # if only one protein is left, put protein into protein column
  } else {
    peptide_annot[i, "Protein"] <- NA # if more than one protein is left, put NA into protein column
  }
}

#### data analysis ############################################################

# only retain peptides with local QTL mapping
peptide_annot_filtered <- peptide_annot[peptide_annot$quantID %in% names(localQTL), ]

# remove unused columns
peptide_annot_filtered$quantID <- NULL
peptide_annot_filtered$AllProtein <- NULL

# adapt localQTL peptide order to peptide annotation order
localQTL <- localQTL[rownames(peptide_annot_filtered)]

# add local QTL information to peptide annotation
peptide_annot_filtered$localQTL <- localQTL

# create table only with proteins with local QTL
localQTL_proteins <- data.frame(peptide_annot_filtered$Protein, 
                                peptide_annot_filtered$localQTL)
names(localQTL_proteins) <- c("Protein", "localQTL")
localQTL_proteins <- localQTL_proteins[localQTL_proteins$localQTL == T,] # just keep proteins with local QTL
localQTL_proteins <- unique(localQTL_proteins) # just keep one entry per protein

# create vector with all proteins
all_proteins <- peptide_annot_filtered$Protein
all_proteins <- unique(all_proteins) # just keep one entry per protein
all_proteins <- na.omit(all_proteins)

# create logical vector with proteins and local QTL information
localQTL_proteins_logical <- NULL

for (i in 1:length(all_proteins)){
  protein_i <- all_proteins[i]
  if (protein_i %in% localQTL_proteins$Protein){
    localQTL_proteins_logical[i] <- T
  } else {
    localQTL_proteins_logical[i] <- F
  }
  names(localQTL_proteins_logical)[i] <- protein_i
}

# add new SNP column with distance of RM and BY frequencies
SNP$freq_distance <- abs(SNP$RM_freq - SNP$BY_freq)

# only keep SNP rows with detected genes
SNP <- SNP[!is.na(SNP$genes), ]

# add QTL information to SNP table
local_QTL <- NULL

for (i in 1:nrow(SNP)){
  gene_i <- SNP[i, "genes"]
  if (gene_i %in% names(localQTL_proteins_logical)){
    local_QTL[i] <- localQTL_proteins_logical[gene_i]
  } else {
    local_QTL[i] <- NA
  }
}

SNP$local_QTL <- local_QTL

#### save data ################################################################

# save frequency table as RDS
saveRDS(object = SNP, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation/allele_frequencies.RDS")

# save local QTL vector as RDS
saveRDS(object = localQTL_proteins_logical, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation/localQTL_proteins.RDS")

# save peptide annotation table as RDS
saveRDS(object = peptide_annot_filtered, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation/peptide_annotation.RDS")

# save updated localQTL vector
saveRDS(object = localQTL, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation/localQTL_updated.RDS")

# save LiP Analyzer table
saveRDS(object = LiP_Analyzed, file = "/cellfile/PROJECTS/stQTL/conservation_analysis_Tessa/Output/QTL_conservation/LiP_Analyzed.RDS")
