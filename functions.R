## function convert "chrI" into "chromosome1"

# mapping roman numbers to arabic numbers
roman_to_num <- 1:16
names(roman_to_num) <- as.roman(roman_to_num)

# convert chromosome
convert_chromosome <- function(chr) {
  # remove "chr" and get arabic number
  roman_value <- sub("chr", "", chr)  # extract roman number
  arabic_value <- roman_to_num[roman_value]  # get arabic number
  
  # if roman number found, substitute "chrI" with "chromosome1"
  if (!is.na(arabic_value)) {
    return(paste0("chromosome", arabic_value))
  } else {
    return(chr)  # if no match found, do not change
  }
}  

 
## function that detects genes and codons for every SNP position

detect_codons <- function(gff, SNPs) {
  
  ## find genes of SNPs
  
  SNP_genes <- list() # create gene list
  
  for (i in 1:nrow(SNPs)) {
    chromosome_i <- SNPs[i, "chromosome"] # define chromosome at position i
    pos_i <- SNPs[i, "pos"] # define SNP position at position i
    
    match_i <- which(gff$chromosome == chromosome_i & # chromosome must be the same
                       gff$start <= pos_i &
                       gff$end >= pos_i) # position must be within start and end position of gene
    
    if (length(match_i) > 0) {
      SNP_genes[[i]] <- gff$gene[match_i]
    } else {
      SNP_genes[[i]] <-  NA # if a match was found, paste corresponding gene into list
    }
  }
  
  SNPs$genes <- SNP_genes # create new column in SNPs with gene list
  SNPs <-  SNPs %>% unnest(genes) # create separate row for each gene
  SNPs <- as.data.frame(SNPs) # save SNPs as a data frame

  ## detect codons of SNPs
  
  SNP_codon <-  NULL # create codon vector
  SNP_pos <- NULL # create position vector
  
  for (i in 1:nrow(SNPs)) {
    genes_i <- SNPs[i, "genes"] # gene at position i
    pos_i <- SNPs[i, "pos"] # SNP position at position i
    match_i <-  which(genes_i == gff$gene &
                        gff$start <= pos_i &
                        gff$end >= pos_i) # row of exon of SNP position in gff file
    
    previous_i <- which(genes_i == gff$gene &
                          gff$start < gff[match_i, "start"]) # detect previous exons
    following_i <-  which(genes_i == gff$gene &
                            gff$start > gff[match_i, "start"]) # detect following exons
    
    # length of previous exons
    previous_length <-  NULL
    for (j in 1:length(previous_i)) {
      previous_length[j] <- gff[previous_i[j], "end"] - (gff[previous_i[j], "start"] + gff[previous_i[j], "frame"])
    }
    previous_length <- sum(previous_length, na.rm = T) 
    
    # length of following exons
    following_length <-  NULL
    for (j in 1:length(following_i)) {
      following_length[j] <- (gff[following_i[j], "end"] - gff[following_i[j], "frame"]) - gff[following_i[j], "start"]
    }
    following_length <- sum(following_length, na.rm = T) 
    
    if (is.na(genes_i)) {
      SNP_codon[i] <-  NA # if no gene was detected write NA into codon vector
    } else {
      SNP_codon[i] <- if (gff[match_i, "strand"] == "+") {
        1 + ((pos_i - (gff[match_i, "start"] + gff[match_i, "frame"]) + previous_length) / 3) # codon calculation for forward strands
      } else {
        1 + (((gff[match_i, "end"] - gff[match_i, "frame"]) - pos_i + following_length) / 3) # codon calculation for reverse strands
      }
    }
    
    if (is.na(genes_i)) {
      SNP_pos[i] <- NA # if no gene was detected write NA into SNP position vector
    } else {
      SNP_pos[i] <- if (gff[match_i, "strand"] == "+") {
        1 + pos_i - (gff[match_i, "start"] + gff[match_i, "frame"]) + previous_length # position calculation for forward strands
      } else {
        1 + (gff[match_i, "end"] - gff[match_i, "frame"]) - pos_i + following_length # position calculation for reverse strands
      }
    }
  }
  
  SNPs$codon <- SNP_codon # add codon vector to SNP table
  SNPs$codon <- floor(SNPs$codon) # round codon numbers to correct value
  
  SNPs$codon_pos <- (SNP_codon-SNPs$codon)*3+1 # add codon position
  SNPs$codon_pos <- round(x = SNPs$codon_pos, digits = 0)
  
  SNPs$pos_gene <- SNP_pos # add SNP position in gene to SNP table
    
return(SNPs)  
}


## function that detects codon triplets out of SNP positions

triplets <- function(SNPs, genes) {
  
  triplet <- NULL
  
  for (i in 1:nrow(SNPs)) {
    genes_i <- SNPs[i, "genes"] # gene at position i
    pos_gene_i <- SNPs[i, "pos_gene"] # SNP gene position at position i
    codon_pos_i <- SNPs[i, "codon_pos"] # codon position at position i
    match_i <- which(genes_i == names(genes)) # find gene position in gene dataset
    
    if (is.na(genes_i)) {
      triplet[i] <- NA # if no gene has been detected, put NA into vector
    } else if (codon_pos_i == 1) { # else put correct codon into vector
      triplet[i] <- paste(genes[[match_i]][c(pos_gene_i, pos_gene_i + 1, pos_gene_i + 2)], collapse = "")
    } else if (codon_pos_i == 2) {
      triplet[i] <- paste(genes[[match_i]][c(pos_gene_i - 1, pos_gene_i, pos_gene_i + 1)], collapse = "")
    } else {
      triplet[i] <- paste(genes[[match_i]][c(pos_gene_i - 2, pos_gene_i - 1, pos_gene_i)], collapse = "")
    }
  }
    
  SNPs$triplet <- triplet # add triplet vector to SNP dataset

  return(SNPs)
}
  

## function that translates triplets into amino acids

amino_acids <- function(SNPs) {

  AA <- NULL

  for (i in 1:nrow(SNPs)) {
    triplet_i <- SNPs[i, "triplet"] # triplet at position i
    if (is.na(triplet_i)) {
      AA[i] <- NA # if no triplet has been detected, put NA into vector
    } else {
      triplet_i <- unlist(strsplit(triplet_i, split = "")) # else transform triplet string into vector
      AA[i] <- translate(triplet_i) # put translated AA into AA vector
    }
  }

  SNPs$amino_acid <- AA # add AA vector to SNP dataset
  
  return(SNPs)
}


## function that converts BY into RM triplets

RM_triplets <- function(SNPs){

  RM_triplet <- NULL

  for (i in 1:nrow(SNPs)) {
    codon_pos_i <- SNPs[i, "codon_pos"] # codon position at position i
    BY_triplet_i <- SNPs[i, "BY_triplets"] # BY triplet at position i
    BY_allele_i <- SNPs[i, "ref_allele"] # BY allele at position i
    RM_allele_i <- SNPs[i, "genotype"] # RM allele at position i
  
    if (is.na(BY_triplet_i)){
      RM_triplet[i] <- NA # if no BY triplet has been detected, put NA into vector
    } else {
      BY_triplet_i <- unlist(strsplit(BY_triplet_i, split = "")) # else transform BY triplet string into vector
      if (BY_triplet_i[codon_pos_i] == BY_allele_i) { # if forward strand
        BY_triplet_i[codon_pos_i] <- RM_allele_i # replace correct codon position with RM allele
      } else {
        BY_triplet_i[codon_pos_i] <- comp(RM_allele_i) # if reverse strand, translate to complementary nucleotide first
      }
      RM_triplet[i] <- paste(BY_triplet_i, collapse = "") # transform RM triplet vector back to string
    }
  }

  SNPs$triplet <- RM_triplet # add RM triplet vector to SNP dataset
  
  return(SNPs)

}

## function that creates RM and BY specific LiP tables

LiP_tables <- function(LiPPep, ProteotypicPep){

# create empty data frames
LiP_proteotypic_RM <- data.frame(matrix(ncol = ncol(LiPPep), nrow = 0))
LiP_proteotypic_BY <- data.frame(matrix(ncol = ncol(LiPPep), nrow = 0))

for(i in 1:nrow(ProteotypicPep)) {
  peptide_i <- ProteotypicPep[i, "Peptide"]
  strain_i <- ProteotypicPep[i, "Strain"]
  LiP_row_i <- which(peptide_i == LiPPep$Peptide)

  if(strain_i == "RM") {
    LiP_proteotypic_RM[i,] <- LiPPep[LiP_row_i,]
  } else {
    LiP_proteotypic_BY[i,] <- LiPPep[LiP_row_i,]
  }
}

# delete rows with no entries
LiP_proteotypic_RM <- LiP_proteotypic_RM[!apply(is.na(LiP_proteotypic_RM), 1, all), ]
LiP_proteotypic_BY <- LiP_proteotypic_BY[!apply(is.na(LiP_proteotypic_BY), 1, all), ]

# add column names
colnames(LiP_proteotypic_RM) <- colnames(LiPPep)
colnames(LiP_proteotypic_BY) <- colnames(LiPPep)

return(list(
  RM = LiP_proteotypic_RM,
  BY = LiP_proteotypic_BY
))
}

## function that creates RM and BY specific TrP tables

TrP_tables <- function(TrPPep, ProteotypicPep){

# create empty data frames
TrP_proteotypic_RM <- data.frame(matrix(ncol = ncol(TrPPep), nrow = 0))
TrP_proteotypic_BY <- data.frame(matrix(ncol = ncol(TrPPep), nrow = 0))

for(i in 1:nrow(ProteotypicPep)) {
  peptide_i <- ProteotypicPep[i, "Peptide"]
  strain_i <- ProteotypicPep[i, "Strain"]
  TrP_row_i <- which(peptide_i == TrPPep$Peptide)
  
  if(strain_i == "RM") {
    TrP_proteotypic_RM[i,] <- TrPPep[TrP_row_i,]
  } else {
    TrP_proteotypic_BY[i,] <- TrPPep[TrP_row_i,]
  }
}

# delete rows with no entries
TrP_proteotypic_RM <- TrP_proteotypic_RM[!apply(is.na(TrP_proteotypic_RM), 1, all), ]
TrP_proteotypic_BY <- TrP_proteotypic_BY[!apply(is.na(TrP_proteotypic_BY), 1, all), ]

# add column names
colnames(TrP_proteotypic_RM) <- colnames(TrPPep)
colnames(TrP_proteotypic_BY) <- colnames(TrPPep)

return(list(
  RM = TrP_proteotypic_RM,
  BY = TrP_proteotypic_BY
))
}

## function that detects polymorphic AS positions between two peptides

polymorphic_AS <- function(peptide_table){
  
  AS_pos <- list()
  
  for(i in 1:nrow(peptide_table)){
    peptide_i <- peptide_table[i, "Peptide"]
    peptide_rows_i <- which(peptide_table$PeptidePosition == peptide_table[i,"PeptidePosition"])
    polymorph_peptides_i <- peptide_table[peptide_rows_i, "Peptide"]
    split_peptides_i <- strsplit(polymorph_peptides_i, split = "")
    AS_pos_i <- (which(split_peptides_i[[1]] != split_peptides_i[[2]])) - 1
    AS_pos[[i]] <- AS_pos_i
  }
  
  peptide_table$AS_pos <- AS_pos
  
  return(peptide_table)
}

## function that converts vcf notations for up to one alternative allele to a df
get_allele_counts <- function(vcf_string){
  out <- gsub(x = vcf_string,pattern = ":.*",replacement = "")
  out <- strsplit(x = out,split = "/",fixed = T)
  out <- do.call("rbind",out)
  colnames(out) <- c("ref","alt")
  return(out)
}
