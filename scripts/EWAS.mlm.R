## Mixed-Effect Model ####

# R-4.1
############
ARGs <- commandArgs(TRUE)

DNAm_file <- ARGs[1]

output_filename <- ARGs[2]

pheno_file <- ARGs[3]

chip_trait <- as.character(ARGs[4]) # hasTET2

cpg_list <- ARGs[5] # "common_cpgs.batch01_batch02.sep2026.rds"

#################
# Load Libraries  
library(data.table)
library(dplyr)
library(tidyr)
library(tidyverse)

# Load Phenotypes and covariates
# comb.pheno.batch01_n_batch02.covars_all.N1160.Sept2026.rds
comb.pheno.batch01_n_batch02.covars_all <- read_rds(pheno_file)

# Subset for pheno file by CHIP trait
pheno_tmp <- comb.pheno.batch01_n_batch02.covars_all %>% 
  filter(hasCHIPvaf02==0 | get(chip_trait)==1 ) 

rm(comb.pheno.batch01_n_batch02.covars_all)

## Load DNAm ######
# DNAm Beta values 
# "qcd_dnam_beta.comb_batch01_batch02.N1160.Sept2026.rds"
qcd_dnam <- read_rds(DNAm_file)

gc()
## keep common cpgs
common_cpgs <- read_rds(cpg_list)

print(str(common_cpgs$cpg))
# keep common cpgs
qcd_dnam <- qcd_dnam [row.names(qcd_dnam) %in% common_cpgs$cpg, ] 

# Keep common samples between phenotype file and DNAm file
samples_2_keep <- names(qcd_dnam) %in% pheno_tmp$Batch_Sampleid

print(table(samples_2_keep))

qcd_beta <- qcd_dnam[, samples_2_keep]

# names(qcd_beta)
# row.names(qcd_beta)

print(table(names(qcd_beta) %in% pheno_tmp$Batch_Sampleid))
gc()
# # Covert DT to DF
# qcd_beta <- setDF(qcd_beta)

# # Add cpg column
# .rowNamesDF(qcd_beta, make.names=F) <- qcd_dnam$cpg
# rownames(qcd_dnam)
# str(qcd_dnam)


## Align phenotype/covariate rows to the column order of beta_combined --
## cpg.assoc() matches beta.val columns to indep/covariates by POSITION, not
## by name, so this step is critical.
pheno <- pheno_tmp[match(colnames(qcd_beta), 
                         pheno_tmp$Batch_Sampleid), ]

stopifnot(identical(as.character(pheno$Batch_Sampleid), colnames(qcd_beta)))

CHIP_sanity_check = as.data.frame(matrix(NA, nrow=length(names(qcd_beta)), ncol=1))

for(i in 1:nrow(pheno)) { 
  
  CHIP_sanity_check$V1[i] <-  names(qcd_beta)[i] == pheno$Batch_Sampleid[i]
}

print(table(CHIP_sanity_check$V1))
############ table should show only TRUE values
# clean unnecessary files
rm(qcd_dnam) 
gc()
############################# Run Association ###########################
library(CpGassoc)
# filtered for CHIP gene will only keep cases and controls
# DNAm ~ CHIP_Gene + Age_Meth + Age_Meth2 + Gender + Batch + 5_cell_types
ewas_res <- cpg.assoc(qcd_beta, pheno$hasCHIPvaf02, ~pheno$Age + pheno$Age_squared + 
                        pheno$reported_sex + 
                        pheno$ethnicity_2_vs_others +
                        pheno$race_8_vs_others +
                        pheno$CAD_bl + pheno$CAD_fu +
                        pheno$Batch_CHIP_call + 
                        pheno$PlateBatch +
                        pheno$CD4T + pheno$CD8T + 
                        pheno$NK + pheno$Neutro + 
                        pheno$Mono, 
                      chip.id=pheno$Biobank_Subject_ID, 
                      random=TRUE, large.data = TRUE)


# Save CHIP ewas results
# Sept2026.rds
saveRDS(ewas_res, file = output_filename)

############################################

