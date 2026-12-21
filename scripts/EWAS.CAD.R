## Fixed-Effect Model ####
# Load Libraries  
library(data.table)
library(dplyr)
library(tidyr)
library(tidyverse)

# R-4.1
############
ARGs <- commandArgs(TRUE)

DNAm_file <- ARGs[1]

output_filename <- ARGs[2]

pheno_file <- ARGs[3]

trait <- as.character(ARGs[4]) # hasTET2

commonCpG_List <- ARGs[5] # common_cpgs.batch01_batch02.sep2026.rds

covars <- strsplit(as.character(ARGs[6]), ",")[[1]] ## "Age,Age_squared,hasCHIPvaf02,reported_sex,ethnicity_2_vs_others,race_8_vs_others,Batch_CHIP_call,PlateBatch,CD4T,CD8T,NK,Neutro,Mono"

#################
# Load Libraries  
# library(data.table)
# library(dplyr)
# library(tidyr)
# library(tidyverse)

# Load Phenotypes and covariates
# comb.pheno.batch01_n_batch02.covars_all.N1160.Sept2026.rds
comb.pheno.batch01_n_batch02.covars_all <- read_rds(pheno_file)

# Subset for pheno file by CHIP trait
pheno_tmp <- comb.pheno.batch01_n_batch02.covars_all %>% filter(!is.na(.data[[trait]]))
  # filter(!is.na( get(trait) ) ) 

rm(comb.pheno.batch01_n_batch02.covars_all)

## Load DNAm ######
# DNAm Beta values 
# "qcd_dnam_beta.comb_batch01_batch02.N1160.Sept2026.rds"
qcd_dnam <- read_rds(DNAm_file)

gc()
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

print(table(pheno$hasCHIPvaf02, pheno$CAD_fu, exclude=NULL))

print(trait)

print(table(pheno[[trait]], exclude=NULL))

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
# DNAm ~ CHIP_Gene + Age + Age2 + Gender + Batch + 5_cell_types
ewas_formula <- as.formula(
  paste("~", paste(paste0("pheno$", covars), collapse = " + ")))

##
ewas_res <- cpg.assoc(
	qcd_beta,
	pheno[[trait]],
	ewas_formula,
        random = FALSE, large.data = TRUE)

# ewas_res <- cpg.assoc(qcd_beta, pheno$get(trait), 
#			~pheno$Age + pheno$Age_squared + 
#			pheno$hasCHIPvaf02 +
#                        pheno$reported_sex + 
#                        pheno$ethnicity_2_vs_others +
#                        pheno$race_8_vs_others +
#                        pheno$Batch_CHIP_call + 
#                        pheno$PlateBatch +
#                        pheno$CD4T + pheno$CD8T + 
#                        pheno$NK + pheno$Neutro + 
#                        pheno$Mono, 
#                      	random=FALSE, large.data = TRUE)
#
## no sample ids: it take longer: chip.id=pheno$Biobank_Subject_ID,
# Save CHIP ewas results
# Sept2026.rds
saveRDS(ewas_res, file = output_filename)

############################################

