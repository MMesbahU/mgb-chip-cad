
##
setwd("/Volumes/mesbah/projects/CHIP_CAD/")

## R Pcakes 
library(data.table)
library(dplyr)
library(tidyr)
library(tidyverse)

#### Linkers all samples ####
linker_master <- fread("CHIP/GNE_CHIP/results/final_list/combined_chip/CHIP_CAD_CHIP_metadata_from_dropbox/Working folder/All CHIP calls with EMPI.csv")

# this file has old dnam annotation
linker_old <- fread("CHIP/GNE_CHIP/Sara-Mesbah LGTDL CHIP/Linkers/20260511_CHIP_CAD_final_id_linker.mmu_edit20260612.tsv")
linker_old.dnam_b01 <- linker_old %>% filter(dnam_id!="pending" & dnam_id!="")
table(linker_old.dnam_b01$Batch, linker_old.dnam_b01$Group)
linker_old.dnam_pending <- linker_old %>% filter(dnam_id=="pending" & dnam_id!="")


## CHIP call #### 
ch_all <- fread("CHIP/GNE_CHIP/results/final_list/combined_chip/N5932_wes.chip_call.qcd.20260724.tsv")

table(table(ch_all$Biobank_Subject_ID))
# 1    2 
# 5358  287
# consent withdrawn
withdrawn <- c("10004963","10008553","10018571","10086176","10088159")
# "N=53K"  "N=53K"  "N=53K"  "N=5871"
table(ch_all$Biobank_Subject_ID %in% withdrawn)
# FALSE  TRUE 
# 5928     4 
# Removed 4 samples
ch_all <- ch_all %>% filter( !(Biobank_Subject_ID %in% withdrawn) )


# Sex data
sex_info <- fread("CHIP/GNE_CHIP/Sara-Mesbah LGTDL CHIP/Sex_all_N59688_participants.gsa_data.20260819.csv")
# removed  5 observations 
sex_info <- sex_info[, c(1,5)] %>% filter (!(collaborator_participant_id %in% withdrawn) & !duplicated(collaborator_participant_id))

table(ch_all$Biobank_Subject_ID %in% sex_info$collaborator_participant_id)
# 5928

ch_all <- merge(ch_all, sex_info,
                by.x = "Biobank_Subject_ID",
                by.y = "collaborator_participant_id"); rm(sex_info)

## DNAm at Baseline ####
batch01_sample <- fread("DNAm/normalized_data/normalized_final_reports/sample_id.bl_DNAm.txt", header = F)
str(batch01_sample)

names(batch01_sample) <- c("Biobank_Subject_ID", "File_name")
table(batch01_sample$File_name)

batch01_sample$PlateBatch <- ifelse(batch01_sample$File_name=="38443237387-0_P1_FinalReport_norm.txt.gz","Batch01 Plate01", 
                                    ifelse(batch01_sample$File_name=="38443237387-0_P2_FinalReport_norm.txt.gz","Batch01 Plate02", 
                                           ifelse(batch01_sample$File_name=="38443237387-0_FinalReport_P4_norm.txt.gz", "Batch01 Plate04", "Batch01 Plate_03_05")))

table(batch01_sample$PlateBatch, exclude = NULL)


# # linker file
# linker_sample <- fread("Sara_Mesbah_LGTDL_CHIP/All_WES_Dates_and_CAD_Status.20260421_2pm.csv", header = T)
# 
# table(bl_sample$Biobank_id %in% linker_sample$subject_id)
# # TRUE 
# # 398
# table(linker_sample$subject_id %in% bl_sample$Biobank_id)
# # 404
# table(linker_sample$Batch[linker_sample$subject_id %in% bl_sample$Biobank_id] )
# 
# # N=476  N=53K N=5871 
# # 6    389      9 
# table(linker_sample$Group[linker_sample$subject_id %in% bl_sample$Biobank_id] )
# # Longitudinal Single timepoint 
# # 12              392

# table(linker_sample$subject_id[linker_sample$subject_id %in% bl_sample$Biobank_id & linker_sample$Group=="Longitudinal"] )
# 10003785 10006211 10009087 10011251 10024692 
# 2        2        2        2        2 
# 10045753 
# 2

# plate1 <- fread("DNAm/normalized_data/GenomeStudio_projects_and_final_report_no_normal20231121033440/38443237387-0_Plate1_Samplesheet_corrected.csv", header = T, skip = 11)
# plate2 <- fread("DNAm/normalized_data/GenomeStudio_projects_and_final_report_no_normal20231121033440/38443237387-0_Plate2_Samplesheet.csv", header = T, skip = 11)
# plate3_5 <- fread("DNAm/normalized_data/GenomeStudio_projects_and_final_report_no_normal20231121033440/38443237387-0_Plate3&5_Samplesheet.csv", header = T, skip = 11)
# plate4 <- fread("DNAm/normalized_data/GenomeStudio_projects_and_final_report_no_normal20231121033440/38443237387-0_Plate4_Samplesheet.csv", header = T, skip = 11)

## exclusion
table(batch01_sample$Biobank_Subject_ID %in% withdrawn)
# FALSE  TRUE 
# 396     2 
batch01_sample$Biobank_Subject_ID[(batch01_sample$Biobank_Subject_ID %in% withdrawn)]
# [1] 10008553 10004963
# remove 2 samples
batch01_sample <- batch01_sample %>% filter(!(Biobank_Subject_ID %in% withdrawn))
batch01_sample$Biobank_Subject_ID <- as.character(batch01_sample$Biobank_Subject_ID)

  # CHIP data
pheno.batch01 <- merge(batch01_sample[,c(1,3)], 
                       ch_all[ch_all$Batch!="N=476",], 
                       by="Biobank_Subject_ID") 

table(duplicated(pheno.batch01$Biobank_Subject_ID))
# False
pheno.batch01$sample_id=NULL
# cell proportions by EpiDISH
## robust partial correlations (RPC)
## RPC method: can handle NA
# centDHSbloodDMC.m: This DNAm reference matrix for blood 
# will estimate fractions for 7 immune cell types 
# (B-cells, NK-cells, CD4T and CD8T-cells,
# Monocytes, Neutrophils and Eosinophils).
# cellprop.batch01 <- fread("DNAm/normalized_data/normalized_final_reports/BL_DNAm.7immune_cell_types_proportions.EpiDISH_RobustPartialCorrelations.Aug2026.csv")
cellprop.batch01 <- fread("https://www.dropbox.com/scl/fi/np4vzk7ycowwj5k2mx342/Batch01_DNAm.7immune_cell_types_proportions.EpiDISH_RobustPartialCorrelations.Aug2026.csv?rlkey=gizd6uzzjifljk3cqhiuvbv5w&st=yxetsrhc&raw=1", header = T)

cellprop.batch01$Biobank_Subject_ID <- as.character(cellprop.batch01$sample_id)
names(cellprop.batch01)
# [1] "B"         "NK"        "CD4T"      "CD8T"      "Mono"     
# [6] "Neutro"    "Eosino"    "sample_id"
summary(cellprop.batch01)

pheno.batch01 <- merge(pheno.batch01, 
                       cellprop.batch01[,c(9,1:7)], 
                       by="Biobank_Subject_ID")


## Summary tables of CHIP data in Batch 01
table(pheno.batch01$hasCHIPvaf02, exclude = NULL)
# 199 with CHIP
table(pheno.batch01$hasTET2, exclude = NULL)
# 0   1 
# 292 104
table(pheno.batch01$hasDNMT3A, exclude = NULL)
# 354  42 
table(pheno.batch01$hasTET2, pheno.batch01$hasDNMT3A)
pheno.batch01 %>% summarize(hasTET2 = sum(hasTET2),)

table(pheno.batch01$reported_sex, exclude = NULL)
# Female   Male 
# 93    303

### Baseline DNAm ####
#### Sample linker file with CAD ####
# I just uploaded the new version of metadata, and it's in /9Analyses Working Folder/Yuan Tian Working Folder/metadata/CHIPCADDataCollectio_DATA_2026-07-24_1704_corrected.csv . I only kept the 869 patients in n5932 linker file. I also created a few new columns from the linker file as shown in the screenshot. (
cad_gne <- fread("https://www.dropbox.com/scl/fi/ethqylkg50ckjtjj47wrl/CHIPCADDataCollectio_DATA_2026-07-24_1704_corrected.csv?rlkey=le26so68c6991efhb1jfvlx2s&st=v33m1387&raw=1")
table(cad_gne$linker_cad_bl, 
      exclude = NULL)
table( cad_gne$linker_cad_fu, 
      exclude = NULL)

table(cad_gne$linker_cad_bl, 
      cad_gne$linker_cad_fu, 
      exclude = NULL)

table(cad_gne$study_id %in% withdrawn)
# 3 to exclude

table(cad_gne$study_id%in%ch_all$Biobank_Subject_ID)
# FALSE  TRUE 
# 32   837
## Kreso samples needed to be matched with "AK" vs "CC-"

table(cad_gne$linker_cad_bl[cad_gne$study_id%in% pheno.batch01$Biobank_Subject_ID])
# 0   1 
# 202 194

table(cad_gne$ethnicity[cad_gne$study_id%in% pheno.batch01$Biobank_Subject_ID])
# 0   1   2   3 
# 45   8 331   5 

## Pheno with covariates
pheno.batch01.covars <- merge(pheno.batch01, 
                       cad_gne[, c(2,4:20)], 
                       by.x="Biobank_Subject_ID", 
                       by.y="study_id")

# Batch01
# saveRDS(pheno.batch01.covars, file = "DNAm/Batch01_DNAm.CHIP_n_covars.Aug2026.rds")
# fwrite(pheno.batch01.covars, file = "DNAm/Batch01_DNAm.CHIP_n_covars.Aug2026.csv", 
#        row.names = F, col.names = T, quote = T, sep=",", na=NA)

pheno.batch01.covars <- fread("https://www.dropbox.com/scl/fi/d0rez68q1tovmqbb63sio/Batch01_DNAm.CHIP_n_covars.Aug2026.csv?rlkey=vgri2lqkiib6lt8eyr4j3g617&st=dtokapz6&raw=1", header = T)
# add 2 columns
pheno.batch01.covars$sample_id <- as.character(pheno.batch01.covars$Biobank_Subject_ID)
pheno.batch01.covars$Biobank_Subject_ID <- as.character(pheno.batch01.covars$Biobank_Subject_ID)

pheno.batch01.covars$Batch_lab <- "BL"

# saveRDS(pheno.batch01.covars, file = "DNAm/Batch01_DNAm.CHIP_n_covars.Sept2026.rds")
# fwrite(pheno.batch01.covars, file = "DNAm/Batch01_DNAm.CHIP_n_covars.Sept2026.csv",
#        row.names = F, col.names = T, quote = T, sep=",", na=NA)
table(pheno.batch01.covars$hasTET2, pheno.batch01.covars$linker_cad_bl)
# 0   1
# 0 148 144
# 1  54  50
table(pheno.batch01.covars$sex, exclude = NULL)
# 0   1 
# 303  93

# cell_prop12 <- fread("https://www.dropbox.com/scl/fi/n1a31m2wknc2y89gzjjjt/Batch01_DNAm.12immune_cell_types_proportions.EpiDISH_RobustPartialCorrelations.Aug2026.csv?rlkey=s1e870q63be0uzpkcsra81isr&st=7d4yas91&raw=1", header=T)
# 
# pheno.batch01.covars.cell12 <- merge(pheno.batch01.covars, 
#                                      cell_prop12, 
#                                      by.x="Biobank_Subject_ID", 
#                                      by.y="sample_id")
# 
# boxplot(pheno.batch01.covars.cell12$CD4Tnv ~ pheno.batch01.covars.cell12$linker_cad_bl)
# boxplot(pheno.batch01.covars.cell12$CD4Tmem ~ pheno.batch01.covars.cell12$linker_cad_bl)
# boxplot(pheno.batch01.covars.cell12$CD8Tmem ~ pheno.batch01.covars.cell12$linker_cad_bl)
# boxplot(pheno.batch01.covars.cell12$CD8Tnv ~ pheno.batch01.covars.cell12$linker_cad_bl)
# boxplot(pheno.batch01.covars.cell12$Treg ~ pheno.batch01.covars.cell12$linker_cad_bl)
# boxplot(pheno.batch01.covars.cell12$Mono.y ~ pheno.batch01.covars.cell12$linker_cad_bl)
# boxplot(pheno.batch01.covars.cell12$Neu ~ pheno.batch01.covars.cell12$linker_cad_bl)
# 
# summary(pheno.batch01.covars.cell12 %>% 
#           glm(hasTET2 ~ linker_cad_bl + Age + reported_sex + 
#                 race + CD4Tnv + CD4Tmem + CD8Tnv + 
#                 CD8Tmem + Bmem + Bnv + Neu + 
#                 Treg + Mono.y + 
#                 Batch_CHIP_call + 
#                 PlateBatch, data = ., family = "binomial"))
# 
###### Batch 02 ############
setwd("/Volumes/mesbah/projects/CHIP_CAD/")

## R Pcakes 
library(data.table)
library(dplyr)
library(tidyr)
library(tidyverse)

##
setwd("/Volumes/mesbah/projects/CHIP_CAD/DNAm/1381-MOLP_Honigberg5_EPIC_06262025/")
data_dir   <- "."
out_dir    <- "."
batch_files <- list.files(pattern = "samplesheet.csv")
# "P-149715_1381-MOLP_Plate01_A262961796_samplesheet.csv"

batch02_sample <- bind_rows(lapply(batch_files, function(f) {
  
  d <- fread(f, skip = 11, header = TRUE)
  
  d$Sample_Name <- as.character(d$Sample_Name)
  
  d$PlateBatch <- paste0("Batch02 ",sub(".*(Plate[0-9]+).*", "\\1", f) )
  
  d
}))


##
setwd("/Volumes/mesbah/projects/CHIP_CAD/")

cellprop.batch02 <- fread("DNAm/1381-MOLP_Honigberg5_EPIC_06262025/Batch02_DNAm.7immune_cell_types_proportions.EpiDISH_RobustPartialCorrelations.Aug2026.csv")

cellprop.batch02$Batch_lab <- ifelse(
  grepl("^CC-[0-9]+", cellprop.batch02$sample_id),
  "Kreso",
  ifelse(
    grepl("^CC[0-9]+", cellprop.batch02$sample_id),
    "FU",
    "BL"
  )
)

table(cellprop.batch02$Batch_lab)
# BL    FU Kreso 
# 453   285    30
cellprop.batch02$Biobank_Subject_ID <- ifelse(
  grepl("^CC-", cellprop.batch02$sample_id),
  sub("^CC-", "AK", cellprop.batch02$sample_id),
  sub("^CC", "", cellprop.batch02$sample_id)
)

table(table(cellprop.batch02$Biobank_Subject_ID[cellprop.batch02$Batch_lab=="BL"]))
# 453
table(cellprop.batch02$Biobank_Subject_ID[cellprop.batch02$Batch_lab=="BL"] %in% ch_all$Biobank_Subject_ID)
# FALSE  TRUE 
# 1   452 
# exclude 10086176
cellprop.batch02 <- merge(cellprop.batch02, 
                          batch02_sample[,c(1,20)], 
                          by.x="sample_id", 
                          by.y="Sample_Name")



## All ID matches with linker_master file
# table(cellprop.batch02$Biobank_Subject_ID %in% linker_master$Subject.ID)
# # TRUE 
# # 768
# table(cellprop.batch02$Biobank_Subject_ID %in% linker_old$subject_id)
# # TRUE 
# # 768
# table(linker_old$Notes[(linker_old$subject_id %in% cellprop.batch02$Biobank_Subject_ID[cellprop.batch02$Batch_lab=="FU"] )])
# # 
# Baseline sample Follow-up sample 
# 291              287 
names(cellprop.batch02)
# [1] "sample_id"          "B"                  "NK"                
# [4] "CD4T"               "CD8T"               "Mono"              
# [7] "Neutro"             "Eosino"             "Batch_lab"         
# [10] "Biobank_Subject_ID" "PlateBatch" 
summary(cellprop.batch02)

##
# fwrite(cellprop.batch02, file = "DNAm/1381-MOLP_Honigberg5_EPIC_06262025/Batch02_cell_proportions_n_batch.Aug2026.csv",
#         row.names = F, col.names = T, quote = T, sep=",", na=NA)


# consent withdrawn
withdrawn <- c("10004963","10008553","10018571","10086176","10088159")

table(cellprop.batch02$Biobank_Subject_ID %in% withdrawn)
cellprop.batch02$Biobank_Subject_ID[cellprop.batch02$Biobank_Subject_ID %in% withdrawn]
# "10086176"
# exclude "10086176"

cellprop.batch02 <- cellprop.batch02 %>% filter(!(Biobank_Subject_ID %in% withdrawn))
# n=767 [768 - 1]
##

## CHIP call #### 
# ch_all <- fread("CHIP/GNE_CHIP/results/final_list/combined_chip/N5932_wes.chip_call.qcd.20260724.tsv")
# ch_all <- fread("https://www.dropbox.com/scl/fi/cvmsvq1uhbyym3d4rxu38/N5932_wes.chip_call.qcd.20260724.tsv?rlkey=sergycqj49wi3dfdrgszwx2np&st=prux93so&raw=1", header=T)
# updated
# ch_all <- fread("/Volumes/mesbah/projects/CHIP_CAD/CHIP/GNE_CHIP/results/final_list/combined_chip/N5944_wes.chip_call.qcd.20260902.tsv")
ch_all <- fread("https://www.dropbox.com/scl/fi/8196m1zi3dssqo642zzvn/N5944_wes.chip_call.qcd.20260902.tsv?rlkey=bjibqpmhs4cr4lkvacg7rnyeb&st=v1tz5in9&raw=1", header=T)
# ch_long <- fread("https://www.dropbox.com/scl/fi/fff8iax7yi2yenrypxkvk/Longitudinal_N287.chip_call.qcd.20260721.tsv?rlkey=206pys2kk2vooc04xclt6yukp&st=xkkb1jfb&raw=1", header=T)
# ch_n476 <- fread("https://www.dropbox.com/scl/fi/mceazay1160345hzp5dyu/N476.chip_call.qcd.20260612.tsv?rlkey=t7d19rqojmkdnikqt1669z9jr&st=34l0vwso&raw=1", header = T)
table(table(ch_all$Biobank_Subject_ID))
# 1    2 
# 5370  287
# consent withdrawn
# withdrawn <- c("10004963","10008553","10018571","10086176","10088159")
# "N=53K"  "N=53K"  "N=53K"  "N=5871"
table(ch_all$Biobank_Subject_ID %in% withdrawn)
# FALSE  TRUE 
# 5940     4 
# Removed 4 samples
ch_all <- ch_all %>% filter( !(Biobank_Subject_ID %in% withdrawn) )


# Sex data
sex_info <- fread("/Volumes/mesbah/projects/CHIP_CAD/CHIP/GNE_CHIP/Sara-Mesbah LGTDL CHIP/Sex_all_N59688_participants.gsa_data.20260819.csv")
# removed  5 observations 
sex_info <- sex_info[, c(1,5)] %>% filter (!(collaborator_participant_id %in% withdrawn) & !duplicated(collaborator_participant_id))

table(ch_all$Biobank_Subject_ID %in% sex_info$collaborator_participant_id)
# 5940
# Reported Sex
ch_all <- merge(ch_all, sex_info,
                by.x = "Biobank_Subject_ID",
                by.y = "collaborator_participant_id"); rm(sex_info)

# missing_batch02_samples <- subset(cellprop.batch02[,c(10,1)], !(cellprop.batch02$Biobank_Subject_ID %in% ch_all$Biobank_Subject_ID))
#  [1] "10188035" "10188080" "10188673" "10189135" "10189189" "10189386"
# [7] "10189687" "10190256" "10190438" "10190803" "10190964" "10191296"
# [13] "AK1015" 
# 13 samples w/o linker
# fwrite(missing_batch02_samples, "DNAm/1381-MOLP_Honigberg5_EPIC_06262025/missing_linkers_in_batch02.1381_MOLP_Honigberg5_EPIC_06262025.csv", row.names = F, col.names = T, sep=",")


# Linkers

# linker_wes.v2 <- fread("https://www.dropbox.com/scl/fi/w5cddtwn2ozixoqe6hu2a/updated_wes_n5944_linker.tsv?rlkey=z5xhr802wq6nai1o57h9g7mta&st=guzkhlce&raw=1")
#### Sample linker file with CAD ####
# I just uploaded the new version of metadata, and it's in /9Analyses Working Folder/Yuan Tian Working Folder/metadata/CHIPCADDataCollectio_DATA_2026-07-24_1704_corrected.csv . I only kept the 869 patients in n5932 linker file. I also created a few new columns from the linker file as shown in the screenshot. (
# cad_gne.old <- fread("https://www.dropbox.com/scl/fi/ethqylkg50ckjtjj47wrl/CHIPCADDataCollectio_DATA_2026-07-24_1704_corrected.csv?rlkey=le26so68c6991efhb1jfvlx2s&st=v33m1387&raw=1")
cad_gne <- fread("https://www.dropbox.com/scl/fi/ilqvv5o8agbsofp56xv5l/CHIPCADDataCollectio_DATA_2026-07-24_1704_corrected_updated_20260902.csv?rlkey=nwm70403br0ufgjncju392llo&st=4wn1bikp&raw=1")
table(cad_gne$source, exclude = NULL)
# Baseline Batch 1         Cath lab         CHIP-CAD 
# 394              157              292 
# Kreso             MOLP 
# 29                9 
table(cad_gne$linker_cad_bl, 
      exclude = NULL)
# 0   1 
# 458 423
table(cad_gne$linker_cad_fu, 
       exclude = NULL)
# 0    1 <NA> 
#   173  114  594
table(cad_gne$linker_cad_bl, 
      cad_gne$linker_cad_fu, 
      exclude = NULL)
# 0   1 <NA>
#   0 173  23  262
# 1   0  91  332
table(cad_gne$study_id %in% withdrawn)
# 3 to exclude
cad_gne <- cad_gne %>% filter(!(study_id %in% withdrawn))




table(cellprop.batch02$Batch_lab=="Kreso" & cellprop.batch02$Biobank_Subject_ID %in% ch_all$Biobank_Subject_ID)
# 29
table(cellprop.batch02$Batch_lab=="BL" & cellprop.batch02$Biobank_Subject_ID %in% ch_all$Biobank_Subject_ID)
# 452
table(cellprop.batch02$Batch_lab=="FU" & cellprop.batch02$Biobank_Subject_ID %in% ch_all$Biobank_Subject_ID)
# 285
table(ch_all$Batch_CHIP_call[ch_all$Biobank_Subject_ID %in% cellprop.batch02$Biobank_Subject_ID[cellprop.batch02$Batch_lab=="Kreso"]])
# N476 29
table(ch_all$Batch_CHIP_call[ch_all$Biobank_Subject_ID %in% cellprop.batch02$Biobank_Subject_ID[cellprop.batch02$Batch_lab=="FU"]])

table(ch_all$Batch_CHIP_call[ch_all$Biobank_Subject_ID %in% cellprop.batch02$Biobank_Subject_ID[cellprop.batch02$Batch_lab=="BL"]])



# CHIP data
# FU N=283
# 2 w/o WES
pheno.batch02.fu <- merge(ch_all[ch_all$Batch_CHIP_call=="N476", c(1,3:25)], 
                          cellprop.batch02[cellprop.batch02$Batch_lab=="FU",c(10,11,1:9)], 
                          by="Biobank_Subject_ID")

pheno.batch02.fu_covars <- merge(pheno.batch02.fu, 
                          cad_gne[, c(2,4:20)], 
                          by.x="Biobank_Subject_ID", 
                          by.y="study_id")
# n=29
# 1 w/o WES
pheno.batch02.kreso <- merge(ch_all[ch_all$Batch_CHIP_call=="N476", c(1,3:25)], 
                             cellprop.batch02[cellprop.batch02$Batch_lab=="Kreso",c(10,11,1:9)], 
                             by="Biobank_Subject_ID")

pheno.batch02.kreso_covars <- merge(pheno.batch02.kreso, 
                                 cad_gne[, c(2,4:20)], 
                                 by.x="sample_id", 
                                 by.y="study_id")


## Baseline or ST samples
table(cellprop.batch02$Biobank_Subject_ID[cellprop.batch02$Batch_lab!="FU"] %in% cad_gne$study_id)
# FALSE  TRUE 
# 30   452
table(cad_gne$source, cad_gne$linker_timepoint)
# 1   2
# Baseline Batch 1 392   0
# Cath lab         157   0
# CHIP-CAD           5 287
# Kreso             29   0
# MOLP               8   0
table(cad_gne$source, cad_gne$timepoint)
# 1   2
# Baseline Batch 1 392   0
# Cath lab         157   0
# CHIP-CAD           5 287
# Kreso             29   0
# MOLP               8   0
cellprop.batch02.bl_or_st <- merge(cellprop.batch02[cellprop.batch02$Batch_lab!="FU",c(10,11,1:9)], 
                              cad_gne[, c(2,4:20)], 
                              by.x="Biobank_Subject_ID", 
                              by.y="study_id")
table(cellprop.batch02.bl_or_st$source, 
      cellprop.batch02.bl_or_st$timepoint)
table(cellprop.batch02.bl_or_st$source)

# Cath lab CHIP-CAD     MOLP 
# 157      287        8 
(table(ch_all$Batch_CHIP_call[ch_all$Biobank_Subject_ID %in% cellprop.batch02.bl_or_st$Biobank_Subject_ID[cellprop.batch02.bl_or_st$source=="CHIP-CAD"]]))
# N=476  N=53K N=5871 
# 283    229     58
(table(ch_all$Batch[ch_all$Biobank_Subject_ID %in% cellprop.batch02.bl_or_st$Biobank_Subject_ID[cellprop.batch02.bl_or_st$source!="CHIP-CAD"]]))
# N=476 N=53K 
# 157     8 
table(table(ch_all$Biobank_Subject_ID[ch_all$Biobank_Subject_ID %in% cellprop.batch02.bl_or_st$Biobank_Subject_ID[cellprop.batch02.bl_or_st$source!="CHIP-CAD"]]))
# 1 
# 165
pheno.batch02.st <- merge(ch_all[, c(1,3:25)], 
                          cellprop.batch02.bl_or_st[cellprop.batch02.bl_or_st$source!="CHIP-CAD", ], 
                             by="Biobank_Subject_ID")

table(table(ch_all$Biobank_Subject_ID[ch_all$Batch_CHIP_call!="N476" & 
                                        ch_all$Biobank_Subject_ID %in% cellprop.batch02.bl_or_st$Biobank_Subject_ID[cellprop.batch02.bl_or_st$source=="CHIP-CAD"]]))
# 1 
# 287 
pheno.batch02.BL <-  merge(ch_all[ch_all$Batch_CHIP_call!="N476", c(1,3:25)], 
                           cellprop.batch02.bl_or_st[cellprop.batch02.bl_or_st$source=="CHIP-CAD", ], 
                           by="Biobank_Subject_ID")

table(pheno.batch02.BL$Batch)
table(pheno.batch02.BL$Batch_lab)



## Batch02 Pheno with covariates
pheno.batch02.covars_all <- bind_rows(pheno.batch02.fu_covars, 
                                      pheno.batch02.kreso_covars, 
                                      pheno.batch02.BL, 
                                      pheno.batch02.st)

names(pheno.batch02.covars_all)

table(table(pheno.batch02.covars_all$Biobank_Subject_ID))
# 1   2 
# 204 280

# Batch02
##
setwd("/Volumes/mesbah/projects/CHIP_CAD/")
# saveRDS(pheno.batch02.covars_all, file = "DNAm/Batch02_DNAm.CHIP_n_covars.Sept2026.rds")
# fwrite(pheno.batch02.covars_all, file = "DNAm/Batch02_DNAm.CHIP_n_covars.Sept2026.csv",
#        row.names = F, col.names = T, quote = T, sep=",", na=NA)

##### Combine Batch01 and Batch02 ####
comb.pheno.batch01_n_02.covars_all <- bind_rows(pheno.batch02.covars_all, 
                                                pheno.batch01.covars_all)

nrow(comb.pheno.batch01_n_02.covars_all)
# 1160
table(table(comb.pheno.batch01_n_02.covars_all$Biobank_Subject_ID))
# 1   2   3 
# 594 274   6

# saveRDS(comb.pheno.batch01_n_02.covars_all, file = "DNAm/Batch01_n_Batch02_DNAm.CHIP_n_covars.N1160.Sept2026.rds")
# fwrite(comb.pheno.batch01_n_02.covars_all, file = "DNAm/Batch01_n_Batch02_DNAm.CHIP_n_covars.N1160.Sept2026.csv",
#        row.names = F, col.names = T, quote = T, sep=",", na=NA)

###################


## Covariates files ####
library(data.table)
library(dplyr)
library(tidyr)
library(tidyverse)
pheno.batch01_n_02.covars_all <- fread("https://www.dropbox.com/scl/fi/0efu5o56rvef8byrf35e9/Batch01_n_Batch02_DNAm.CHIP_n_covars.N1160.Sept2026.csv?rlkey=l4ucngzalrvocd5hdp9bullm6&st=6kd4c0xg&raw=1")
pheno.batch01.covars_all <- fread("https://www.dropbox.com/scl/fi/5kigj769urln3zv73zivu/Batch01_DNAm.CHIP_n_covars.Sept2026.csv?rlkey=upa17ury2ha36mwrpp044yxxf&st=85d6wv77&raw=1")
pheno.batch02.covars_all <- fread("https://www.dropbox.com/scl/fi/5juubqtgwtuyjrpq0sxmx/Batch02_DNAm.CHIP_n_covars.Sept2026.csv?rlkey=e128p6j2hzhyrzfu1j7pcxj5p&st=wudfezbi&raw=1")

# Batch01
# pheno.batch01.covars_all <- fread("Batch01_DNAm.CHIP_n_covars.Sept2026.csv", header = T)
pheno.batch01.covars_all$Biobank_Subject_ID <- as.character(pheno.batch01.covars_all$Biobank_Subject_ID)
pheno.batch01.covars_all$sample_id <- as.character(pheno.batch01.covars_all$sample_id)
pheno.batch01.covars_all$Batch_Sampleid <- paste0("Batch01_", pheno.batch01.covars_all$sample_id)


# Batch02
#pheno.batch02.covars_all <- fread("Batch02_DNAm.CHIP_n_covars.Sept2026.csv", header = T)
pheno.batch02.covars_all$Biobank_Subject_ID <- as.character(pheno.batch02.covars_all$Biobank_Subject_ID)
pheno.batch02.covars_all$sample_id <- as.character(pheno.batch02.covars_all$sample_id)
pheno.batch02.covars_all$Batch_Sampleid <- paste0("Batch02_", pheno.batch02.covars_all$sample_id)

##### Combine Batch01 and Batch02 ####
comb.pheno.batch01_n_02.covars_all <- bind_rows(pheno.batch01.covars_all, 
                                                pheno.batch02.covars_all)

str(comb.pheno.batch01_n_02.covars_all)

comb.pheno.batch01_n_02.covars_all$reported_sex <- as.factor(comb.pheno.batch01_n_02.covars_all$reported_sex)
comb.pheno.batch01_n_02.covars_all$Batch_CHIP_call <- as.factor(comb.pheno.batch01_n_02.covars_all$Batch_CHIP_call)
comb.pheno.batch01_n_02.covars_all$PlateBatch <- as.factor(comb.pheno.batch01_n_02.covars_all$PlateBatch)

comb.pheno.batch01_n_02.covars_all$ethnicity_2_vs_others <- as.factor(ifelse(comb.pheno.batch01_n_02.covars_all$ethnicity==2,1,0))
table(comb.pheno.batch01_n_02.covars_all$ethnicity_2_vs_others)
comb.pheno.batch01_n_02.covars_all$race_8_vs_others <- as.factor(ifelse(comb.pheno.batch01_n_02.covars_all$race==8,1,0))
table(comb.pheno.batch01_n_02.covars_all$race_8_vs_others)

comb.pheno.batch01_n_02.covars_all$Age_squared <- comb.pheno.batch01_n_02.covars_all$Age^2

comb.pheno.batch01_n_02.covars_all$CAD_bl <- factor(ifelse(comb.pheno.batch01_n_02.covars_all$linker_cad_bl==0,"NoCAD", "CAD"), levels = c("NoCAD", "CAD"))
table(comb.pheno.batch01_n_02.covars_all$CAD_bl)

comb.pheno.batch01_n_02.covars_all$CAD_fu <- factor(ifelse( comb.pheno.batch01_n_02.covars_all$linker_cad_fu==0 & !is.na(comb.pheno.batch01_n_02.covars_all$linker_cad_fu),"NoCAD", ifelse(comb.pheno.batch01_n_02.covars_all$linker_cad_fu==1 & !is.na(comb.pheno.batch01_n_02.covars_all$linker_cad_fu),"CAD", "notKnown") ), levels = c("NoCAD", "CAD", "notKnown"))
table(comb.pheno.batch01_n_02.covars_all$CAD_fu)

str(comb.pheno.batch01_n_02.covars_all)
setwd("/Volumes/mesbah/projects/CHIP_CAD/")
# saveRDS(comb.pheno.batch01_n_02.covars_all, file = "DNAm/comb.pheno.batch01_n_batch02.covars_all.N1160.Sept2026.rds")

comb.pheno.batch01_n_02.covars_all <- read_rds("DNAm/comb.pheno.batch01_n_batch02.covars_all.N1160.Sept2026.rds")
str(comb.pheno.batch01_n_02.covars_all)


# 4 CHIP group

table(table(nochip_no_cad$Biobank_Subject_ID))
# 1   2 
# 47 63
table(nochip_no_cad$source)

## Single Timepoint 
table(table(comb.pheno.batch01_n_02.covars_all$Biobank_Subject_ID[comb.pheno.batch01_n_02.covars_all$source!="CHIP-CAD"], exclude = NULL))
# 1 
# 584 
table(table(comb.pheno.batch01_n_02.covars_all$Biobank_Subject_ID[comb.pheno.batch01_n_02.covars_all$source!="CHIP-CAD" & comb.pheno.batch01_n_02.covars_all$CAD_bl=="CAD"], exclude = NULL))
# 1 
# 329

(table(comb.pheno.batch01_n_02.covars_all$CAD_bl[comb.pheno.batch01_n_02.covars_all$source!="CHIP-CAD"], exclude = NULL))
# NoCAD   CAD 
# 255   329
table(comb.pheno.batch01_n_02.covars_all[comb.pheno.batch01_n_02.covars_all$source!="CHIP-CAD", c("CAD_bl", "hasCHIPvaf02")], exclude = NULL)
#         hasCHIPvaf02
# CAD_bl    0   1
#   NoCAD 146 109
#   CAD   190 139
# NoCHIP_NoCAD 146 vs CHIP_CAD 139

# ST group: NoCHIP_NoCAD vs CHIP_CAD
ST.nCHIPnCAD_yCHIPyCAD <- comb.pheno.batch01_n_02.covars_all %>% 
  filter( (source!="CHIP-CAD" & hasCHIPvaf02==0 & linker_cad_bl==0) | 
            (source!="CHIP-CAD" & hasCHIPvaf02==1 & linker_cad_bl==1) ) 

table(ST.nCHIPnCAD_yCHIPyCAD[, c("CAD_bl", "hasCHIPvaf02")], exclude = NULL)
# hasCHIPvaf02
# CAD_bl    0   1
# NoCAD 146   0
# CAD     0 139
# comb.pheno.batch01_n_batch02.covars_all.N1160.Sept2026.rds

## Save phenotype and covariate file
# saveRDS(ST.nCHIPnCAD_yCHIPyCAD, file = "DNAm/pheno_covars_ST.noCHIPnoCAD_vs_CHIPCAD.rds")

ST.nCHIPnCAD_yCHIPyCAD <- readRDS("DNAm/pheno_covars_ST.noCHIPnoCAD_vs_CHIPCAD.rds")

table(ST.nCHIPnCAD_yCHIPyCAD[, c("CAD_bl", "hasTET2")], exclude = NULL)
# hasTET2
# CAD_bl    0   1
# NoCAD 146   0
# CAD    76  63

table(ST.nCHIPnCAD_yCHIPyCAD$CAD_bl[ST.nCHIPnCAD_yCHIPyCAD$hasCHIPvaf02==0 | ST.nCHIPnCAD_yCHIPyCAD$hasTET2==1], exclude = NULL)


table(comb.pheno.batch01_n_02.covars_all[comb.pheno.batch01_n_02.covars_all$source!="CHIP-CAD", c("CAD_bl", "hasTET2")], exclude = NULL)
# hasTET2
# CAD_bl    0   1
# NoCAD 197  58
# CAD   266  63
# NoCHIP_NoCAD 146 vs CHIP_CAD 139
# NoCHIP_NoCAD 146 vs TET2_CAD 63
# NoCHIP_NoCAD 146 vs DNMT3A_CAD 33
# NoCHIP_NoCAD 146 vs CHIPvaf10_CAD 66
# NoCHIP_NoCAD 146 vs ASXL1_CAD 17
# hasSRSF2_or_SF3B1_or_U2AF1_or_ZRSR2 11
# hasPPM1D_or_TP53 14
# hasOtherCHIP 22


summary(ST.nCHIPnCAD_yCHIPyCAD %>% 
          filter(hasCHIPvaf02==0 | hasTET2==1) %>%
          glm(hasCHIPvaf02 ~ Age + Age_squared + reported_sex + race_8_vs_others + ethnicity_2_vs_others + CD4T + CD8T + Neutro + NK + Mono + PlateBatch + Batch_CHIP_call, data = ., family = "binomial"))

summary(ST.nCHIPnCAD_yCHIPyCAD %>% 
          filter(hasCHIPvaf02==0 | hasCHIPvaf02==1) %>%
          glm(hasCHIPvaf02 ~ Age + Age_squared + reported_sex + race_8_vs_others + ethnicity_2_vs_others + CD4T + CD8T + Neutro + NK + Mono + PlateBatch + Batch_CHIP_call, data = ., family = "binomial"))

summary(ST.nCHIPnCAD_yCHIPyCAD %>% 
          filter(hasCHIPvaf02==0 | hasDNMT3A==1) %>%
          glm(hasCHIPvaf02 ~ Age + Age_squared + reported_sex + race_8_vs_others + ethnicity_2_vs_others + CD4T + CD8T + Neutro + NK + Mono + PlateBatch + Batch_CHIP_call, data = ., family = "binomial"))

summary(ST.nCHIPnCAD_yCHIPyCAD %>% 
          filter(hasCHIPvaf02==0 | hasASXL1==1) %>%
          glm(hasCHIPvaf02 ~ Age + Age_squared + reported_sex + race_8_vs_others + ethnicity_2_vs_others + CD4T + CD8T + Neutro + NK + Mono + PlateBatch + Batch_CHIP_call, data = ., family = "binomial"))


summary(ST.nCHIPnCAD_yCHIPyCAD %>% 
          filter(hasCHIPvaf02==0 | hasCHIPvaf10==1) %>%
          glm(hasCHIPvaf02 ~ Age + Age_squared + 
                reported_sex + race_8_vs_others + 
                ethnicity_2_vs_others + CD4T + CD8T + 
                Neutro + NK + Mono + PlateBatch + 
                Batch_CHIP_call, data = ., family = "binomial"))


ewas_res <- cpg.assoc(qcd_beta, pheno$hasCHIPvaf02, ~pheno$Age + 
                        pheno$Age_squared + 
                        pheno$reported_sex + 
                        pheno$ethnicity_2_vs_others +
                        pheno$race_8_vs_others +
                        pheno$CAD_bl + pheno$CAD_fu +
                        pheno$Batch_CHIP_call + 
                        pheno$PlateBatch +
                        pheno$CD4T + pheno$CD8T + 
                        pheno$NK + pheno$Neutro + 
                        pheno$Mono, 
                      random=FALSE, large.data = TRUE)


# longitudinal samples
table(table(comb.pheno.batch01_n_02.covars_all$Biobank_Subject_ID[comb.pheno.batch01_n_02.covars_all$source=="CHIP-CAD"], exclude = NULL))
# 1   2   3 
# 10 274   6 

################ EWAS ##########
### BL ####
setwd("/Volumes/mesbah/projects/CHIP_CAD/")
# DNAm Beta values 
bl.annot <- read_rds("DNAm/normalized_data/normalized_final_reports/probe_annotation.BL_Aug2026.rds")

bl.beta_combined <- fread(file = "DNAm/normalized_data/normalized_final_reports/beta_combined.BL_Aug2026.tsv.gz", header = T)

# Keep common samples
samples_2_keep_b01 <- names(bl.beta_combined) %in% pheno.batch01.covars_all$sample_id
tabe(samples_2_keep_b01)

dnam_b01 <- bl.beta_combined[, ..samples_2_keep_b01]
names(dnam_b01)
row.names(dnam_b01)
# Covert DT to DF
dnam_b01 <- setDF(dnam_b01)
# Add cpg column
.rowNamesDF(dnam_b01, make.names=F) <- bl.beta_combined$cpg
rownames(dnam_b01)

## Align phenotype/covariate rows to the column order of beta_combined --
## cpg.assoc() matches beta.val columns to indep/covariates by POSITION, not
## by name, so this step is critical.
pheno <- pheno.batch01.covars_all[match(colnames(dnam_b01), pheno.batch01.covars_all$sample_id), ]
stopifnot(identical(as.character(pheno$sample_id), colnames(dnam_b01)))

CHIP_sanity_check = as.data.frame(matrix(NA, nrow=length(names(dnam_b01)), ncol=1))

for(i in 1:nrow(pheno)) { 
  CHIP_sanity_check$V1[i] <-  (names(dnam_b01)[i] == pheno$sample_id[i])
}
table(CHIP_sanity_check$V1)

############# EWAS ###########
library(CpGassoc)
############################# Run Association ###########################
# 1. EWAS1: CHIP as numeric 0/1 by Ancestry separetely
# DNAm ~ CHIP_Gene + Age_Meth + Age_Meth2 + Gender + Batch + 5_cell_types
result <- cpg.assoc(CHIP_ordered_methylation_dat, CHIP$haschip, ~CHIP$agemeth + CHIP$agemeth_sqr + CHIP$Gender + CHIP$Batch_factor + CHIP$CD8T + CHIP$CD4T + CHIP$NK + CHIP$Bcell + CHIP$Mono, chip.id=CHIP$NWD_ID, random=TRUE, large.data = TRUE)

#########


# 7 Immune Cell Proportions 
bl.7cells <- read_rds("normalized_data/normalized_final_reports/BL_DNAm.7immune_cell_types_proportions.EpiDISH_RobustPartialCorrelations.Aug2026.rds")
boxplot(bl.7cells[,c(1:7)])

# Neutrophil to Lymphocyte Ratio (NLR):
bl.7cells$Lymphocyte_Bcel_CD4_CD8_NK <- rowSums(bl.7cells[,c("CD4T","CD8T", "NK", "B")])
bl.7cells$NLR <- bl.7cells$Neutro/bl.7cells$Lymphocyte_Bcel_CD4_CD8_NK
boxplot(bl.7cells[,c("CD4T","CD8T", "NK", "B", "Mono", "Neutro", "NLR")])

###### Cell proportion Test
boxplot(age_no_na[,c("CD4T","CD8T", "NK", "Bcell", "Mono", "Gran")])
t.test(age_no_na[age_no_na$CHIP_status==1,c("CD4T","CD8T", "NK", "Bcell", "Mono", "Gran")], age_no_na[age_no_na$CHIP_status==0,c("CD4T","CD8T", "NK", "Bcell", "Mono", "Gran")])
# NLR = prop of granulocyte/proportion of lymphocyte
age_no_na$Lymphocyte_Bcel_CD4_CD8_NK <- rowSums(age_no_na[,c("CD4T","CD8T", "NK", "Bcell")])
age_no_na$NLR <- age_no_na$Gran/age_no_na$Lymphocyte_Bcel_CD4_CD8_NK
# plot
boxplot(age_no_na$NLR ~ age_no_na$CHIP_status)
boxplot(age_no_na$NLR ~ age_no_na$VAF_status)
boxplot(age_no_na$NLR[age_no_na$DNMT3A==1], age_no_na$NLR[age_no_na$TET2==1])

t.test(age_no_na$NLR[age_no_na$CHIP_status==1], age_no_na$NLR[age_no_na$CHIP_status==0])
wilcox.test(age_no_na$NLR[age_no_na$CHIP_status==1], age_no_na$NLR[age_no_na$CHIP_status==0], alternative = "two.sided")

# 
summary(lm(NLR ~ CHIP_status, data = age_no_na))
summary(lm(NLR ~ CHIP_status + agemeth, data = age_no_na))
# Mixed model
# library(nlme)
library(lme4)
library(jtools)
Mod1 <- glmer(NLR ~ 1 + Gender + Race + CHIP_status + agemeth + (1 |NWD_ID), data = age_no_na, REML = FALSE, verbose = TRUE)
summary(Mod1)
summ(Mod1)

