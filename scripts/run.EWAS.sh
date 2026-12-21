#!/bin/bash


## Nov 18, 2026
# MLM EWAS:
# while read traits; do qsub -R y -l h_rt=200:00:00 -l h_vmem=60G -wd /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/EWAS/tmpdir -N mlm.${traits}.multi_ewas /medpop/esp2/mesbah/tools/mgb-chip-cad/scripts/run.EWAS.sh /medpop/esp2/mesbah/tools/mgb-chip-cad/scripts/EWAS.mlm.R /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/qcd_dnam_beta.comb_batch01_batch02.N1160.Sept2026.rds /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/EWAS/result/${traits}.multi_ethnicity.mlm_EWAS.Nov2026.rds /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/comb.pheno.batch01_n_batch02.covars_all.N1160.Sept2026.rds ${traits} /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/common_cpgs.batch01_batch02.sep2026.rds; done < <(echo -e "hasTET2\nhasDNMT3A\nhasCHIPvaf02\nhasCHIPvaf10\nhasASXL1")

####

#### Interaction Analysis: single-timepoint samples
# no sampleid adjustment
# while read traits; do qsub -R y -l h_rt=10:00:00 -l h_vmem=60G -wd /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/EWAS/tmpdir -N noSampIDs.CHIPxCAD.ST.${traits}.multi_ewas /medpop/esp2/mesbah/tools/mgb-chip-cad/scripts/run.EWAS.sh /medpop/esp2/mesbah/tools/mgb-chip-cad/scripts/EWAS.CHIPxCAD.R /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/qcd_dnam_beta.comb_batch01_batch02.N1160.Sept2026.rds /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/EWAS/result/noSampIDs.CHIPxCAD_ST.${traits}.multi_EWAS.10Sept2026.rds /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/pheno_covars_ST.CHIPxCAD.interactions.Sept2026.rds ${traits} /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/common_cpgs.batch01_batch02.sep2026.rds; done < <(echo -e "hasTET2\nhasDNMT3A\nhasCHIPvaf02\nhasCHIPvaf10\nhasASXL1")

#didnot finish: while read traits; do qsub -R y -l h_rt=10:00:00 -l h_vmem=60G -wd /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/EWAS/tmpdir -N CHIPxCAD.ST.${traits}.multi_ewas /medpop/esp2/mesbah/tools/mgb-chip-cad/scripts/run.EWAS.sh /medpop/esp2/mesbah/tools/mgb-chip-cad/scripts/EWAS.CHIPxCAD.R /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/qcd_dnam_beta.comb_batch01_batch02.N1160.Sept2026.rds /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/EWAS/result/CHIPxCAD_ST.${traits}.multi_EWAS.10Sept2026.rds /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/pheno_covars_ST.CHIPxCAD.interactions.Sept2026.rds ${traits}; done < <(echo -e "hasTET2\nhasDNMT3A\nhasCHIPvaf02\nhasCHIPvaf10\nhasASXL1")

### Mixed-Effect EWAS ###
## while read traits; do qsub -R y -l h_rt=200:00:00 -l h_vmem=60G -wd /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/EWAS/tmpdir -N ${traits}.multi_ewas /medpop/esp2/mesbah/tools/mgb-chip-cad/scripts/run.EWAS.sh /medpop/esp2/mesbah/tools/mgb-chip-cad/scripts/EWAS.mlm.R /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/qcd_dnam_beta.comb_batch01_batch02.N1160.Sept2026.rds /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/EWAS/result/${traits}.multi_ethinicty_EWAS.09Sept2026.rds /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/comb.pheno.batch01_n_batch02.covars_all.N1160.Sept2026.rds ${traits} /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/common_cpgs.batch01_batch02.sep2026.rds; done < <(echo -e "hasTET2\nhasDNMT3A\nhasCHIPvaf02\nhasCHIPvaf10\nhasASXL1\nhasSRSF2_or_SF3B1_or_U2AF1_or_ZRSR2\nhasPPM1D_or_TP53")


## Fixed-Effect EWAS ####
# while read traits; do qsub -R y -l h_rt=40:00:00 -l h_vmem=60G -wd /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/EWAS/tmpdir -N ST_noCHIPCAD_vs_CHIPCAD.${traits}.multi_ewas /medpop/esp2/mesbah/tools/mgb-chip-cad/scripts/run.EWAS.sh /medpop/esp2/mesbah/tools/mgb-chip-cad/scripts/EWAS.lm.R /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/qcd_dnam_beta.comb_batch01_batch02.N1160.Sept2026.rds /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/EWAS/result/ST.noCHIPnoCAD_vs_CHIPCAD.${traits}.multi_EWAS.09Sept2026.rds /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/pheno_covars_ST.noCHIPnoCAD_vs_CHIPCAD.rds ${traits} /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/common_cpgs.batch01_batch02.sep2026.rds; done < <(echo -e "hasTET2\nhasDNMT3A\nhasCHIPvaf02\nhasCHIPvaf10\nhasASXL1")

##
source /broad/software/scripts/useuse

# use R-4.0
use R-4.1

###
MyEWASscript=${1}

methylation=${2}

outFile=${3}

sample_info=${4}

CHIP_Trait=${5} # "hasTET2"

CpG_List=${6} # "common_cpgs.batch01_batch02.sep2026.rds"

#### Clock Time: Start
echo -e "Job started at: $(date)"

Job_START=$(date +%s)
####

Rscript ${MyEWASscript} ${methylation} ${outFile} ${sample_info} ${CHIP_Trait} ${CpG_List}

############################# Clock Time: END
echo "Job ended at: $(date)" 

Job_END=$(date +%s)

echo $(( Job_END - Job_START)) | awk '{print "Total run time " int($1/3600)"H:"int(($1%3600)/60)"M:"int($1%60)"S"}'

##############################

