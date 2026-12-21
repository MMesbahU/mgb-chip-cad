#!/bin/bash


## incident CAD EWAS
#### Incident CAD vs no CAD: FU samples
# no sampleid adj
# traits="incidentCAD_vs_noCAD";qsub -R y -l h_rt=10:00:00 -l h_vmem=60G -wd /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/EWAS/tmpdir -N incCAD.ewas.${traits}.multi_ewas /medpop/esp2/mesbah/tools/mgb-chip-cad/scripts/run.EWAS.CAD.sh /medpop/esp2/mesbah/tools/mgb-chip-cad/scripts/EWAS.CAD.R /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/qcd_dnam_beta.comb_batch01_batch02.N1160.Sept2026.rds /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/EWAS/result/incCAD.${traits}.multi_EWAS.Oct2026.rds /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/pheno_covars.incidentCAD.Oct2026.rds ${traits} /medpop/esp2/mesbah/projects/CHIP_CAD/DNAm/common_cpgs.batch01_batch02.sep2026.rds "Age,Age_squared,hasCHIPvaf02,reported_sex,ethnicity_2_vs_others,race_8_vs_others,Batch_CHIP_call,PlateBatch,CD4T,CD8T,NK,Neutro,Mono"

##
source /broad/software/scripts/useuse

# use R-4.0
use R-4.1

###
MyEWASscript=${1}

methylation=${2}

outFile=${3}

pheno_n_covars_file=${4}


Trait=${5} # "hasTET2"

CpG_List=${6} # "common_cpgs.batch01_batch02.sep2026.rds"

ewas_covars=${7} # 

#### Clock Time: Start
echo -e "Job started at: $(date)"

Job_START=$(date +%s)
####

Rscript ${MyEWASscript} ${methylation} ${outFile} ${pheno_n_covars_file} ${Trait} ${CpG_List} ${ewas_covars}

############################# Clock Time: END
echo "Job ended at: $(date)" 

Job_END=$(date +%s)

echo $(( Job_END - Job_START)) | awk '{print "Total run time " int($1/3600)"H:"int(($1%3600)/60)"M:"int($1%60)"S"}'

##############################

