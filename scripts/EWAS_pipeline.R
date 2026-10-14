## ============================================================================
## EWAS pipeline for Illumina Infinium MethylationEPIC v2.0 (EPIC-8v2-0_A1)
##
## Input : 4 GenomeStudio "Sample Methylation Profile" batch export files
##         (tab-delimited, 8 metadata lines + wide table with one 9-column
##          block per sample: AVG_Beta / Avg_NBEADS_A/B / BEAD_STDERR_A/B /
##          Signal_A / Signal_B / Detection Pval / Intensity), followed by the
##          Illumina manifest/annotation columns (ILMNID ... Index).
##
## Steps :
##   1. Parse each batch file, QC beta values, collapse EPIC v2 replicate
##      probes, keep only CpG + beta per sample.
##   2. Combine the 4 batches into a single CpG x sample beta matrix.
##   3. Estimate blood leukocyte proportions (Houseman et al. 2012).
##   4. Run an EWAS with CpGassoc::cpg.assoc().
## ============================================================================

## ----------------------------------------------------------------------------
## 0. Setup
## ----------------------------------------------------------------------------

needed_cran <- c("data.table", "CpGassoc")
needed_bioc <- c("EpiDISH")

new_cran <- setdiff(needed_cran, rownames(installed.packages()))
if (length(new_cran)) install.packages(new_cran, repos = "https://cran.r-project.org")

new_bioc <- setdiff(needed_bioc, rownames(installed.packages()))
if (length(new_bioc)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cran.r-project.org")
  }
  BiocManager::install(new_bioc, update = FALSE, ask = FALSE)
}

suppressMessages({
  library(data.table)
  library(CpGassoc)
  library(EpiDISH)
})

## Directory containing the 4 batch files, and where outputs are written.

# # Batch 01
# setwd("/Volumes/mesbah/projects/CHIP_CAD/DNAm/normalized_data/normalized_final_reports/")
# data_dir   <- "."
# out_dir    <- "."
# batch_files <- list.files(pattern = "^38443237387")

# Batch 02
setwd("/Volumes/mesbah/projects/CHIP_CAD/DNAm/1381-MOLP_Honigberg5_EPIC_06262025/")
data_dir   <- "."
out_dir    <- "."
batch_files <- list.files(pattern = "Controls_FinalReport.txt.gz")

# file.path(data_dir, sprintf("test100.dnam.bl.batch%02d.txt", 1:4))

## Detection p-value cutoff used to mask unreliable calls (see cpg.qc()).
detp_cutoff <- 0.01

## ----------------------------------------------------------------------------
## 1. Parse one GenomeStudio batch file -> QC'd CpG x sample beta matrix
## ----------------------------------------------------------------------------
##
## Each sample block in the file is 9 columns wide:
##   <id>.AVG_Beta, <id>.Avg_NBEADS_A, <id>.Avg_NBEADS_B, <id>.BEAD_STDERR_A,
##   <id>.BEAD_STDERR_B, <id>.Signal_A, <id>.Signal_B, <id>.Detection Pval,
##   <id>.Intensity
## Signal_A/Signal_B are the unmethylated/methylated intensities used by
## cpg.qc() (CpGassoc) to mask low-confidence calls -- this is the QC routine
## CpGassoc ships specifically for Illumina array exports, and its
## documentation explicitly notes it is appropriate for EPICv2.
##
## TargetID looks like "cg00000029_TC21": EPIC v2 appends a per-probe-design
## suffix, and a small fraction of CpGs are measured by more than one probe
## (replicate probes). We strip the suffix and average replicate probes'
## beta values per CpG per sample.

read_genomestudio_batch <- function(file, p.cutoff = 0.01, keep_anno = FALSE) {

  message("Reading ", file)
  dt <- fread(file, skip = 8, header = TRUE, sep = "\t", check.names = FALSE)

  beta_cols <- grep("\\.AVG_Beta$", names(dt), value = TRUE)
  sample_id <- sub("\\.AVG_Beta$", "", beta_cols)

  siga_cols <- paste0(sample_id, ".Signal_A")            # unmethylated signal
  sigb_cols <- paste0(sample_id, ".Signal_B")             # methylated signal
  detp_cols <- paste0(sample_id, ".Detection Pval")

  stopifnot(all(c(siga_cols, sigb_cols, detp_cols) %in% names(dt)))

  probe_id <- dt[["TargetID"]]
  cpg_id   <- sub("_.*$", "", probe_id)                   # e.g. cg00000029_TC21 -> cg00000029

  beta <- as.matrix(dt[, ..beta_cols]); colnames(beta) <- sample_id
  siga <- as.matrix(dt[, ..siga_cols]); colnames(siga) <- sample_id
  sigb <- as.matrix(dt[, ..sigb_cols]); colnames(sigb) <- sample_id
  detp <- as.matrix(dt[, ..detp_cols]); colnames(detp) <- sample_id

  ## QC: mask unreliable calls (detection p-value) and recompute beta from
  ## signals. EPICv2 supersedes the old 2000-intensity cutoff, so it is left
  ## off here (low.sig.remove = FALSE); adjust if your data need it.
  beta_qc <- cpg.qc(beta.orig = beta, siga = siga, sigb = sigb, pval = detp,
                     p.cutoff = p.cutoff, low.sig.remove = FALSE)
  rownames(beta_qc) <- probe_id

  ## Collapse EPIC v2 replicate probes onto their parent CpG (mean beta).
  if (anyDuplicated(cpg_id)) {
    dtb <- as.data.table(beta_qc)
    dtb[, cpg := cpg_id]
    collapsed <- dtb[, lapply(.SD, mean, na.rm = TRUE), by = cpg, .SDcols = sample_id]
    beta_final <- as.matrix(collapsed[, -1, with = FALSE])
    rownames(beta_final) <- collapsed$cpg
  } else {
    beta_final <- beta_qc
    rownames(beta_final) <- cpg_id
  }
  beta_final[is.nan(beta_final)] <- NA

  anno <- NULL
  if (keep_anno) {
    anno_cols <- intersect(c("NAME", "CHR", "MAPINFO", "UCSC_REFGENE_NAME",
                              "UCSC_REFGENE_GROUP", "RELATION_TO_UCSC_CPG_ISLAND"),
                            names(dt))
    anno <- unique(dt[, c("TargetID", ..anno_cols)])
    anno[, cpg := sub("_.*$", "", TargetID)]
    anno <- unique(anno[, !"TargetID"])
    setnames(anno, "NAME", "cpg_name", skip_absent = TRUE)
    ## manhattan() (CpGassoc) wants a plain chromosome number (X = 23, Y = 24),
    ## while the manifest stores e.g. "chr16"/"chrX".
    if ("CHR" %in% names(anno)) {
      chr_clean <- sub("^chr", "", anno$CHR, ignore.case = TRUE)
      chr_clean[chr_clean == "X"] <- "23"
      chr_clean[chr_clean == "Y"] <- "24"
      anno[, chr_num := suppressWarnings(as.integer(chr_clean))]
    }
  }

  list(beta = beta_final, anno = anno)
}

## ----------------------------------------------------------------------------
## 2. Read + combine all xx batches into one CpG x sample beta matrix
## ----------------------------------------------------------------------------

batch_list <- vector("list", length(batch_files))
for (i in seq_along(batch_files)) {
  batch_list[[i]] <- read_genomestudio_batch(batch_files[i], p.cutoff = detp_cutoff,
                                              keep_anno = (i == 1))
}

beta_mats <- lapply(batch_list, `[[`, "beta")

## Sanity check: no sample ID should appear in more than one batch.
all_samples <- unlist(lapply(beta_mats, colnames))
if (anyDuplicated(all_samples)) {
  stop("Duplicate sample IDs found across batches: ",
       paste(unique(all_samples[duplicated(all_samples)]), collapse = ", "))
}

## Combine on the CpGs common to all xx batches, then bind samples together.
common_cpgs <- Reduce(intersect, lapply(beta_mats, rownames))
message(length(common_cpgs), " CpGs common to all ", length(batch_files)," batches")

beta_combined <- do.call(cbind, lapply(beta_mats, function(m) m[common_cpgs, , drop = FALSE]))
message("Combined beta matrix: ", nrow(beta_combined), " CpGs x ", ncol(beta_combined), " samples")

## Drop CpGs with too much missingness after QC (adjust threshold as needed).
miss_rate  <- rowMeans(is.na(beta_combined))
keep_probe <- miss_rate <= 0.05
beta_combined <- beta_combined[keep_probe, , drop = FALSE]
message(sum(!keep_probe), " CpGs dropped for >5% missingness; ",
        nrow(beta_combined), " CpGs retained")
## Batch 01
# 4663 CpGs dropped for >5% missingness; 925995 CpGs retained

## Batch 02
# 5781 CpGs dropped for >5% missingness; 924877 CpGs retained

probe_anno <- batch_list[[1]]$anno   # cpg / CHR / MAPINFO / gene annotation, from the manifest columns

## Restrict to probes with usable genomic coordinates (drops control probes
## etc. that the manifest doesn't map to a chromosome/position) so that
## beta_combined and probe_anno stay in exact 1:1 correspondence for the
## manhattan() plot below.
if (!is.null(probe_anno)) {
  mapped_cpgs  <- probe_anno[!is.na(chr_num) & !is.na(MAPINFO), cpg]
  dropped_n    <- sum(!(rownames(beta_combined) %in% mapped_cpgs))
  beta_combined <- beta_combined[rownames(beta_combined) %in% mapped_cpgs, , drop = FALSE]
  message(dropped_n, " CpGs dropped for missing chromosome/position annotation; ",
          nrow(beta_combined), " CpGs retained")
}

# ## Batch01
# saveRDS(beta_combined, file.path(out_dir, "beta_combined.BL_Aug2026.rds"))
# saveRDS(probe_anno,   file.path(out_dir, "probe_annotation.BL_Aug2026.rds"))


## Batch02
saveRDS(beta_combined, file.path(out_dir, "beta_combined.batch02_Aug2026.rds"))
saveRDS(probe_anno,   file.path(out_dir, "probe_annotation.batch02_Aug2026.rds"))


## A flat text version if a single combined file is specifically required
## (this will be large for a full EPIC array -- the RDS above is strongly
## preferred for anything past a handful of samples):
# fwrite(data.table(cpg = rownames(beta_combined), beta_combined),
#        file.path(out_dir, "beta_combined.batch02_Aug2026.tsv.gz"), sep = "\t")

## ----------------------------------------------------------------------------
## 3. Estimate blood leukocyte proportions (Houseman et al. 2012)
## ----------------------------------------------------------------------------
##
## minfi::estimateCellCounts() (and its EPIC-aware successor,
## FlowSorted.Blood.EPIC::estimateCellCounts2()) implement the Houseman
## method, but they require a raw-intensity RGChannelSet built from IDAT
## files -- they re-preprocess the *query* and *reference* samples together,
## which is not possible once you only have a pre-computed beta matrix (our
## situation here, since the data was normalized/exported from GenomeStudio).
##
## The statistical core of Houseman's method is the constrained-projection
## regression of each sample's methylation onto cell-type reference
## centroids; this step operates directly on beta values and is exactly what
## EpiDISH::epidish(..., method = "CP") implements, using the same
## Reinius/IDOL-derived 7-leukocyte-type whole-blood reference minfi uses
## internally. This is the appropriate route for a beta-value-only dataset.
##
## If raw IDATs ARE available for these samples, see the commented block at
## the end of this section for the canonical minfi/FlowSorted.Blood.EPIC
## pipeline instead.

data(centDHSbloodDMC.m)   # Houseman-style whole-blood reference (B, NK, CD4T, CD8T, Mono, Neutro, Eosino)

ref_cpgs <- intersect(rownames(beta_combined), rownames(centDHSbloodDMC.m))
message(length(ref_cpgs), " / ", nrow(centDHSbloodDMC.m),
        " reference CpGs available in the combined beta matrix")
# 312 / 333 reference CpGs available in the combined beta matrix
if (length(ref_cpgs) < 100) {
  warning("Very few reference CpGs overlap the data -- cell-count estimates may be unreliable")
}

## epidish() cannot use samples with any missing value at the reference CpGs;
## impute per-CpG row means for that (small) subset purely for this step.
beta_for_cc <- beta_combined[ref_cpgs, , drop = FALSE]
na_idx <- which(is.na(beta_for_cc))
if (length(na_idx)) {
  row_means <- rowMeans(beta_for_cc, na.rm = TRUE)
  beta_for_cc[na_idx] <- row_means[row(beta_for_cc)[na_idx]]
}

cc <- epidish(beta.m = beta_for_cc, 
              ref.m = centDHSbloodDMC.m[ref_cpgs, ], 
              method = "CP")

cell_props <- as.data.frame(cc$estF)
cell_props$sample_id <- rownames(cell_props)

# # Batch01
# saveRDS(cell_props, file.path(out_dir, "BL_DNAm.7immune_cell_types_proportions.EpiDISH_ConstrainedProjection.Aug2026.rds"))
# fwrite(cell_props, file.path(out_dir, "BL_DNAm.7immune_cell_types_proportions.EpiDISH_ConstrainedProjection.Aug2026.csv"))

# Batch02
saveRDS(cell_props, file.path(out_dir, "Batch02_DNAm.7immune_cell_types_proportions.EpiDISH_ConstrainedProjection.Aug2026.rds"))
fwrite(cell_props, file.path(out_dir, "Batch02_DNAm.7immune_cell_types_proportions.EpiDISH_ConstrainedProjection.Aug2026.csv"))

## https://github.com/sjczheng/EpiDISH
## robust partial correlations (RPC)
## RPC method: can handle NA
# centDHSbloodDMC.m: This DNAm reference matrix for blood 
# will estimate fractions for 7 immune cell types 
# (B-cells, NK-cells, CD4T and CD8T-cells,
# Monocytes, Neutrophils and Eosinophils).
BloodFrac.m <- as.data.frame(epidish(beta.m = beta_combined, 
                       ref.m = centDHSbloodDMC.m, 
                       method = "RPC")$estF)

BloodFrac.m$sample_id <- rownames(BloodFrac.m)

# # Batch01
# saveRDS(BloodFrac.m, file.path(out_dir, "BL_DNAm.7immune_cell_types_proportions.EpiDISH_RobustPartialCorrelations.Aug2026.rds"))
# fwrite(BloodFrac.m, file.path(out_dir, "BL_DNAm.7immune_cell_types_proportions.EpiDISH_RobustPartialCorrelations.Aug2026.csv"))

# Batch02
saveRDS(BloodFrac.m, file.path(out_dir, "Batch02_DNAm.7immune_cell_types_proportions.EpiDISH_RobustPartialCorrelations.Aug2026.rds"))
fwrite(BloodFrac.m, file.path(out_dir, "Batch02_DNAm.7immune_cell_types_proportions.EpiDISH_RobustPartialCorrelations.Aug2026.csv"))

## 12 immune-cell types
# cent12CT.m: This DNAm reference matrix for blood and 
# EPIC-arrays will estimate fractions for 
# 12 immune-cell types 
#(naive and mature B-cells, naive and mature CD4T-cells, 
# naive and mature B-cells, T-regulatory cells, NK-cells,
# Neutrophils, Monocytes, Eosinophils, Basophils).
BloodFrac.m12 <- as.data.frame(epidish(beta.m = beta_combined, 
                                     ref.m = cent12CT.m, 
                                     method = "RPC")$estF)

BloodFrac.m12$sample_id <- rownames(BloodFrac.m12)

# # Batch01
# saveRDS(BloodFrac.m12, file.path(out_dir, "BL_DNAm.12immune_cell_types_proportions.EpiDISH_RobustPartialCorrelations.Aug2026.rds"))
# fwrite(BloodFrac.m12, file.path(out_dir, "BL_DNAm.12immune_cell_types_proportions.EpiDISH_RobustPartialCorrelations.Aug2026.csv"))

# Batch02
saveRDS(BloodFrac.m12, file.path(out_dir, "Batch02_DNAm.12immune_cell_types_proportions.EpiDISH_RobustPartialCorrelations.Aug2026.rds"))
fwrite(BloodFrac.m12, file.path(out_dir, "Batch02_DNAm.12immune_cell_types_proportions.EpiDISH_RobustPartialCorrelations.Aug2026.csv"))


## ---- Alternative: full Houseman pipeline from raw IDATs (not run here) ----
## if (FALSE) {
##   ## install once: BiocManager::install(c("minfi", "FlowSorted.Blood.EPIC"))
##   library(minfi)
##   library(FlowSorted.Blood.EPIC)
##   rgSet <- read.metharray.exp(base = "path/to/idats")
##   cc2 <- FlowSorted.Blood.EPIC::estimateCellCounts2(
##            rgSet,
##            compositeCellType = "Blood",
##            processMethod      = "preprocessNoob",
##            probeSelect        = "IDOL",
##            cellTypes          = c("CD8T","CD4T","NK","Bcell","Mono","Neu"),
##            referencePlatform  = "IlluminaHumanMethylationEPIC")
##   cell_props <- as.data.frame(cc2$prop)
## }

## ----------------------------------------------------------------------------
## 4. Build the phenotype / covariate table (edit to match your study design)
## ----------------------------------------------------------------------------
##
## Replace this block with your own phenotype file. It must contain one row
## per sample, keyed by the same sample_id used as beta_combined's colnames,
## and the exposure/outcome you want to test (indep) plus any covariates
## (age, sex, batch, ...).

pheno_file <- file.path(data_dir, "phenotype.txt")   # <-- set to your actual file
if (file.exists(pheno_file)) {
  ## sample_id must stay character: sample/Sentrix IDs are numeric-looking
  ## but can exceed integer range or lose precision if auto-typed as
  ## integer/double, and must match the (character) colnames of beta_combined.
  pheno <- fread(pheno_file, colClasses = list(character = "sample_id"))
} else {
  stop("Provide a phenotype file with columns: sample_id, <exposure/outcome>, age, sex, batch, ...")
}

## batch (chip/plate) indicator per sample, needed for chip.id below.
sample_batch <- data.frame(
  sample_id = unlist(lapply(seq_along(beta_mats), function(i) colnames(beta_mats[[i]]))),
  batch     = rep(seq_along(beta_mats), sapply(beta_mats, ncol))
)

pheno <- merge(pheno, sample_batch, by = "sample_id", all.x = TRUE)
pheno <- merge(pheno, cell_props,   by = "sample_id", all.x = TRUE)

## Align phenotype/covariate rows to the column order of beta_combined --
## cpg.assoc() matches beta.val columns to indep/covariates by POSITION, not
## by name, so this step is critical.
pheno <- pheno[match(colnames(beta_combined), pheno$sample_id), ]
stopifnot(identical(pheno$sample_id, colnames(beta_combined)))

## Drop one cell type as the reference category (the estimated proportions
## sum to ~1, so including all of them would make the covariate matrix
## collinear/rank-deficient).
cell_cov <- cell_props[match(pheno$sample_id, cell_props$sample_id),
                        setdiff(colnames(cell_props), c("sample_id", "Neutro"))]

covariates <- data.frame(age = pheno$age, sex = factor(pheno$sex), cell_cov)
indep      <- pheno$outcome        # <-- rename to your actual exposure/outcome column
chip_id    <- factor(pheno$batch)

## ----------------------------------------------------------------------------
## 5. Run the EWAS with CpGassoc::cpg.assoc()
## ----------------------------------------------------------------------------

ewas <- cpg.assoc(
  beta.val       = beta_combined,
  indep          = indep,
  covariates     = covariates,
  data           = NULL,
  logit.transform = FALSE,
  chip.id        = chip_id,
  subset         = NULL,
  random         = FALSE,     # TRUE = fit chip.id as a random intercept (slower, mixed model)
  fdr.cutoff     = 0.05,
  large.data     = TRUE,      # recommended at EPIC scale (chunked processing)
  fdr.method     = "BH",
  logitperm      = FALSE,
  return.data    = FALSE
)

print(summary(ewas))

## ----------------------------------------------------------------------------
## 6. Post-processing: annotate, save, and plot results
## ----------------------------------------------------------------------------

results <- as.data.table(ewas$results)
results <- merge(results, as.data.table(ewas$coefficients, keep.rownames = "CPG.Labels"),
                  by = "CPG.Labels", all.x = TRUE)

if (!is.null(probe_anno)) {
  results <- merge(results, probe_anno, by.x = "CPG.Labels", by.y = "cpg", all.x = TRUE)
}

results <- results[order(P.value)]
fwrite(results, file.path(out_dir, "ewas_results_full.csv"))
fwrite(results[FDR < 0.05], file.path(out_dir, "ewas_results_FDRsig.csv"))

pdf(file.path(out_dir, "ewas_qq_plot.pdf"))
plot(ewas, gc.p.val = TRUE)
dev.off()

if (!is.null(probe_anno) && all(c("chr_num", "MAPINFO") %in% names(probe_anno))) {
  ## ann_ord must be in the same CpG order as ewas$results (== rows of
  ## beta_combined), which is guaranteed since beta_combined was restricted
  ## to mapped_cpgs above.
  ann_ord <- probe_anno[match(ewas$results$CPG.Labels, probe_anno$cpg), ]
  manhattan(ewas, cpgname = ann_ord$cpg, chr = ann_ord$chr_num, pos = ann_ord$MAPINFO,
            save.plot = file.path(out_dir, "ewas_manhattan"), file.type = "pdf",
            cpg.labels = "FDR")
}

message("EWAS complete: ", nrow(results[FDR < 0.05]), " CpGs significant at FDR < 0.05")
