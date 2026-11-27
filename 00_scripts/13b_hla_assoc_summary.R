# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2026-04-13
#
# Script Description: Summarize results from HLA association analysis
#
#
# Notes:
#
#

# INIT --------------------------------------------------------------------
rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

# VARIABLES ---------------------------------------------------------------

p_hla_sumstats <- paste0(p_hla, "plink_output/")
fl <- list.files(p_hla_sumstats, "hybrid|linear")
fn_out <- "summary_hla_assoc.xlsx"


# ANALYSIS ----------------------------------------------------------------

res <- foreach(infile = fl) %do%
  {
    d <- fread(paste0(p_hla_sumstats, infile))

    # filter for HLA alleles
    d <- d[str_detect(ID, "HLA_")]
    d[, pheno := infile]
    d
  }
res <- rbindlist(res, fill = TRUE)

# perform bonferroni correction on the number of tested alleles per resolution
res[, resolution := ifelse(str_detect(ID, ":"), 4, 2)]
n_allele <- res[resolution == 2, ID] %>%
  unique() %>%
  length()
res[resolution == 2, significance_threshold := 0.05 / n_allele]
n_allele <- res[resolution == 4, ID] %>%
  unique() %>%
  length()
res[resolution == 4, significance_threshold := 0.05 / n_allele]
res[, signif_bonferroni := P < significance_threshold]

setorder(res, "P", na.last = TRUE)

if (!all(res$MACH_R2 > 0.8)) {
  warning("LOW IMPUTATION QUALITY DETECTED; CONSIDER FILTERING") # check for sufficient imputation quality
}

res <- res[, c(
  "#CHROM",
  "POS",
  "ID",
  "resolution",
  "REF",
  "ALT",
  "A1",
  "A1_CASE_CT",
  "A1_CTRL_CT",
  "A1_FREQ",
  "A1_CASE_FREQ",
  "A1_CTRL_FREQ",
  "MACH_R2",
  "OBS_CT",
  "BETA",
  "SE",
  "L95",
  "U95",
  "P",
  "significance_threshold",
  "signif_bonferroni",
  "pheno"
)]

# output
res[, pheno := str_match(res$pheno, "^GWAS_([^\\.]*)\\.")[, 2]]

setnames(res, "#CHROM", "CHROM")
names(res) <- str_to_upper(names(res))

WriteXLS(
  res,
  paste0(p_hla, fn_out),
  AdjWidth = TRUE,
  AutoFilter = TRUE,
  BoldHeaderRow = TRUE
)
# END ---------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

# sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
