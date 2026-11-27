# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2024-10-15
#
# Script Description: Extract SNP numbers and calculate lambda values before and
# after QC filtering of SNPs
#
#
# Notes:
# Plink regression already filtered for MAF > 1%, so SNP numbers before and
# after are biased. Only report SNPs after QC
#

# INIT --------------------------------------------------------------------

rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

# VARIABLES ---------------------------------------------------------------

fl <- list.files(p_data, "\\.tsv\\.gz$")

max.cores <- 9

f_out <- "lambda_snp_numbers.xlsx"

# FUNCTIONS ---------------------------------------------------------------

perform_post_meta_qc <- function(infile) {
  d <- load_data(
    paste0(p_data, infile),
    qc_filter = FALSE,
    parallelization = TRUE
  )
  d_fil <- d[qc_pass == TRUE]

  lambda_fil <- d_fil[
    !is.na(pFEM),
    median((betaFEM / seFEM)^2, na.rm = TRUE) / qchisq(0.5, 1)
  ]

  pheno <- str_match(infile, "^GWAS_([^-]+)-\\d")[, 2]

  statistics <- data.table(
    Phenotype = pheno,
    "#SNPs post QC" = nrow(d_fil),
    "lambda post QC" = round(lambda_fil, 4)
  )

  return(statistics)
}


# PROCESSING --------------------------------------------------------------

directory <- paste0(p_meta_stats)
if (!dir.exists(directory)) {
  dir.create(directory, recursive = TRUE)
}

message("\n--------------------------\n")
message("Collecting SNP numbers...\n")

future::plan(multisession, workers = min(max.cores, length(fl)))
stats <- foreach(infile = fl) %dofuture%
  {
    perform_post_meta_qc(infile)
  }
future::plan(sequential)

stats <- rbindlist(stats)

WriteXLS(
  stats,
  paste0(p_meta_stats, f_out),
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
