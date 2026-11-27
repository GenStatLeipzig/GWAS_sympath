# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2025-05-06
#
# Script Description: Extract maximal sample size per phenotype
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

message("COLLECTING SAMPLE SIZES\n")

# VARIABLES ---------------------------------------------------------------

fn_out <- "sample_sizes.xlsx"
max.cores <- 30
fl <- list.files(p_data, pattern = "\\.tsv\\.gz")
future::plan(multisession, workers = max.cores)

# LOAD DATA ---------------------------------------------------------------

message("\n--------------------------\n")
message("Loading data...\n")

d <- foreach(infile = fl) %dofuture%
  {
    d_tmp <- load_data(paste0(p_data, infile))
  }
future::plan(sequential)

names(d) <- str_match(fl, "^GWAS_([^-]+)-\\d")[, 2]

# EXTRACT CASE NUMBERS ----------------------------------------------------

message("\n--------------------------\n")
message("Extracting maximal sample sizes...\n")

result <- foreach(pheno = names(d)) %do%
  {
    d_tmp <- d[[pheno]]
    res <- data.table(
      phenotype = pheno,
      n.total = max(d_tmp$N, na.rm = TRUE)
    )
    res <- res[, map(.SD, ~ ifelse(is.infinite(.x), NA, .x))]
    res <- res[, map(.SD, ~ ifelse(is.na(.x), 0, .x))]

    res
  }
result <- rbindlist(result)

# OUTPUT ------------------------------------------------------------------

WriteXLS(
  result,
  paste0(p_meta_stats, fn_out),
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
