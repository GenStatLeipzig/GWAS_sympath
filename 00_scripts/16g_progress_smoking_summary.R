# HEADER -----------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 16.11.2026
#
# Script Description: Collect summary statistics for index variants in
# the smoking adjusted PROGRESS GWAS
#
#
# Notes:
#
#

# INIT -------------------------------------------------------------------
rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

# VARIABLES --------------------------------------------------------------

fn_sens_prog <- "sensitivity_progress_only.xlsx" # results from progess only gwas

# match old pehno names
new_phenonames <- c(
  death_icu = "anyEP",
  death = "death_28",
  sofa_d0 = "sofa_d0",
  sofa_d0_d4 = "worst_sofa_d0_4"
)


# LOAD PROGRESS ONLY DATA ------------------------------------------------

loci <- read_xlsx(paste0(p_mamba, fn_sens_prog)) %>% as.data.table()

fl <- list.files(p_progress_smoker, "^progress_smoking.+(hybrid|linear)$")
d <- foreach(infile = fl) %do%
  {
    fread(paste0(p_progress_smoker, infile))
  }
names(d) <- str_split_i(fl, "\\.", 2)


# PERFORM LOOKUP ---------------------------------------------------------

res <- foreach(r = 1:nrow(loci)) %do%
  {
    row <- loci[r]
    old_pheno <- new_phenonames[row$top_phenotype]
    snp <- d[[old_pheno]][ID == row$plinkID]
    res <- cbind(
      row,
      snp[, .(BETA, SE, OBS_CT, A1_FREQ, P)]
    )

    rename_cols <- c(
      BETA = "beta.Smoker",
      SE = "se.Smoker",
      OBS_CT = "N.Smoker",
      A1_FREQ = "eaf.Smoker",
      P = "p.Smoker"
    )
    setnames(res, names(rename_cols), rename_cols)
    res
  }

res <- rbindlist(res)

WriteXLS(
  res,
  paste0(p_progress_smoker, "sensitivity_progress_smoking.xlsx"),
  AdjWidth = TRUE,
  AutoFilter = TRUE,
  BoldHeaderRow = TRUE
)


# END --------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

#sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
