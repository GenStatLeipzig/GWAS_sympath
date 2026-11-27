# HEADER -----------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 05.11.2026
#
# Script Description: Lookup of index variants in a progress only GWAS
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

loci <- fread(paste0(p_locusdef, fn_locusdef), dec = ",")

# match old pehno names
new_phenonames <- c(
  death_icu = "anyEP",
  death = "death_28",
  sofa_d0 = "sofa_d0",
  sofa_d0_d4 = "worst_sofa_d0_4"
)


# LOAD PROGRESS ONLY DATA ------------------------------------------------

fl <- list.files(p_mamba_prep, "^PROGRESS.+(hybrid|linear)$")
d <- foreach(infile = fl) %do%
  {
    fread(paste0(p_mamba_prep, infile))
  }
names(d) <- str_split_i(fl, "\\.", 2)


# PERFORM LOOKUP ---------------------------------------------------------

res <- foreach(r = 1:nrow(loci)) %do%
  {
    row <- loci[r]
    old_pheno <- new_phenonames[row$top_phenotype]
    snp <- d[[old_pheno]][ID == row$plinkID]
    res <- cbind(
      row[, .(
        region,
        cytoband,
        markerID,
        plinkID,
        chr,
        pos,
        effect_allele,
        other_allele,
        top_phenotype,
        pFEM,
        seFEM,
        N,
        eaf
      )],
      snp[, .(BETA, SE, OBS_CT, A1_FREQ, P)]
    )

    rename_cols <- c(
      N = "N.meta",
      eaf = "eaf.meta",
      BETA = "betaProgress",
      SE = "sePROGRESS",
      OBS_CT = "N.progress",
      A1_FREQ = "eaf.progress",
      P = "pPROGRESS"
    )
    setnames(res, names(rename_cols), rename_cols)
    res
  }

res <- rbindlist(res)

WriteXLS(
  res,
  paste0(p_mamba, "sensitivity_progress_only.xlsx"),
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
