# HEADER -----------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 09.12.2026
#
# Script Description: Summarize results of replicating SNPs for the lookup
# of additional phenotypes with distant relation to pneumonia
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

f_out <- "summary.xlsx"
f_lookup <- paste0(p_lit_lookup_add, "lookup_additional_phenotypes.xlsx")
f_lit <- paste0(p_lit_lookup_add, "literature_variants_add.xlsx")


# SUMMARY ----------------------------------------------------------------

d <- read_excel(f_lookup) %>% as.data.table()
lit <- read_excel(f_lit) %>% as.data.table()

d <- d[pFEM < 0.05]

res <- foreach(sig_snp = unique(d$literature_snp)) %do%
  {
    tmp <- d[literature_snp == sig_snp]
    res <- lit[
      SNP == sig_snp,
      .(`First Author`, Year, Title, Link, Trait, SNP, P)
    ]
    if (nrow(res) > 1) {
      stopifnot(length(unique(res$Title)) == 1) # assume all associations originate from same study
      setorder(res, P)
      ph <- str_flatten(res$Trait, collapse = " | ")
      res[, Trait := ph]
      res <- res[1] # select strongest association in case of multiple literature associations
    }

    setorder(tmp, pFEM)
    res[, p_sympath := min(tmp$pFEM)]
    res[, pheno_sympath := str_flatten(tmp$phenotype, collapse = " | ")]
    res[, proxy := unique(tmp$markerID)]
    res[, qc_pass := unique(tmp$qc_pass)]
  }
res <- rbindlist(res)


# OUTPUT -----------------------------------------------------------------

setorder(res, "Year", "First Author")

rename_cols <- c(
  "Trait" = "Literature Trait",
  "SNP" = "Literature SNP",
  "proxy" = "Proxy SNP",
  "P" = "Minimal Literature p-value",
  "p_sympath" = "Minimal p-value Pneumonia",
  "pheno_sympath" = "Phenotypes Pneumonia"
)
setnames(res, names(rename_cols), rename_cols)
setcolorder(
  res,
  c(
    "First Author",
    "Year",
    "Title",
    "Link",
    "Literature Trait",
    "Literature SNP",
    "Proxy SNP"
  )
)

WriteXLS(
  res,
  paste0(p_lit_lookup_add, "summary.xlsx"),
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
