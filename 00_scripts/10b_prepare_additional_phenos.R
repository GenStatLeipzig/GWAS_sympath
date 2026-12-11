# HEADER -----------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 08.12.2026
#
# Script Description: Preparation of a lookup of additonal associations of phenotypes
# that are not directly investigated in our analysis but are connected
# to pneumonia in a broarder sense.
# Studies from the gwas catalogue are formatted for usage with the
# literature lookup script
#
#
# Notes:
# works on downloaded gwas catalogue association file:
# https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-studies-download-alternative-v1.0.2.1.tsv

# INIT -------------------------------------------------------------------
rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

# VARIABLES --------------------------------------------------------------

f_gwcat <- "_data/lookup_additional_phenotypes/gwas-catalog-download-associations-alt-full.tsv"
filter_gwsig <- TRUE # only include associations with p < 5e-8

# TODO select only relevant phenotypes
phenos <- c(
  "septic shock",
  "respiratory failure",
  "acute respiratory failure", # child traits of respiratory failure
  "acute respiratory distress syndrome",
  "adult acute respiratory distress syndrome",
  "high altitude pulmonary edema",
  "newborn respiratory distress syndrome",
  "pulmonary edema",
  "bacterial infectious disease with sepsis",
  "pneumococcal bacteremia", # child traits of bacterial infectious disease with sepsis
  "non-typhoidal Salmonella bacteremia"
)
rename_cols <- c(
  "FIRST AUTHOR" = "First Author",
  "DATE" = "Year",
  "STUDY" = "Title",
  "LINK" = "Link",
  "PUBMEDID" = "PMID",
  "DISEASE/TRAIT" = "Trait",
  "MAPPED_TRAIT" = "GWAS catalogue trait",
  "INITIAL SAMPLE SIZE" = "N",
  "REPLICATION SAMPLE SIZE" = "N Replication",
  "REGION" = "Cytoband",
  "SNPS" = "SNP",
  "P-VALUE" = "P"
)


# PREPARE GWAS CATALOGUE DATA --------------------------------------------

d <- fread(f_gwcat, quote = "")

# select phenotypes of interest
d <- foreach(pheno = phenos) %do%
  {
    tmp <- d[str_detect(MAPPED_TRAIT, pheno)]
    tmp
  }
d <- rbindlist(d) %>% unique()

# formatting
d <- d[, .SD, .SDcols = names(rename_cols)]


d[, `P-VALUE` := as.numeric(`P-VALUE`)] # pvalue format
if (filter_gwsig) {
  d <- d[`P-VALUE` < 5e-8]
}
d[, DATE := as.numeric(str_split_i(DATE, "-", 1))] # year format
setnames(d, old = names(rename_cols), rename_cols)
setorder(d, "Year", "First Author")

# check that there is no overlap with original lit table
lit <- read_excel("_data/literature_snps.xlsx")
t1 <- d$Title %>%
  unique() %>%
  str_trim() %>%
  str_to_lower() %>%
  str_remove(., "\\.$")
t2 <- lit$Title %>%
  unique() %>%
  str_trim() %>%
  str_to_lower() %>%
  str_remove(., "\\.$")
stopifnot(length(intersect(t1, t2)) == 0)

# OUTPUT -----------------------------------------------------------------

walk(
  c(p_lit_lookup_add),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)

WriteXLS(
  d,
  paste0(p_lit_lookup_add, "literature_variants_add.xlsx"),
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
