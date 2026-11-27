# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2024-10-29
#
# Script Description: Collect COJO information
# Collect loci with multiple independent hits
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

fl <- list.files(p_cojo_output, pattern = "\\.jma\\.cojo$")
# fn_locusdef = "" # set this to overwrite default locus definition file

# PROCESSING --------------------------------------------------------------

loci <- fread(paste0(p_locusdef, fn_locusdef), dec = ",")

cojo_result <- foreach(infile = fl) %do%
  {
    d <- fread(paste0(p_cojo_output, infile))
    indep_snps <- d$SNP
    indep_snps <- ifelse(
      str_starts(indep_snps, "rs"),
      str_split_i(indep_snps, ":", 1),
      indep_snps
    )

    res <- data.table()
    res[, region := as.numeric(str_match(infile, "region_(\\d+)_")[, 2])]
    res[, cytoband := str_match(infile, "region_\\d+_([^_]+)_")[, 2]]
    res[,
      phenotype := str_match(infile, str_glue("{res[['cytoband']]}_(.+)_pos"))[,
        2
      ]
    ]
    res[,
      is_top_pheno := res$phenotype == loci[region == res$region, top_phenotype]
    ]
    res[, n_indep_sig := nrow(d)]
    res[, indep_snps := paste0(indep_snps, collapse = " | ")]
    res[,
      top_snp_included := loci[region == res$region, markerID] %in% ..indep_snps
    ]
    res[, cojo_file := infile]
  }
cojo_result <- rbindlist(cojo_result)
setorder(cojo_result, region, -is_top_pheno)

# check for missing locus phenotype combinations
locus_pheno_combinations <- loci[, .(region, phenotypes_in_region)]
locus_pheno_combinations[,
  phenotypes := str_split(phenotypes_in_region, " \\| ")
]
region_pheno_comb <- data.table(
  region = rep(
    locus_pheno_combinations$region,
    map(locus_pheno_combinations$phenotypes, length)
  ),
  phenotype = unlist(locus_pheno_combinations$phenotypes)
)

if (
  !all.equal(
    cojo_result[, .(region, phenotype)],
    region_pheno_comb,
    ignore.row.order = TRUE
  )
) {
  warning(
    "Not all locus-phenotype combinations are included in the COJO results",
    immediate. = TRUE
  )
} else {
  message("All locus-phenotype combinations in COJO results")
}

fwrite(
  cojo_result,
  paste0(p_cojo, "cojo_slct_summary.csv"),
  row.names = FALSE,
  quote = FALSE,
  sep = ";",
  dec = ","
)

WriteXLS(
  cojo_result,
  paste0(p_cojo, "cojo_slct_summary.xlsx"),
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
