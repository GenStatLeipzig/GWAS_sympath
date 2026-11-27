# HEADER -----------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 03.11.2026
#
# Script Description: Create a list of independent snps for mamba analysis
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

fn_out <- "prunded_snps"


# PRUNING ----------------------------------------------------------------

command <- str_glue(
  "{p_plink_exe} ",
  "--pfile {f_geno} ",
  "--maf 0.01 ",
  "--indep-pairwise 1000kb 1 0.1 ",
  "--out {paste0(p_mamba, fn_out)}"
)
system(command)


# END --------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

#sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
