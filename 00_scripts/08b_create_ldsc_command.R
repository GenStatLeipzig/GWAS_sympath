# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2024-04-29
#
# Script Description: Creates LDSR command for calculating the heritability for each trait.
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

message("\n--------------------------\n")
message("PREPARATION OF LDSC COMMAND\n")

# VARIABLES ---------------------------------------------------------------

fl <- list.files(p_heritability_sumstats_formatted, pattern = ".sumstats.gz")

template <- "00_scripts/helper_scripts/ldsr_template.txt"
script <- str_glue("{p_heritability}ldsr_command.sh")

walk(
  c(p_heritability_results),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)

# CREATE COMMAND ----------------------------------------------------------

write("", script)
for (infile in fl) {
  trait <- str_match(infile, "^GWAS_([^-]+)-\\d")[, 2]

  infile <- paste0(p_heritability_sumstats_formatted, infile)
  outfile <- paste0(p_heritability_results, trait, "_h2")

  ldsr_command <- readLines(template)
  ldsr_command <- str_replace_all(ldsr_command, "FILELIST", infile)
  ldsr_command <- str_replace_all(ldsr_command, "OUT", outfile)

  write(ldsr_command, script, append = TRUE)
  write("\n", script, append = TRUE)
}
system(paste0("chmod +x ", script))

# END ---------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

# sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
