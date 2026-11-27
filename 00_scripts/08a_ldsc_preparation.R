# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2024-04-26
#
# Script Description: Prepares the summary statistics for LD score regression.
# SNPs with mismatching alleles are filtered out later, when using the preparation
# step for LDSR and merging with the LD reference with consideration of the alleles.
#
# IMPORTANT: A stricter imputation info score threshold is used by the munge script
#
# Notes:
# munge script has to be executed manually:
# cd /net/ifs1/san_projekte/projekte/genstat/07_programme/anaconda2/bin
# source activate ldsc
# cd /net/ifs1/san_projekte/projekte/genstat/02_projekte/2102_meta_zoosterole/2410_meta_zoosterols_reanalysis
# ./10_heritability/munge_command.sh
#

# INIT --------------------------------------------------------------------
rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

message("\n--------------------------\n")
message("FILE PREPARATION FOR LDSC MUNGE\n")

# VARIABLES ---------------------------------------------------------------
max.cores <- 30

munge_template <- "00_scripts/helper_scripts/munge_command_template.txt"
munge_command_file <- paste0(p_heritability, "munge_command.sh")
fl <- list.files(p_data, pattern = "\\.tsv\\.gz$")

cols_to_keep <- c(
  "markerID",
  "effect_allele",
  "other_allele",
  "N",
  "pFEM",
  "maf",
  "impuqual",
  "betaFEM",
  "seFEM",
  "chr",
  "pos"
)
new_names <- c(
  "snpid",
  "A1",
  "A2",
  "N",
  "P-value",
  "maf",
  "info",
  "beta",
  "se",
  "chrom",
  "pos"
)

purrr::walk(
  c(p_heritability_sumstats_raw, p_heritability_sumstats_formatted),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)

# PROCESS GWAMA SUM STATS FILES -------------------------------------------

message("\n--------------------------\n")
message("Formatting data...\n")

# convert column to format expected by ldsc munge tool
n.cores <- min(max.cores, length(fl))
my.cluster <- parallel::makeCluster(n.cores, type = "FORK")
tmp_out <- clusterCall(my.cluster, function(x) .libPaths(x), .libPaths())
doParallel::registerDoParallel(cl = my.cluster)
result <- foreach(infile = fl, .packages = loadedNamespaces()) %dopar%
  {
    d <- load_data(paste0(p_data, infile))

    # select and change some columns
    d <- d[, ..cols_to_keep]
    setnames(d, new_names)

    # output
    fwrite(
      d,
      paste0(p_heritability_sumstats_raw, infile),
      nThread = 1,
      sep = " ",
      col.names = T,
      row.names = F
    )
  }
parallel::stopCluster(cl = my.cluster)

# CREATE FILE FOR MUNGE STEP ----------------------------------------------

message("\n--------------------------\n")
message("Preparing munge command...\n")

command <- readLines(munge_template)
write("", munge_command_file, append = FALSE)

for (infile in fl) {
  mungecom <- copy(command)
  mungecom <- str_replace_all(
    mungecom,
    "STATS",
    paste0(p_heritability_sumstats_raw, infile)
  )
  mungecom <- str_replace_all(
    mungecom,
    "OUT",
    paste0(p_heritability_sumstats_formatted, str_remove(infile, "\\.tsv\\.gz"))
  )

  # remove background order for last command
  if (infile == fl[length(fl)]) {
    mungecom <- str_remove(mungecom, "&")
  }
  write(mungecom, munge_command_file, append = T)
  write("\n", munge_command_file, append = T)
}

system(str_glue("chmod +x {munge_command_file}"))

# END ---------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")
message(
  "TODO: Manually activate conda envionment and run the munge_command.sh script"
)

# sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
