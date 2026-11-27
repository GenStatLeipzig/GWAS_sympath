# HEADER -----------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 13.11.2026
#
# Script Description: Perform GWAS in PROGRESS with adjustment for smoking
#
#
# Notes:
# smoking status from the last 12 months is used due to the
# higher stability in the utilised cohorts
#

# INIT -------------------------------------------------------------------
rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

# VARIABLES --------------------------------------------------------------

prepare_samplefile <- TRUE

n.cores <- 30

fn_sample <- "severity.sample"
f_progress_freeze <- "../data/DATAFILE" # data freeze of progress
f_id <- "../data/PROGRESSID" # progress id conversion file

# gwas settings
phenos <- "sofa_d0,worst_sofa_d0_4,death_28,anyEP"
covars <- c("sex", "age", paste0("PC", 1:10), "smoking")
covars_str <- paste0(covars, collapse = ",")


# SAMPLE FILE PREPARATION ------------------------------------------------

walk(
  c(p_progress_smoker),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)

if (prepare_samplefile) {
  # limit to progress sample
  d <- fread(paste0(p_sample, fn_sample))
  d <- d[cohorte == "PROGRESS"]
  d[, match_id := paste0("0", `#FID`)]
  d[, match_id := str_sub(match_id, end = -3)]

  d_id <- read_excel(f_id) %>%
    as.data.table() # conversion from patstuid to aliquot
  d_id <- d_id[, .(PATSTUID, PROBEN_ID)]

  # add smoking status
  d_freze <- read_excel(f_progress_freeze, sheet = "FRM_BAS") %>%
    as.data.table()
  d_freze <- d_freze[, .(PATSTUID, RAUCHAKT, RAUCHL12M)]
  # d_freze[!(RAUCHAKT %in% c(0, 1)), RAUCHAKT := NA]
  d_freze[!(RAUCHL12M %in% c(0, 1)), RAUCHL12M := NA]

  # merge
  stopifnot(all(d$match_id %in% d_id$PROBEN_ID))
  d_freze <- merge(d_freze, d_id, by = "PATSTUID", all = FALSE, sort = FALSE)
  d <- merge(
    d,
    d_freze[, .(PROBEN_ID, RAUCHL12M)],
    by.x = "match_id",
    by.y = "PROBEN_ID",
    all = FALSE,
    sort = FALSE
  )
  d[, match_id := NULL]
  setnames(d, "RAUCHL12M", "smoking")

  fwrite(
    d,
    paste0(p_progress_smoker, fn_progress_smoker_sample),
    row.names = FALSE,
    quote = FALSE,
    sep = " ",
    na = "NA"
  )
}


# GWAS -------------------------------------------------------------------

f_in <- paste0(p_progress_smoker, fn_progress_smoker_sample)
f_out <- paste0(
  p_progress_smoker,
  str_remove(fn_progress_smoker_sample, ".sample")
)

plink_command <- str_glue(
  "{p_plink_exe} ",
  "--ci 0.95 --threads 32 --xchr-model 2 ",
  "--maf 0.01 --max-alleles 2 ",
  "--glm cols=chrom,pos,ref,alt,firth,nobs,machr2,a1freq,a1freqcc,a1countcc,beta,se,ci,tz,p firth-fallback hide-covar no-x-sex ",
  "--pfile {f_geno} ",
  "--covar {f_in} --covar-name {covars_str} --covar-variance-standardize ",
  "--pheno {f_in} --pheno-name {phenos} ",
  "--out {f_out}"
)

system(plink_command)

# END --------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

#sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
