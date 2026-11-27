# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2026-04-13
#
# Script Description: HLA Association analysis
# Run hla association analysis based on the HLA imputation output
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

# VARIABLES ---------------------------------------------------------------

fn_hla <- "chr6.dose.vcf.gz"

# CASE CONTROLL WITH LIFE CASES EXCLUDED ----------------------------------

f_in <- paste0(p_sample, "case_control_nolife_pneumo.sample")
p_out <- paste0(p_hla, "/plink_output/")
f_out <- paste0(p_out, "GWAS_CC")
covars <- c("sex", "age", paste0("PC", 1:10))
covars_str <- paste0(covars, collapse = ",")

walk(
  c(p_out),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)


plink_command <- str_glue(
  "{p_plink_exe} ",
  "--ci 0.95 --threads 32 --xchr-model 2 --1 ",
  "--maf 0.01 ",
  "--glm cols=chrom,pos,ref,alt,firth,nobs,machr2,a1freq,a1freqcc,a1countcc,beta,se,ci,tz,p firth-fallback hide-covar no-x-sex ",
  "--pfile {f_hla} ",
  "--covar {f_in} --covar-name {covars_str} --covar-variance-standardize ",
  "--pheno {f_in} --pheno-name Case1Control0 ",
  "--out {f_out}"
)
system(plink_command)

# SEVERITY GWAS -----------------------------------------------------------

f_in <- paste0(p_sample, "severity.sample")
p_out <- paste0(p_hla, "/plink_output/")
f_out <- paste0(p_out, "GWAS_SEVERITY")
covars <- c("sex", "age", paste0("PC", 1:10))
covars_str <- paste0(covars, collapse = ",")

walk(
  c(p_out),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)


plink_command <- str_glue(
  "{p_plink_exe} ",
  "--ci 0.95 --threads 32 --xchr-model 2 ",
  "--maf 0.01 ",
  "--glm cols=chrom,pos,ref,alt,firth,nobs,machr2,a1freq,a1freqcc,a1countcc,beta,se,ci,tz,p firth-fallback hide-covar no-x-sex ",
  "--pfile {f_hla} ",
  "--covar {f_in} --covar-name {covars_str} --covar-variance-standardize ",
  "--pheno {f_in} --pheno-name sofa_d0,worst_sofa_all,worst_sofa_d0_4,death_28,anyEP ",
  "--out {f_out}"
)
system(plink_command)

# END ---------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

# sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
