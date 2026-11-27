# HEADER -----------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2.11.2026
#
# Script Description: Prepare MAMBA by performing GWAS per participating cohort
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

n.cores <- 30

fn_sample <- "severity.sample"

prepare_samplefiles <- FALSE

# gwas settings
covars <- c("sex", "age", paste0("PC", 1:10))
covars_str <- paste0(covars, collapse = ",")

# PREPARE SAMPLEFILES ----------------------------------------------------

if (prepare_samplefiles) {
  walk(
    c(p_mamba_sample),
    ~ if (!dir.exists(.x)) {
      dir.create(.x, recursive = TRUE)
    }
  )

  d <- fread(paste0(p_sample, fn_sample))
  for (study in unique(d$cohorte)) {
    tmp <- d[cohorte == study]
    f_out <- str_glue("{p_mamba_sample}{study}.sample")

    fwrite(
      tmp,
      f_out,
      row.names = FALSE,
      quote = FALSE,
      sep = " ",
      na = "NA"
    )
  }
}


# GWAS -------------------------------------------------------------------

fl <- list.files(p_mamba_sample)

for (fn_in in fl) {
  f_in <- paste0(p_mamba_sample, fn_in)
  f_out <- paste0(p_mamba_prep, str_remove(fn_in, ".sample"))
  phenos <- ifelse(
    fn_in == "CAPNETZ.sample",
    "death_28,anyEP",
    "sofa_d0,worst_sofa_d0_4,death_28,anyEP"
  ) # remove sofa scores for capnetz where these are not measured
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
}


# FORMAT OUTPUT ----------------------------------------------------------

# add a variance column that is needed
# selsect the correct alternate allele
# rename chrom and pos column as these are not correctly renamed by mamby (although the parameters exist)
fl <- list.files(p_mamba_prep, "(linear|hybrid)$", full.names = TRUE)

future::plan(multisession, workers = min(n.cores, length(fl)))
result <- foreach(infile = fl) %dofuture%
  {
    tmp <- fread(infile, nThread = 1)
    tmp[, SE2 := SE^2]
    tmp[, A2 := ifelse(A1 == REF, ALT, REF)]
    # setnames(tmp, c("#CHROM", "POS"), c("chr", "bp"))

    # remove duplicated snps that are created by allele conversion
    tmp[, ID2 := paste(chr, bp, ALT, REF, sep = ":")]
    tmp <- tmp[!(ID %in% tmp$ID2)]
    tmp[, ID2 := NULL]

    fwrite(tmp, infile, nThread = 1)
  }
future::plan(sequential)

# END --------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

#sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
