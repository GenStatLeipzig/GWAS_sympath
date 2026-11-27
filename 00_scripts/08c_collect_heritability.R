# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2024-12-03
#
# Script Description: Collect heritability information from the log-files and format them into a table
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

f_out <- paste0(p_heritability, "heritablility_overview.xlsx")
fl <- list.files(p_heritability_results, pattern = "\\.log$")

sig_threshold <- 0.05
chisq_threshold <- 1.02 # cutoff when an LDSR is not usefull as proposed by the authors
perform_fdr <- FALSE # do multiple test correction

# FUNCTIONS ---------------------------------------------------------------

get_value <- function(d, pattern = "", parentheses = FALSE) {
  # match the numeric value after a given pattern
  # if parentheses = TRUE, the value in parentheses is extracted.

  lines <- d[str_detect(d, pattern)]
  stopifnot(length(lines) == 1)
  num <- str_match(lines, ": ([-|\\d|.]+)")[, 2] %>% as.numeric()
  if (parentheses) {
    num <- str_match(lines, "\\(([-|.|\\d]+)\\)")[, 2] %>% as.numeric()
  }

  return(num)
}

# COLLECT INFORMATION -----------------------------------------------------

results <- foreach(infile = fl) %do%
  {
    d <- readLines(paste0(p_heritability_results, infile))
    phenotype <- str_match(infile, "(.+)_h2\\.log")[2]

    h2 <- get_value(d, "h2:")
    h2_se <- get_value(d, "h2:", parentheses = TRUE)
    lambda <- get_value(d, "Lambda GC:")
    mean_chisq <- get_value(d, "Mean Chi\\^2:")
    intercept <- get_value(d, "Intercept:")
    intercept_se <- get_value(d, "Intercept:", parentheses = TRUE)

    res <- data.table(
      phenotype,
      h2,
      h2_se,
      intercept,
      intercept_se,
      lambda,
      mean_chisq
    )
  }
results <- rbindlist(results)

# calculate p-values (one-sided test, as h2 can only be greater than 0)
p_vals <- pnorm(results$h2 / results$h2_se, lower.tail = FALSE)
results[, h2_pval := p_vals]
results[, chisq_quality := mean_chisq > chisq_threshold]
results[, significant := h2_pval < sig_threshold]

if (perform_fdr) {
  results[, h2_pval_fdr := p.adjust(p_vals, method = "fdr")]
  results[, significant_fdr := h2_pval_fdr < sig_threshold]
}

setorder(results, -h2)

# OUTPUT ------------------------------------------------------------------

WriteXLS::WriteXLS(
  results,
  f_out,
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
