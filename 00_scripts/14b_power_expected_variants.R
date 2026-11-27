# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2026-06-02
#
# Script Description: Calculate the power of literature variants of
# pneumonia susceptibility in our study to calculate the expected number of
# findings
#
#
# Notes:
# Requires proxy list from literature lookup
#

# INIT --------------------------------------------------------------------

rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

# VARIABLES ---------------------------------------------------------------

f_lit <- "_data/literature_snps.xlsx"
f_cc <- paste0(p_data, "GWAS_cc-2026-03-04.tsv.gz")
f_proxy <- paste0(p_lit_lookup, "proxy_snps.csv")

remove_covid <- TRUE # remove studies investigating covid infections rather than pneumonia
filter_qc <- FALSE

cr <- 0.2283816 # case rate in sympath

# list of non-susceptibility phenotypes to remove
severity_phenos <- c(
  "28d survival after ic admission with sepsis due to pneumonia",
  "pneumonia severity (inpatients vs. outpatients)",
  "Disease severity: Critical illness, Hospitalized",
  "Disease severity: Critical illness, Hospitalized, Reported infection",
  "Disease severity: Hospitalized"
)

# list of covid phenotypes to remove

covid_phenos <- c(
  "Infection susceptibility: Reported infection",
  "Infection susceptibility: Hospitalized, Reported infection",
  "Infection susceptibility: Critical illness, Hospitalized, Reported infection",
  "Hospitalized",
  "Critical illness",
  "Reported infection",
  "severe COVID-19"
)

# PREPARE LITERATURE SNP LIST ---------------------------------------------

lit <- read_excel(f_lit) %>% as.data.table()

# remove severity studies
lit <- lit[!Trait %in% severity_phenos]

# remove covid studies
if (remove_covid) {
  lit <- lit[!Trait %in% covid_phenos]
}


# SNP LOOKUP IN SYMPATH CASE-CONTROL --------------------------------------

proxies <- fread(f_proxy)
d_cc <- load_data(f_cc, qc_filter = filter_qc, parallelization = FALSE)

power <- foreach(snp = unique(lit$SNP)) %do%
  {
    l_snp <- copy(snp)
    if (snp %in% proxies$lit_snp) {
      snp <- proxies[lit_snp == snp, proxy_snp]
    }

    d_tmp <- d_cc[
      markerID == snp,
      .(markerID, chr, pos, effect_allele, other_allele, betaFEM, seFEM, N, maf)
    ]
    if (nrow(d_tmp) == 0) {
      d_tmp <- copy(add_row(d_tmp)) # use copy to prevent warning messages when assigning lit_snp
    }
    d_tmp[, literature_snp := l_snp]
    setcolorder(d_tmp, "literature_snp")

    # calculate power
    if (!is.na(d_tmp$betaFEM)) {
      pow <- genpwr.calc(
        calc = "power",
        model = "logistic",
        N = d_tmp$N,
        MAF = d_tmp$maf,
        Alpha = c(5e-8, 0.05),
        Case.Rate = cr,
        OR = exp(d_tmp$betaFEM),
        Test.Model = "Additive",
        True.Model = "Additive"
      )
      setDT(pow)
      d_tmp <- cbind(
        d_tmp,
        pow[, .(`Power_at_Alpha_5e-08`, Power_at_Alpha_0.05)]
      )
    }
    d_tmp
  }
power <- rbindlist(power, fill = TRUE)
power <- power[!is.na(`Power_at_Alpha_5e-08`) & !is.na(Power_at_Alpha_0.05)]
setorder(power, "Power_at_Alpha_5e-08")

# CALCULATE CUMULATIVE POWER ----------------------------------------------

sum1 <- sum(power$`Power_at_Alpha_5e-08`)
sum2 <- sum(power$Power_at_Alpha_0.05)


# OUTPUT FORMATTING -------------------------------------------------------

power <- add_row(power)
power[.N, literature_snp := "cumulative power"]
power[.N, `Power_at_Alpha_5e-08` := round(sum1, 2)]
power[.N, Power_at_Alpha_0.05 := round(sum2, 2)]

fn_out <- "expeced_number_discovered_variants.xlsx"
if (remove_covid) {
  fn_out <- str_replace(fn_out, ".xlsx", "_covid_removed.xlsx")
}
if (!filter_qc) {
  fn_out <- str_replace(fn_out, ".xlsx", "_unfiltered.xlsx")
}

WriteXLS(
  power,
  paste0(p_power, fn_out),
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
