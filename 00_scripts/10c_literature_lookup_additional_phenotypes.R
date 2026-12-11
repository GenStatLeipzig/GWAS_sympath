# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 08.12.2026
#
# Script Description: Lookup of GWAS catalog variants for phenotypes
# with a broarder connection to pneumonia
#
#
# Notes:
# Run in Rstudio, because access token can not be read directly from console
#

# INIT --------------------------------------------------------------------

rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

# VARIABLES ---------------------------------------------------------------

f_lit <- paste0(p_lit_lookup_add, "literature_variants_add.xlsx")
p_out <- p_lit_lookup_add

determine_proxies <- FALSE # new lookup of proxy snps, if false, load from file
if (determine_proxies) {
  api_token <- readline("LDlink access token: ")
}

# LOAD DATA ---------------------------------------------------------------
lit <- read_excel(f_lit) %>% as.data.table()

# load severity phenotypes
fl <- list.files(p_data, "GWAS_")

future::plan(multisession, workers = length(fl))
d <- foreach(infile = fl) %dofuture%
  {
    d_tmp <- load_data(paste0(p_data, infile), qc_filter = FALSE)
  }
future::plan(sequential)
names(d) <- str_match(fl, "^GWAS_([^-]+)-\\d")[, 2]


# DETERMINE TAG SNPS ------------------------------------------------------
# for literature snps not directly in our summary stats, find a SNP in strong LD
# to lit. snp that is present
# use the cc gwas for proxy selection

# collect missing SNPs
d_tmp <- d[["cc"]]
mismatch <- lit$SNP[!lit$SNP %in% d_tmp$markerID]

if (determine_proxies) {
  proxies <- c()
  for (snp in mismatch) {
    proxy <- LDlinkR::LDproxy(snp, pop = "CEU", token = api_token)
    if (str_detect(proxy[1, 1], "error")) {
      proxies[snp] <- NA
      next
    }

    setDT(proxy)
    proxy <- proxy[R2 > 0.3]
    setorder(proxy, -R2)

    proxy <- proxy[RS_Number %in% d_tmp$markerID, RS_Number]

    if (length(proxy) > 0) {
      proxies[snp] <- proxy[1]
    } else {
      proxies[snp] <- NA
    }
  }

  # save proxy list
  proxies_save <- data.table(lit_snp = names(proxies), proxy_snp = proxies)

  fwrite(
    proxies_save,
    paste0(p_out, "proxy_snps.csv"),
    row.names = FALSE,
    quote = FALSE,
    sep = ";",
    dec = ","
  )
} else {
  proxies_save <- fread(paste0(p_out, "proxy_snps.csv"))
  proxies <- proxies_save$proxy_snp
  names(proxies) <- proxies_save$lit_snp
  proxies[proxies == ""] <- NA
}


# LOOKUP -----------------------------------------------------------------

res <- foreach(snp = unique(lit$SNP)) %do%
  {
    lit_snp <- copy(snp)

    if (snp %in% names(proxies)) {
      snp <- proxies[snp]
    }

    res_tmp <- foreach(pheno = names(d)) %do%
      {
        d_tmp <- d[[pheno]][markerID == snp]
        d_tmp[, phenotype := pheno]
        if (nrow(d_tmp) == 0) {
          d_tmp <- copy(add_row(d_tmp)) # use copy to prevent warning messages when assigning lit_snp
        }
        d_tmp[, literature_snp := lit_snp]
        setcolorder(d_tmp, c("literature_snp", "markerID", "phenotype"))
        d_tmp
      }
    res_tmp <- rbindlist(res_tmp)
    res_tmp
  }
res <- rbindlist(res)
setorder(res, pFEM, na.last = TRUE)

WriteXLS(
  res,
  paste0(p_out, "lookup_additional_phenotypes.xlsx"),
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
