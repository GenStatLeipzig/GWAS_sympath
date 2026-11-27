# HEADER -----------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 04.11.2026
#
# Script Description: Create Forest plots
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

loci <- fread(paste0(p_locusdef, fn_locusdef), dec = ",")
max.cores <- 40
plot_all_phenotypes <- FALSE # if TRUE all associated phenotypes are plotted instead of only the best associated phenotype

# match old pehno names
new_phenonames <- c(
  death_icu = "anyEP",
  death = "death_28",
  sofa_d0 = "sofa_d0",
  sofa_d0_d4 = "worst_sofa_d0_4"
)

# DEFINE PROCEDURE --------------------------------------------------------

plot_forest <- function(r) {
  region_id <- loci[r, region]
  cytoband <- loci[r, cytoband]
  snp <- loci[r, markerID]

  if (plot_all_phenotypes) {
    phenotypes <- str_split(loci[r, phenotypes_in_region], " \\| ")[[1]]
  } else {
    phenotypes <- loci[r, top_phenotype]
  }

  for (phenotype in phenotypes) {
    old_pheno <- new_phenonames[phenotype]
    fl_gwas <- list.files(
      p_mamba_prep,
      pattern = paste0("\\.", old_pheno, "\\.")
    )

    # single study gwas data
    d <- foreach(infile = fl_gwas) %do%
      {
        tmp <- fread(paste0(p_mamba_prep, infile))
        tmp <- tmp[ID == loci[r, plinkID]]
        tmp[, study := str_split_i(infile, "\\.", 1)]
        tmp
      }
    d <- rbindlist(d)
    setorder(d, OBS_CT)

    # meta analysis (FEM)
    meta <- rma(yi = d$BETA, sei = d$SE, method = "FE")
    d_meta <- data.table(
      BETA = as.numeric(meta$beta),
      SE = meta$se,
      L95 = meta$ci.lb,
      U95 = meta$ci.ub,
      P = meta$pval,
      OBS_CT = sum(d$OBS_CT),
      study = "Meta analysis (FEM)"
    )

    # meta analysis (REM)
    meta <- rma(yi = d$BETA, sei = d$SE, method = "REML")
    d_meta_rem <- data.table(
      BETA = as.numeric(meta$beta),
      SE = meta$se,
      L95 = meta$ci.lb,
      U95 = meta$ci.ub,
      P = meta$pval,
      OBS_CT = sum(d$OBS_CT),
      study = "Meta analysis (REM)"
    )
    d <- rbind(d, d_meta, fill = TRUE)
    d <- rbind(d, d_meta_rem, fill = TRUE)

    # combined gwas data
    f_c <- list.files(
      paste0(p_data, "plink_output/"),
      pattern = paste0("^progress\\.", old_pheno, "\\."),
      full.names = TRUE
    )
    stopifnot(length(f_c) == 1)
    d_c <- fread(f_c)
    d_c <- d_c[ID == loci[r, plinkID]]
    d_c[, study := "Joint analysis"]
    setnames(d_c, c("#CHROM", "POS"), c("chr", "bp"))

    d <- rbind(d, d_c, fill = TRUE)

    plot_data <- data.frame(
      mean = d$BETA,
      lower = d$L95,
      upper = d$U95,
      study = d$study,
      N = d$OBS_CT,
      is.summary = c(rep(FALSE, nrow(d) - 3), TRUE, TRUE, TRUE)
    )

    header <- data.frame(
      mean = NA,
      lower = NA,
      upper = NA,
      study = "Study",
      N = "N",
      is.summary = T
    )
    plot_data <- rbind(header, plot_data)

    pdf(
      paste0(
        p_mamba,
        "forest_plots/forest_plots_region_",
        region_id,
        "_",
        phenotype,
        ".pdf"
      ),
      width = 7,
      height = 5
    )
    plot <- forestplot(
      plot_data,
      labeltext = c(study, N),

      title = str_glue(
        "{snp}\nLocus: {region_id}-{cytoband}, phenotype: {phenotype}"
      ),
      xlab = "Effect",
      is.summary = is.summary,
      new_page = FALSE,
      lwd.zero = 3,
      col = fpColors(lines = "black")
    )
    print(plot)
    dev.off()
  }
}


# PARALLLEL PROCESSING ----------------------------------------------------

directory <- paste0(p_mamba, "forest_plots/")
if (!dir.exists(directory)) {
  dir.create(directory)
}

future::plan(multisession, workers = min(max.cores, nrow(loci)))
result <- foreach(r = c(1:nrow(loci))) %dofuture%
  {
    plot_forest(r)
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
