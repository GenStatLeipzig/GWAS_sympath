# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2024-10-21
#
# Script Description: Plot a manhattan plot for each phenotype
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

fl <- list.files(p_data, "\\.tsv\\.gz$")

max.cores <- 9

# FUNCTIONS ---------------------------------------------------------------

mh_plot <- function(infile) {
  d <- load_data(paste0(p_data, infile), parallelization = TRUE)
  pheno <- str_match(infile, "^GWAS_([^-]+)-\\d")[, 2]
  d <- d[, c("markerID", "chr", "pos", "pFEM")]

  png(
    paste0(
      p_mh,
      str_glue("MH_plot_{pheno}.png")
    ),
    width = 18,
    height = 7,
    units = "in",
    res = 300
  )

  CMplot(
    d,
    type = "p",
    plot.type = "m",
    col = c("grey30", "grey60"),
    signal.cex = 0.4,
    signal.col = "red",
    LOG10 = TRUE,
    threshold = 5e-8,
    dpi = 300,
    file.output = FALSE,
    verbose = FALSE,
    chr.labels.angle = 90,
    width = 15,
    height = 5,
    cex = c(0.4, 0.4),
    main = pheno
  )

  dev.off()
}


# PROCESSING --------------------------------------------------------------

directory <- p_mh
if (!dir.exists(directory)) {
  dir.create(directory)
}

n.cores <- min(max.cores, length(fl))
my.cluster <- parallel::makeCluster(n.cores, type = "PSOCK")
tmp_out <- clusterCall(my.cluster, function(x) .libPaths(x), .libPaths())
doParallel::registerDoParallel(cl = my.cluster)
result <- foreach(infile = fl, .packages = loadedNamespaces()) %dopar%
  {
    mh_plot(infile)
  }
parallel::stopCluster(cl = my.cluster)


# END ---------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

# sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
