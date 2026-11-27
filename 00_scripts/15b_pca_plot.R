# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2026-06-01
#
# Script Description: PCA plot comparing Sympath with 1000Genomes populations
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

f_eigenvec <- paste0(p_pca_prep, "sympath_1kg_combined.eigenvec")
samples_sympath <- fread("_data/samplefiles/case_control.sample") # case controll analysis to differentiate life from progress samples

# PREPARE PLOTTING DATA ---------------------------------------------------

d <- fread(f_eigenvec)

# indicates life or progress and ethnicity for 1kg samples
d[str_starts(IID, "EUR"), group := "1000Genomes EUR"]
d[str_starts(IID, "EAS"), group := "1000Genomes EAS"]
d[str_starts(IID, "AFR"), group := "1000Genomes AFR"]
d[
  `#FID` %in% samples_sympath[Case1Control0 == 0, `#FID`],
  group := "LIFE-Adult"
]
d[
  `#FID` %in% samples_sympath[Case1Control0 == 1, `#FID`],
  group := "CAP studies"
]
# d[is.na(group), group := "NA"]
d <- d[!is.na(group)]
setorder(d, group)

group_colors <- c(
  "CAP studies" = "red",
  "LIFE-Adult" = "blue",
  # "NA" = "black",
  "1000Genomes EUR" = "lightblue",
  "1000Genomes EAS" = "coral",
  "1000Genomes AFR" = "green"
)

group_alpha <- c(
  "CAP studies" = 0.2,
  "LIFE-Adult" = 0.2,
  # "NA" = 0,
  "1000Genomes EUR" = 1,
  "1000Genomes EAS" = 1,
  "1000Genomes AFR" = 1
)


# PLOTTING ALL ETHNICITIES ------------------------------------------------

ggplot(data = d, aes(x = PC1, y = PC2, colour = group, alpha = group)) +
  geom_point() +
  scale_colour_manual(values = group_colors) +
  scale_alpha_manual(values = group_alpha)

ggsave(paste0(p_pca, "pca_all_ethnicities.pdf"))

# PLOTTING EUROPEANS ONLY -------------------------------------------------

ggplot(
  data = d[!group %in% c("1000Genomes EAS", "1000Genomes AFR")],
  aes(x = PC1, y = PC2, colour = group)
) +
  geom_point() +
  scale_colour_manual(values = group_colors)


ggsave(paste0(p_pca, "pca_eur.pdf"))

# COMBINED PLOT WITH INSET ------------------------------------------------

ggplot(data = d, aes(x = PC1, y = PC2, colour = group, alpha = group)) +
  geom_point() +
  scale_colour_manual(values = group_colors) +
  scale_alpha_manual(values = group_alpha) +
  geom_magnify(
    from = c(xmin = -0.005, xmax = 0.0025, ymin = -0.005, ymax = 0.005),
    to = c(xmin = 0.02, xmax = 0.035, ymin = -0.04, ymax = -0.02),
    aspect = "fixed"
  )

ggsave(paste0(p_pca, "pca_publication.pdf"))


# END ---------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

# sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
