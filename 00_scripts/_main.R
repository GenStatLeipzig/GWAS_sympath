# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2024-11-07
#
# Script Description: Main analysis file.
#
#
# Notes:
# Run the analysis scripts in the specified order
# Only run one cell at a time to make sure output is produced

# INIT --------------------------------------------------------------------
rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

# QC OVERVIEW -------------------------------------------------------------

source("00_scripts/02a_lambda_qcstats.R")
source("00_scripts/02b_qq.R")
source("00_scripts/02c_mh.R")
source("00_scripts/02d_sample_size.R")

# LOCUS DEFINITION --------------------------------------------------------

source("00_scripts/03a_locus_definition.R")
source("00_scripts/03b_format_loci.R")

# RA PLOTS ----------------------------------------------------------------

source("00_scripts/04_ra_plots.R")

# COLOC -------------------------------------------------------------------

source("00_scripts/05_coloc_traits.R")

# COJO --------------------------------------------------------------------

source("00_scripts/06a_cojo_slct.R")
source("00_scripts/06b_cojo_results.R")

# CREDIBLE SET DEFINITION -------------------------------------------------

source("00_scripts/07_credible_set_definition_susie.R") # Note that scripts for the bioinformatic annotation will not be provided

# HERITABILITY ------------------------------------------------------------

source("00_scripts/08a_ldsc_preparation.R")
system(paste0("cd ", p_project, " && ./", p_heritability, "munge_command.sh"))
source("00_scripts/08b_create_ldsr_commands.R")
system(paste0("cd ", p_project, " && ./", p_heritability, "ldsr_command.sh"))
source("00_scripts/08c_collect_heritability.R")

# EQTL COLOCALISATION -----------------------------------------------------

source("00_scripts/09_coloc_gtex.R")

# COMPARISON WITH LITERATURE ----------------------------------------------

source("00_scripts/10a_literature_lookup.R")
source("00_scripts/10b_prepare_additional_phenos.R")
source("00_scripts/10c_literature_lookup_additional_phenotypes.R")
source("00_scripts/10d_summary_lookup_add.R")

# FIGURES -----------------------------------------------------------------

source("00_scripts//02e_circosplot_publication.R") # needs candidate genes, therefore executed later
source("00_scripts/11_cluster_figure.R")

# pca plot
source("00_scripts/15a_calculate_pca.R")
source("00_scripts/15b_pca_plot.R")

# GENE BASED ASSOCIATION TESTING ------------------------------------------

source("00_scripts/12_cytokine_lookup.R")

# HLA ASSOCIATION TESTING -------------------------------------------------

source("00_scripts/13a_hla_association.R")
source("00_scripts/13b_hla_assoc_summary.R")


# POWER ANALYSIS ----------------------------------------------------------

source("00_scripts/14a_power_comparison_studysize.R")
source("00_scripts/14b_power_expected_variants.R")


# PCA PLOT ---------------------------------------------------------------

source("00_scripts/15a_calculate_pca.R")
source("00_scripts/15b_pca_plot.R")


# ANALYSES OF ROBOUSTNESS ------------------------------------------------

source("00_scripts/16a_single_study_gwas.R")
source("00_scripts/16b_pruning.R")
source("00_scripts/16c_mamba.R")
source("00_scripts/16d_forest_plots.R")
source("00_scripts/16e_sensitivity_progress.R")
source("00_scripts/16f_progress_smoking.R")
source("00_scripts/16g_progress_smoking_summary.R")

# END ---------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

# sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
