#### source file for investigation of pneumonia ####

# Working directory -------------------------------------------------------

p_project <- ""

# QC parameter ------------------------------------------------------------

p_filter <- 5e-8
p_sug_filter <- 1e-6
info_filter <- 0.8
maf_filter <- 0.01

coloc_threshold <- 0.8

# Tools -------------------------------------------------------------------

# TODO replace with appropriate paths
gctaCall <- "PATH/gcta/gcta_1.92.0beta3/gcta_1.92.0beta3/gcta64"
p_plink <- "" # sample reference for COJO, here we used a reference based on LIFE-Adult
p_plink_exe <- "PATH/plink2.0/20241124/plink2_linux_x86_64_20241124/plink2" # plink executable file
p_plink_1.9_exe <- "PATH/plink1.9/vs26819_stable_beta_7_11/plink_linux_x86_64_20250819/plink" # used for mergin that is not yet implemented in plink 2.0
p_shapeit_exe <- "PATH/shapeit/bin/shapeit"
f_rsid <- "PATH/regenie/rsids-v154-hg19.tsv.gz" # rsid data
basicpath <- ""

# Common paths/variables --------------------------------------------------

f_geno <- "" # common imputation of progress and life
f_1kg <- "" # 1000Genomes genotypes used in PCA plot

# data
p_sample <- "_data/samplefiles/"
p_data <- "01_sumstats/"

# qc
p_meta_stats <- "02_lambda_qq_mh/"
p_qq <- paste0(p_meta_stats, "qq/")
p_mh <- paste0(p_meta_stats, "mh/")

# locus definition
p_locusdef <- "03_locusdef/"
fn_locusdef <- "locus_definition.csv"

# ra plots
p_ra_forest <- "04_ra_plots/"
fn_ldreference <- "" # LD reference for RA plots
ra_plot_function <- "helper_scripts/RegAssocPlot_hg19_EnsemblGenes_noBROAD_9.11_variablegengroesse.R" # Internal helper scripts
get_cytoband_function <- "helper_scripts/getCytoPos_003.R" # Internal helper scripts

# coloc
p_coloc_traits <- "05_coloc/"

# cojo
p_cojo <- "06_cojo/"
p_cojo_input <- paste0(p_cojo, "input/")
p_cojo_output <- paste0(p_cojo, "output/")

# credible set definition & annotation
p_cs_annot <- "07_credible_set_annotation/"
p_cs_def <- paste0(p_cs_annot, "credible_sets/")
p_cs_annot_input <- paste0(p_cs_annot, "annotation_input/")
p_cs_annot_output <- paste0(p_cs_annot, "annotation_output/")

p_susie <- p_cs_annot # overwrite susie with cs paths
p_susie_ld <- paste0(p_susie, "ld_susie/")
p_susie_out <- p_cs_def

# annotation pipeline
p_pipeline_scripts <- "00_scripts/pipeline_scripts/"
p_pipeline_csannot <- paste0(p_pipeline_scripts, "cs_annotation/")
p_pipeline_templates <- paste0(p_pipeline_scripts, "templates/")

# heritability
p_heritability <- "08_heritability/"
p_heritability_sumstats_raw <- paste0(p_heritability, "sumstats_raw/")
p_heritability_sumstats_formatted <- paste0(
  p_heritability,
  "sumstats_formatted/"
)
p_heritability_results <- paste0(p_heritability, "ldsc_output/")

# eQTL colocalisation

p_coloc_qtl <- "09_eqtl_coloc/"

# lookup of literature index variants
p_lit_lookup <- "10_literature_lookup/"
p_lit_lookup_add <- paste0(p_lit_lookup, "lookup_additional_phenotypes/") # lookup of more distant phenotypes

# clusterplot
p_heatmap <- "11_clusterplot/"

# cytokine gene lookup
p_cyto <- "12_cytokine_lookup/"

# hla imputation
p_hla <- "13_hla/"
p_hla_impu <- "_data/hla_imputation/chr_6/"

# power analysis
p_power <- "14_power/"

# pca plot
p_pca <- "15_pca_plot/"
p_pca_prep <- paste0(p_pca, "prep/")

# mamba
p_mamba <- "16_mamba/"
p_mamba_prep <- paste0(p_mamba, "gwas/")
p_mamba_sample <- paste0(p_mamba_prep, "samplefiles/")

# progress with smoking covar
p_progress_smoker <- paste0(p_mamba, "gwas_progress_smoker/")
fn_progress_smoker_sample <- "progress_smoking.sample"

#  R library and R packages -----------------------------------------------

packages <- c(
  "data.table",
  "parallel",
  "doParallel",
  "foreach",
  "stringr",
  "ggplot2",
  "ggrepel",
  "readxl",
  "gplots",
  "viridis",
  "haven",
  "psych",
  "tibble",
  "CMplot",
  "pheatmap",
  "forestplot",
  "dplyr",
  "purrr",
  "withr",
  "UpSetR",
  "WriteXLS",
  "coloc",
  "nord",
  "memoise",
  "openxlsx2",
  "susieR",
  "ppcor",
  "ggdendro",
  "cowplot",
  "ggpubr",
  "patchwork",
  "gridExtra",
  "circlize",
  "future",
  "doFuture",
  "openxlsx2",
  "RColorBrewer",
  "genpwr",
  "metafor",
  "biomaRt",
  "LDlinkR",
  "scales",
  "ggmagnify",
  "mamba",
  "MendelianRandomization"
)

for (p in packages) {
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}

# options -----------------------------------------------------------------

Sys.umask(mode = "0002") # make files readable for all
# options(error = rlang::entrace)
# options(warnPartialMatchDollar = TRUE)
# options(warnPartialMatchArgs = TRUE)

# helper functions --------------------------------------------------------

table <- function(..., useNA = "ifany") base::table(..., useNA = useNA)

load_data <- function(infile, qc_filter = TRUE, parallelization = TRUE) {
  # filter single studies removes columns listing the summary statistics from invidiual studies
  threads <- ifelse(parallelization, 1, 10)
  d <- fread(infile, nThread = threads)

  if (qc_filter) {
    d <- d[qc_pass == TRUE]
  }
  return(d)
}

vec_compare <- function(v1, v2) {
  d <- data.table(element = unique(sort(c(v1, v2))))
  d[, v1 := element %in% v1]
  d[, v2 := element %in% v2]
  setorder(d, v2, v1, element)
  # print(d)
  return(d)
}

Mode <- function(x, na.rm = FALSE) {
  if (na.rm) {
    x <- x[!is.na(x)]
  }

  ux <- unique(x)
  return(ux[which.max(tabulate(match(x, ux)))])
}
