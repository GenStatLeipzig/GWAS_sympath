# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2024-10-22
#
# Script Description: Extract the numbers of significant SNPs for each locus.
# Cytoband is added and a filtered file with only supported loci created.
#
#
# Notes:
# Additionally the number of loci is added across all associated phenotypes
# SNPs genome-wide significant across multiple phenotypes are counted as one (i.e.
# only the number of unique SNPs is considered)
#
# Support filter is set if no other variant besides the index snp reaches
# at lest suggestive significance in the top phenotype

# INIT --------------------------------------------------------------------
rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
source(get_cytoband_function)
setwd(p_project)

# VARIABLES ---------------------------------------------------------------

fn_locusdef_raw <- "locus_definition_raw.csv"
fl <- list.files(p_data, "\\.tsv\\.gz$")

filter_support <- FALSE # filter for loci with at least one suggestive neighbour

max.cores <- 30

# columns and order to keep for cleaned locus file
keep_cols <- c(
  "region",
  "cytoband",
  "markerID",
  "chr",
  "pos",
  "effect_allele",
  "other_allele",
  "top_phenotype",
  "pFEM",
  "betaFEM",
  "seFEM",
  "N",
  "eaf",
  "maf",
  "impuqual",
  "phenotypes_in_region",
  "n_gw_snps_all_phenos",
  "plinkID",
  "region_start",
  "region_end"
)

# columns to round and corresponding precision
rounding_cols <- c("betaFEM", "seFEM", "eaf", "maf", "impuqual")
precision <- 4

# LOAD DATA ---------------------------------------------------------------
message("\n--------------------------\n")
message("Load data...\n")
loci <- fread(paste0(p_locusdef, fn_locusdef_raw), dec = ",")

phenos <- str_match(fl, "^GWAS_([^-]+)-\\d")[, 2]

n.cores <- min(max.cores, length(fl))
my.cluster <- parallel::makeCluster(n.cores, type = "PSOCK")
tmp_out <- clusterCall(my.cluster, function(x) .libPaths(x), .libPaths())
doParallel::registerDoParallel(cl = my.cluster)
d <- foreach(infile = fl, .packages = loadedNamespaces()) %dopar%
  {
    load_data(paste0(p_data, infile))
  }
parallel::stopCluster(cl = my.cluster)
names(d) <- phenos


# EXTRACT SNP NUMBERS -----------------------------------------------------
message("\n--------------------------\n")
message("Extracting SNP count...\n")
for (r in 1:nrow(loci)) {
  # extract number of gwsig and suggestive SNPs for the top phenotype
  d_locus <- d[[loci[r, top_phenotype]]]
  d_locus <- d_locus[
    chr == loci[r, chr] &
      pos >= loci[r, region_start] &
      pos <= loci[r, region_end]
  ]
  loci[r, n_gw_snps_top_pheno := d_locus[pFEM < p_filter, .N]]
  loci[
    r,
    n_sug_snps_top_pheno := d_locus[pFEM >= p_filter & pFEM < p_sug_filter, .N]
  ]

  # extract number of gw sig SNPs across all phenotypes
  locus_phenos <- str_split(loci[r, phenotypes_in_region], " \\| ")[[1]]
  gw_snps <- foreach(pheno = locus_phenos) %do%
    {
      d_locus <- d[[pheno]]
      d_locus <- d_locus[
        chr == loci[r, chr] &
          pos >= loci[r, region_start] &
          pos <= loci[r, region_end]
      ]
      snps <- d_locus[pFEM < p_filter, markerID]
      snps
    }
  gw_snps <- unlist(gw_snps)
  gw_snps <- unique(gw_snps)
  loci[r, n_gw_snps_all_phenos := length(gw_snps)]
}

# define support filter
loci[,
  supported := ifelse(
    n_gw_snps_top_pheno + n_sug_snps_top_pheno > 1,
    TRUE,
    FALSE
  )
]


# EXTRACT CYTOBAND --------------------------------------------------------

loci[, cytoband := map2(chr, pos, ~ getCytoPoshg19(.x, .y, silent = TRUE))]


# CREATE FILTERED LOCUS TABLE ---------------------------------------------
if (filter_support) {
  loci_cleaned <- loci[supported == TRUE]
} else {
  loci_cleaned <- copy(loci)
}

loci_cleaned[, region := 1:nrow(loci_cleaned)]

loci_cleaned[,
  c(rounding_cols) := map(.SD, ~ round(.x, precision)),
  .SDcols = rounding_cols
]
loci_cleaned <- loci_cleaned[, ..keep_cols]


# OUTPUT ------------------------------------------------------------------

fwrite(
  loci,
  file = paste0(p_locusdef, fn_locusdef_raw),
  col.names = T,
  row.names = F,
  quote = F,
  sep = ";",
  dec = ","
)

fwrite(
  loci_cleaned,
  file = paste0(p_locusdef, fn_locusdef),
  col.names = T,
  row.names = F,
  quote = F,
  sep = ";",
  dec = ","
)

WriteXLS(
  loci_cleaned,
  paste0(p_locusdef, str_replace(fn_locusdef, "\\.csv$", "\\.xlsx")),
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
