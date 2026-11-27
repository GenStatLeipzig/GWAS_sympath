# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2024-10-25
#
# Script Description: Perform colocalization analysis for loci where mutiple traits are associated.
#
#
# Notes: Each additionally associated phenotype is compared with the top phenotype
#
#

# INIT --------------------------------------------------------------------

rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
source("00_scripts/helper_scripts/perform_coloc.R")
setwd(p_project)

# VARIABLES ---------------------------------------------------------------

# fn_locusdef = "" # overwrite setting if not the default locusdef file should be used

fn_out <- "coloc_traits.csv"

visualization_only <- FALSE # only visualize results without performing coloc again

# define column names of present data.table (as value)
col_names <- c(
  pvalues = "pFEM",
  N = "N",
  MAF = "maf",
  beta = "betaFEM",
  varbeta = "seFEM",
  snp = "markerID",
  position = "pos"
)
hypo_cols <- c("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf") # column names for the coloc hypotheses, usually unchanged

pheno_types <- c(
  "cc" = "cc",
  "death_icu" = "cc",
  "death" = "cc",
  "sofa_d0" = "quant",
  "sofa_all" = "quant",
  "sofa_d0_d4" = "quant"
)

# FUNCTIONS ---------------------------------------------------------------

perform_coloc_if_multiple_traits <- function(r) {
  all_phenos <- str_split(
    loci[r, phenotypes_in_region],
    " \\| ",
    simplify = TRUE
  )
  secondary_phenos <- setdiff(all_phenos, loci[r, top_phenotype])

  if (length(secondary_phenos) > 0) {
    # data for top trait
    f1 <- list.files(
      p_data,
      pattern = str_glue("GWAS_{loci[r, top_phenotype]}-.*\\.tsv\\.gz$"),
      full.names = TRUE
    )
    d1 <- load_data(f1, parallelization = FALSE)
    d1 <- d1[
      chr == loci[r, chr] &
        pos >= loci[r, region_start] &
        pos <= loci[r, region_end]
    ]
    setorder(d1, pos, markerID)
    coloc_results <- foreach(sec_pheno = secondary_phenos) %do%
      {
        f2 <- list.files(
          p_data,
          pattern = str_glue("GWAS_{sec_pheno}-.*\\.tsv\\.gz$"),
          full.names = TRUE
        )
        d2 <- load_data(f2, parallelization = FALSE)
        d2 <- d2[
          chr == loci[r, chr] &
            pos >= loci[r, region_start] &
            pos <= loci[r, region_end]
        ]
        setorder(d2, pos, markerID)
        coloc_result <- perform_coloc(
          d1,
          d2,
          col_names = col_names,
          type1 = pheno_types[loci[r, top_phenotype]],
          type2 = pheno_types[sec_pheno],
          calculate_varbeta = TRUE
        )

        description <- data.table(
          locus_id = loci[r, region],
          locus = loci[r, cytoband],
          top_phenotype = loci[r, top_phenotype],
          secondary_phenotype = sec_pheno
        )
        coloc_result <- cbind(description, coloc_result)
        coloc_result
      }
    coloc_results <- rbindlist(coloc_results)
    return(coloc_results)
  } else {
    description <- data.table(
      locus_id = loci[r, region],
      locus = loci[r, cytoband],
      top_phenotype = loci[r, top_phenotype]
    )
    return(description)
  }
}

get_first_position <- function(v) {
  ids <- unique(v)
  indices <- foreach(id = ids, .combine = c) %do%
    {
      min(which(v == id))
    }
  names(indices) <- ids
  return(indices)
}

# PROCESSING --------------------------------------------------------------

if (!visualization_only) {
  directory <- p_coloc_traits
  if (!dir.exists(directory)) {
    dir.create(directory)
  }

  loci <- fread(paste0(p_locusdef, fn_locusdef), dec = ",")

  result <- foreach(r = 1:nrow(loci)) %do%
    {
      perform_coloc_if_multiple_traits(r)
    }
  result <- rbindlist(result, fill = TRUE)
  result[,
    max_support := names(.SD)[max.col(.SD, ties.method = "last")],
    .SDcols = hypo_cols
  ]
  result[,
    above_threshold := do.call(pmax, .SD) > coloc_threshold,
    .SDcols = hypo_cols
  ]

  fwrite(
    result,
    paste0(p_coloc_traits, fn_out),
    row.names = FALSE,
    quote = FALSE,
    na = "NA",
    sep = ";",
    dec = ","
  )

  WriteXLS(
    result,
    paste0(p_coloc_traits, str_replace_all(fn_out, "\\.csv$", ".xlsx")),
    AdjWidth = TRUE,
    AutoFilter = TRUE,
    BoldHeaderRow = TRUE,
    na = "NA"
  )
}

# VISUALIZATION -----------------------------------------------------------
d <- fread(paste0(p_coloc_traits, fn_out), dec = ",")

plot_data <- as.matrix(d[, ..hypo_cols])
rownames(plot_data) <- str_glue(
  "{d[['locus_id']]}: {d[['locus']]}\n {d[['top_phenotype']]}~{d[['secondary_phenotype']]}"
)
plot_data <- t(plot_data)

pdf(
  paste0(p_coloc_traits, str_replace_all(fn_out, "\\.csv$", ".pdf")),
  height = 8,
  width = 15
)
pheatmap(
  plot_data,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = nord("frost", 10, reverse = FALSE),
  display_numbers = TRUE,
  number_color = ifelse(plot_data < 0.5, "black", "white"),
  gaps_col = get_first_position(d$locus_id) - 1
)
dev.off()

# END ---------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

# sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
