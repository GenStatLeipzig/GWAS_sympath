# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2026-04-08
#
# Script Description: Make a gene-wide analysis for cytokine genes.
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

p_out_tmp <- paste0(p_cyto, "single_genes/") # folder for single genes results
fn_out <- "cytokine_lookup.xlsx"


f_cyto <- "_data/cytokine_list.xlsx" # list of 133 cytokine genes with immune function taken from https://doi.org/10.1093/nar/gky787

extract_pos <- FALSE # set to TRUE to extract gene positions from ensembl
fn_cyto_genes <- "cytokine_genes.csv" # save cyto positions

window <- 500 # number of bp up- and downstream of gene that should be investigated

fl <- list.files(p_data, ".tsv.gz")

max.cores <- 30

walk(
  c(p_cyto),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)

gw_sig_threshold <- 5e-8
sug_sig_threshold <- 1e-6


# PREPARE GENE DATA -------------------------------------------------------

walk(
  c(p_cyto, p_out_tmp),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)

if (extract_pos) {
  cyto_symbols <- read_excel(f_cyto) %>% as.data.table()
  cyto_symbols <- cyto_symbols[, `HGNC symbol`] %>% unique()

  ensembl <- useMart(
    "ensembl",
    host = "https://grch37.ensembl.org",
    dataset = "hsapiens_gene_ensembl"
  )
  gene_coords <- getBM(
    attributes = c(
      "ensembl_gene_id",
      "hgnc_symbol",
      "chromosome_name",
      "start_position",
      "end_position"
    ),
    # filters = "hgnc_symbol",
    # values = g,
    mart = ensembl
  )
  setDT(gene_coords)
  cyto <- gene_coords[hgnc_symbol %in% cyto_symbols]

  # filtering of duplicated entries
  cyto <- cyto[str_detect(chromosome_name, "^\\d\\d?$")]

  fwrite(
    cyto,
    paste0(p_cyto, fn_cyto_genes),
    row.names = FALSE,
    quote = FALSE,
    sep = ";",
    dec = ","
  )
}

cyto <- fread(paste0(p_cyto, fn_cyto_genes))
setorder(cyto, "chromosome_name", "start_position")

# prepare lookup region based on window (+/- window size from start site)
cyto[, start := start_position - window]
cyto[, end := end_position + window]


# LOAD SUMSTATS -----------------------------------------------------------

future::plan(multisession, workers = min(max.cores, length(fl)))
d <- foreach(infile = fl) %dofuture%
  {
    d_tmp <- load_data(paste0(p_data, infile))
    d_tmp
  }
future::plan(sequential)

names(d) <- str_match(fl, "^GWAS_([^-]+)-\\d")[, 2]


# LOOKUP ------------------------------------------------------------------

res <- foreach(r = 1:nrow(cyto)) %do%
  {
    d_gene <- cyto[r]
    d_snps <- foreach(p = names(d)) %do%
      {
        d_tmp <- d[[p]][
          chr == d_gene$chr & pos >= d_gene$start & pos <= d_gene$end
        ]
        d_tmp[, phenotype := p]
        d_tmp[, gene := d_gene$hgnc_symbol]
        d_tmp[, ensembl_id := d_gene$ensembl_gene_id]
        d_tmp[, gene_chr := d_gene$chromosome_name]
        d_tmp[, gene_start := d_gene$start_position]
        d_tmp[, gene_end := d_gene$end_position]
        d_tmp
      }
    d_snps <- rbindlist(d_snps)

    setcolorder(
      d_snps,
      c(
        "gene",
        "ensembl_id",
        "gene_start",
        "gene_end",
        "phenotype",
        "markerID",
        "chr",
        "pos",
        "effect_allele",
        "other_allele",
        "pFEM",
        "betaFEM",
        "seFEM",
        "N",
        "eaf",
        "maf",
        "impuqual"
      )
    )

    d_snps[, gw_sig := pFEM < gw_sig_threshold]
    d_snps[, sug_sig := pFEM < sug_sig_threshold]

    fwrite(
      d_snps,
      paste0(
        p_out_tmp,
        str_replace_all(fn_out, ".xlsx", paste0("_", d_gene$hgnc_symbol)),
        ".csv"
      ),
      row.names = FALSE,
      quote = FALSE,
      sep = ";",
      dec = ","
    )

    d_snps
  }
res <- rbindlist(res)
setorder(res, pFEM)

# hierachical correction

WriteXLS(
  res,
  paste0(p_cyto, fn_out),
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
