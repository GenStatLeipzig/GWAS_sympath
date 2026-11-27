# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2024-07-16
#
# Script Description: eQTL-Coloc based on GTEx data
#
#
# Notes: Analyse all genes in a 250kb window around the index variant are also analysed.
# For all genes, all tissues will be analysed.
#
# TODO Use server with sufficient RAM (~200GB)
#
# Performs COLOC between associations and eQTLs to check whether
# observed signals can further influence the expression of other genes.
# For each locus, genes are selected when the index SNP is in LD (r^2 > 0.3) with
# eQTLs from GTEx or the gene is in a 250kb window around the index variant.
# All available tissues will be tested.
# TODO some Ensemble IDs have to be checked manually (marked in gene table)

# General workflow:
# 1. Create list of genes regulated by variants in LD with index variants + near genes
# 2. Select Data of sterol trait associations and gene expression associations
# 3. Apply QC criteria, filter for respective gene, find overlap between sterol and GE snp set
# 4. Perform COLOC

# INIT --------------------------------------------------------------------

rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

# VARIABLES ---------------------------------------------------------------

# qtl files
p_gtx <- "PATH/2007_GTEx_v8/" # Use V8 until data for V10 is downloaded
tissues_complete <- list.files(
  p_gtx,
  "GTEx_Analysis_v8_QTLs_GTEx_Analysis_v8_eQTL_all_associations_.*\\.allpairs.txt.gz"
)
tissues_complete <- str_match(
  tissues_complete,
  "all_associations_(.*)\\.allpairs.txt.gz$"
)[, 2]

# limit tissues to investigate
# This is recommended as performing COLOC across ass tissues is time intensive (~16h for 10 loci)
# set variable to NULL if all tissues should be analysed
tissues_to_investigate <- NULL

if (!is.null(tissues_to_investigate)) {
  stopifnot(all(tissues_to_investigate %in% tissues_complete))
  tissues_complete <- tissues_to_investigate
}

# gene ids
f_gene_id_conversion <- paste0("_data/hgnc_031126.txt") # custom hgnc download to convert gene symbol to ensembl ID (downloaded on 11.3.2026, 16:58)
gene_id_conv <- fread(f_gene_id_conversion)
custom_assignment <- c() # manual assignment for genes that could not be matched uniquely to EnsemblID (see manual decision column in gene_table)

# functional annotation
p_annotation <- paste0(p_cs_annot_output, "synopsis/topliste_tabdelim/") # raw output from the credible set annotation in tsv format

max.cores <- 40

# locus summary
loci <- fread(paste0(p_locusdef, fn_locusdef), dec = ",")

# general settings
log_file <- paste0(p_coloc_qtl, "log_gtex_progress.txt")
f_out <- "eqtl_gtex_all_tissues.xlsx"

qtl_maf_filter <- 0.01
coloc_min_snps <- 50 # minimal number of SNPs to be present for a reliable coloc test
# coloc_threshold <- 0.8 # needed support for H4 to be accepted as colocalization, uncomment if overwriting of default value (in 00_source.R) is wanted

pheno_types <- c(
  "cc" = "cc",
  "death_icu" = "cc",
  "death" = "cc",
  "sofa_d0" = "quant",
  "sofa_all" = "quant",
  "sofa_d0_d4" = "quant"
)

# FUNCTIONS ---------------------------------------------------------------

list_eqtl_genes <- function(r) {
  region_id <- loci[r, region]
  index_snp <- loci[r, markerID]

  # select proximate genes
  f_anno <- list.files(
    p_annotation,
    pattern = str_glue("proximate_genes.*_region_{region_id}_.*\\.txt$"), # replace : for non rsIDs to match file name
    full.names = T
  )
  stopifnot(length(f_anno) == 1)
  anno <- fread(f_anno)
  genes1 <- anno$genename %>% unique()

  # extract genes linked though eQTLs
  f_anno <- list.files(
    p_annotation,
    pattern = str_glue("eqtlinfo.*_region_{region_id}_.*\\.txt$"),
    full.names = T
  )
  stopifnot(length(f_anno) == 1)
  anno <- fread(f_anno)

  genes <- anno[
    `cistrans` == "cis" &
      study == "GTEx_V8",
    genesymbol
  ] %>%
    unique()
  genes <- data.table(genesymbol = c(genes1, genes))
  genes <- unique(genes)
  genes <- genes[genesymbol != ""]

  if (length(genes) == 0) {
    return()
  }

  # Ensembl ID for each gene (start by direct match of gene symbol than search for
  # aliases if none found)
  for (g in 1:nrow(genes)) {
    ensblID <- gene_id_conv[
      `Approved symbol` == genes[g, genesymbol],
      `Ensembl gene ID`
    ]
    if (genes[g, genesymbol] %in% names(custom_assignment)) {
      ensblID <- custom_assignment[genes[g, genesymbol]]
    }
    if (length(ensblID) == 0) {
      ensblID <- gene_id_conv[
        str_detect(`Previous symbols`, genes[g, genesymbol]),
        `Ensembl gene ID`
      ]
    }
    if (length(ensblID) == 0) {
      ensblID <- gene_id_conv[
        str_detect(`Alias symbols`, genes[g, genesymbol]),
        `Ensembl gene ID`
      ]
    }
    if (length(ensblID) == 0) {
      ensblID <- "NA"
    }
    if (length(ensblID) > 1) {
      ensblID <- paste(ensblID, collapse = "|")
      genes[g, ensemblID := ensblID]
      genes[g, manual_decision := T] # mark if a manual descion about the ID is needed
    } else {
      genes[g, ensemblID := ensblID]
      genes[g, manual_decision := F]
    }
  }

  # add locus data
  genes[, region := region_id]
  genes[, cytoband := loci[r, cytoband]]
  genes[, snp := index_snp]
  genes[, chr := loci[r, chr]]
  genes[, start := loci[r, region_start]]
  genes[, end := loci[r, region_end]]
  genes[, beta_sterols := loci[r, betaFEM]]
  genes[, se_sterols := loci[r, seFEM]]
  genes[, p_sterols := loci[r, pFEM]]
  genes[, pheno := loci[r, top_phenotype]]

  setcolorder(
    genes,
    c(
      "region",
      "cytoband",
      "snp",
      "chr",
      "start",
      "end",
      "beta_sterols",
      "se_sterols",
      "p_sterols",
      "pheno",
      "genesymbol",
      "ensemblID",
      "manual_decision"
    )
  )
  return(genes)
}

perform_eqtl_coloc <- function(r, pheno_type) {
  if (gene_table[r, use_cond_stats]) {
    d_sterols <- fread(paste0(p_cojo_cond_output, gene_table[r, file]))
    d_sterols[, nWeightedMAF := ifelse(freq > 0.5, 1 - freq, freq)]
    setnames(
      d_sterols,
      c("Chr", "SNP", "bp", "refA", "n", "bC", "bC_se", "pC"),
      c(
        "chr",
        "markerID",
        "pos",
        "effect_allele",
        "totalN",
        "betaFEM",
        "seFEM",
        "pFEM"
      )
    )
    # format ID
    d_sterols[,
      markerID := ifelse(
        str_starts(markerID, "rs"),
        str_split_i(markerID, ":", 1),
        paste0("chr", markerID)
      )
    ]
    d_sterols <- d_sterols[!is.na(pFEM)]

    # add alternative allele information from unconditional data
    d_tmp <- d_zoo[[gene_table[r, pheno]]]
    d_sterols <- merge(
      d_sterols,
      d_tmp[, .(markerID, effect_allele, other_allele)],
      by = "markerID",
      all.x = TRUE,
      sort = FALSE,
      suffixes = c("", "_uncond")
    )
    stopifnot(all(d_sterols$effect_allele == d_sterols$effect_allele_uncond))
    d_sterols[, effect_allele_uncond := NULL]
  } else {
    d_sterols <- d_zoo[[gene_table[r, pheno]]]
    d_sterols <- d_sterols[
      (chr == gene_table[r, chr]) &
        (pos >= gene_table[r, start]) &
        (pos <= gene_table[r, end])
    ]
  }
  # select columns that intersect between conditional and unconditional format
  d_sterols <- d_sterols[, c(
    "chr",
    "markerID",
    "pos",
    "effect_allele",
    "other_allele",
    "N",
    "betaFEM",
    "seFEM",
    "pFEM",
    "maf"
  )]
  setorder(d_sterols, pos)

  d_gtx <- tissue_data[[gene_table[r, tissue]]]
  d_gtx <- d_gtx[
    maf > qtl_maf_filter &
      chr == gene_table[r, chr] & # TODO
      ensemblID == gene_table[r, ensemblID]
  ]

  # remove duplicates
  dupl <- d_gtx$pos[duplicated(d_gtx$pos)]
  d_gtx <- d_gtx[!(pos %in% dupl)]

  # collect common snps by matching of position and alleles
  common_snps <- merge(
    d_sterols[, c("markerID", "effect_allele", "other_allele", "pos")],
    d_gtx[, c("variant_id", "a1", "a2", "pos")],
    by = "pos",
    all = FALSE
  )
  common_snps[, allele_match := FALSE]
  common_snps[a1 == effect_allele & a2 == other_allele, allele_match := TRUE]
  common_snps[a1 == other_allele & a2 == effect_allele, allele_match := TRUE]
  common_snps <- common_snps[allele_match == TRUE]

  if (nrow(common_snps) == 0) {
    result <- data.table(
      snp_exp = NA,
      beta_exp = NA,
      se_exp = NA,
      p_exp = NA,
      n_exp = NA,
      a1_exp = NA,
      a2_exp = NA,
      trait1 = NA,
      trait2 = NA,
      nsnps = 0,
      PP.H0.abf = NA,
      PP.H1.abf = NA,
      PP.H2.abf = NA,
      PP.H3.abf = NA,
      PP.H4.abf = NA
    )

    sink(log_file, append = T)
    cat("Done row ", r, "\n")
    sink(file = NULL) # close the log file

    return(result)
  }

  d_sterols <- d_sterols[markerID %in% common_snps$markerID]
  d_gtx <- d_gtx[variant_id %in% common_snps$variant_id]

  setorder(d_sterols, pos)
  setorder(d_gtx, pos)

  d_sterols[, chrPosID := paste(chr, pos, sep = ":")]
  d_gtx[, chrPosID := paste(chr, pos, sep = ":")]

  # prepare data to coloc format
  gwas1 <- list(
    pvalues = d_sterols$pFEM,
    N = max(d_sterols$N),
    MAF = d_sterols$maf,
    beta = d_sterols$betaFEM,
    varbeta = (d_sterols$seFEM)^2,
    type = pheno_type,
    snp = d_sterols$chrPosID
  )

  gwas2 <- list(
    pvalues = d_gtx$pval_nominal,
    N = max(d_gtx$n_samples),
    MAF = d_gtx$maf,
    beta = d_gtx$slope,
    varbeta = (d_gtx$slope_se)^2,
    type = "quant",
    snp = d_gtx$chrPosID
  )

  # check_dataset(gwas1)
  # check_dataset(gwas2)
  coloc_result <- coloc.abf(gwas1, gwas2)

  # collect data about eQTL SNP
  e_snp <- d_gtx[pval_nominal == min(d_gtx$pval_nominal), variant_id]
  if (length(e_snp) > 1) {
    e_snp <- e_snp[1]
  }
  e_snp_data <- d_gtx[variant_id == e_snp]

  result1 <- data.table(
    snp_exp = e_snp,
    beta_exp = e_snp_data$slope,
    se_exp = e_snp_data$slope_se,
    p_exp = min(d_gtx$pval_nominal),
    n_exp = e_snp_data$n_samples,
    a1_exp = e_snp_data$a1,
    a2_exp = e_snp_data$a2,
    trait1 = gene_table[r, pheno],
    trait2 = paste("GE", gene_table[r, genesymbol])
  )
  result2 <- as.data.table(as.list(coloc_result$summary))
  result <- cbind(result1, result2)

  sink(log_file, append = T)
  cat("Done row ", r, "\n")
  sink(file = NULL) # close the log file

  return(result)
}


# LOAD PNEUMO DATA -----------------------------------------------------

message("\n--------------------------\n")
message("Loading pneumonia summary statistics...\n")

fl <- list.files(p_data, pattern = "\\.tsv\\.gz$")
phenos <- str_match(fl, "^GWAS_([^-]+)-\\d")[, 2]

n.cores <- min(max.cores, length(fl))
my.cluster <- parallel::makeCluster(n.cores, type = "FORK")
tmp_out <- clusterCall(my.cluster, function(x) .libPaths(x), .libPaths())
doParallel::registerDoParallel(cl = my.cluster)
d_zoo <- foreach(infile = fl, .packages = packages) %dopar%
  {
    d <- load_data(paste0(p_data, infile))
    d
  }
parallel::stopCluster(cl = my.cluster)
names(d_zoo) <- phenos
rm(phenos)

walk(
  c(p_coloc_qtl),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)


# PREPARE LOCI ------------------------------------------------------------

message("\n--------------------------\n")
message("Add secondary variants...\n")

# add additional rows for loci with multiple independent variants
# removed as not necessary, for functional implementation see zoosterol project
loci[, file := NA]
loci[, use_cond_stats := FALSE]
setorder(loci, region)

# COLLECT GENE LIST -------------------------------------------------------

# for each locus select genes where eQTLs are in LD with the respective index variant
# or are in physical proximity to index variant
# only eQTLs reported by GTEx are considered (LIFE data requires publication)

message("\n--------------------------\n")
message("Create genelist...\n")

gene_table <- foreach(r = 1:nrow(loci)) %do%
  {
    list_eqtl_genes(r)
  }
gene_table <- rbindlist(gene_table)

message(
  str_glue(
    "{length(unique(gene_table[ensemblID == 'NA']$genesymbol)) + length(unique(gene_table[ensemblID == '']$genesymbol))} genes will be discarded to to missing ID. See 'discarded_genes.txt' for details."
  )
)

writeLines(
  unique(gene_table[ensemblID == "NA" | ensemblID == ""]$genesymbol),
  paste0(p_coloc_qtl, "discarded_genes_gtex.txt")
)

gene_table <- gene_table[ensemblID != "NA"]
gene_table <- gene_table[ensemblID != ""]

fwrite(
  gene_table,
  paste0(p_coloc_qtl, "gene_table_gtex.csv"),
  row.names = FALSE,
  quote = F,
  sep = ";",
  dec = ","
)

# PREPARE DATA AND PERFORM COLOC ------------------------------------------

message("\n--------------------------\n")
message("Preparing phenotype data ...\n")
# add tissues (all tissues should be checked for all genes)
gene_table <- fread(paste0(p_coloc_qtl, "gene_table_gtex.csv"), dec = ",")
tg <- expand.grid(unique(gene_table$genesymbol), tissues_complete)
tg <- as.data.table(tg)
names(tg) <- c("genesymbol", "tissue")
setkey(tg, "genesymbol")

gene_table <- merge(
  gene_table,
  tg,
  by = "genesymbol",
  all = FALSE,
  allow.cartesian = TRUE,
  sort = FALSE
)
gene_table[, tissue := as.character(tissue)]

# add information about conditional variants
gene_table <- merge(
  gene_table,
  loci[, .(use_cond_stats, file, region, markerID)],
  by.x = c("region", "snp"),
  by.y = c("region", "markerID"),
  all.x = TRUE,
  sort = FALSE
)

# as memory is to limited to load all gtex tissues at once we will do the following process
# for a subset of tissues that is loaded in parallel
# on angmar splitting two groups of tissues should be enough
gene_table_ori <- copy(gene_table)

set_size <- switch(server, "angmar" = 20, "forostar" = 10, 10)

# create bins of tissues of equal size
if (set_size >= length(tissues_complete)) {
  tissue_sets <- list(tissues_complete)
} else {
  tissue_sets <- rep(
    1:floor(length(tissues_complete) / set_size),
    each = set_size
  )
  if (length(tissues_complete) %% set_size != 0) {
    tissue_sets <- rep(
      max(tissue_sets) + 1,
      length(tissues_complete) %% set_size
    ) %>%
      c(tissue_sets, .)
  }
  tissue_sets <- split(tissues_complete, f = tissue_sets) %>% as.list()
}

i <- 1
for (tissue_filter in tissue_sets) {
  message("\n--------------------------\n")
  message("Prepare eQTL data of tissueset ", i, "...\n")

  gene_table <- gene_table_ori[tissue %in% tissue_filter]

  # load GTEx data for selected tissues
  tissues <- unique(gene_table$tissue)

  n.cores <- min(length(tissues), max.cores)
  my.cluster <- parallel::makeCluster(n.cores, type = "PSOCK")
  tmp_out <- clusterCall(
    my.cluster,
    function(x) {
      .libPaths(x)
    },
    .libPaths()
  )
  doParallel::registerDoParallel(cl = my.cluster)
  tissue_data <- foreach(t = tissues, .packages = packages) %dopar%
    {
      f_tissue <- list.files(
        p_gtx,
        pattern = str_glue("{t}\\.allpairs\\.txt\\.gz$")
      )
      d <- fread(paste0(p_gtx, f_tissue), nThread = 1)
      d[, ensemblID := str_remove(gene_id, "\\..+$")]
      d <- d[ensemblID %in% gene_table$ensemblID] # filter for genes that are present in credible sets to lower burden on memory

      pos_data <- transpose(str_split(d$variant_id, "_"))
      d[, chr := str_remove(pos_data[[1]], "chr")]
      d[, chr := as.numeric(str_replace(chr, "X", "23"))]
      d[, pos := as.numeric(pos_data[[2]])]
      d[, a1 := pos_data[[3]]]
      d[, a2 := pos_data[[4]]]
      d[, n_samples := round((ma_count / maf) / 2, 1)]

      # lift positions to hg19 to be conform with pneumonia data
      d_lift <- d[, .(chr, pos, variant_id)] %>% unique()
      setnames(d_lift, "variant_id", "snps")
      d_lift <- liftOVerHg38TOHg19(
        d_lift,
        try_unlifted_via_ensembl = FALSE,
        return_as_data_table = TRUE
      )
      d <- merge(
        d,
        d_lift[, .(snps, chr_hg19, pos_hg19)],
        by.x = "variant_id",
        by.y = "snps",
        all.x = TRUE,
        sort = FALSE
      )
      setnames(
        d,
        c("chr", "pos", "chr_hg19", "pos_hg19"),
        c("chr_hg38", "pos_hg38", "chr", "pos")
      )

      d
    }
  parallel::stopCluster(cl = my.cluster)
  names(tissue_data) <- tissues

  ## perform coloc ####
  # apply QC filter (MAF>1% for GTEx, the ususal QCs for pneumonia data)
  # use conditional statistics for loci with multiple independent SNPs
  # select overlap of SNPs between smelling and GTEx data for the respective gene
  # perform COLOC

  message("\n--------------------------\n")
  message("performing COLOC...\n")

  sink(log_file, append = FALSE)
  cat("TODO: ", nrow(gene_table), " entries\n")
  sink(file = NULL) # close the log file

  # do not use parallel processing as copying the eQTL data takes to much memory

  coloc_result <- foreach(r = 1:nrow(gene_table), .packages = packages) %do%
    {
      pheno_type <- pheno_types[gene_table[r, pheno]]
      perform_eqtl_coloc(r, pheno_type)
    }

  coloc_result <- rbindlist(coloc_result)
  final_output <- cbind(gene_table, coloc_result)

  fwrite(
    final_output,
    str_glue("{p_coloc_qtl}/eqtl_coloc_tissueset_{i}.csv"),
    row.names = FALSE,
    quote = F,
    sep = ";",
    dec = ","
  )

  i <- i + 1
}


# COMBINE THE RESULTS -----------------------------------------------------

tissue_files <- list.files(
  p_coloc_qtl,
  "eqtl_coloc_tissueset",
  full.names = TRUE
)

result <- foreach(f = tissue_files) %do%
  {
    d <- fread(f, dec = ",")
  }
result <- rbindlist(result)

setorder(result, region, genesymbol, tissue)

result[, enough_snps := nsnps >= coloc_min_snps]
result[, colocalization := PP.H4.abf >= coloc_threshold]

result[, file := NULL]

WriteXLS(
  result,
  paste0(p_coloc_qtl, "eqtl_coloc_combined.xlsx"),
  AdjWidth = TRUE,
  AutoFilter = T,
  BoldHeaderRow = T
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
