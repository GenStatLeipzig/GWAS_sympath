# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2025-01-28
#
# Script Description: Credible set definition with SUISE
#
#
# Notes:
# Only the top-phenotype is regarded.
# LD matrices are calculated based on LIFE-Adult.
# SNPs not in the Plink files are ignored.
#
# As SUSIE takes directional correlation information (i.e. r instead of r^2),
# make sure alleles between LD reference and present analysis are harmonized.

# INIT --------------------------------------------------------------------
rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

# VARIABLES ---------------------------------------------------------------

max.cores <- 30
cs_threshold <- 0.99 # cutoff for the credible set

loci <- fread(paste0(p_locusdef, fn_locusdef), dec = ",")

phasing <- "unphased" # can be 'phased' or 'unphased'. Determines whether rsq is calculated based on haplotype frequency (phased) or just the correlation of dosages (unphased). In practice differences should be low. For susie we will use unphased the correlation matrix R in the code examples is calculated from unphased correlation.
square_r <- "" # either '2' for r^2 or '' for r.

walk(
  c(p_susie, p_susie_ld, p_susie_out),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)


# LOAD DATA ---------------------------------------------------------------

fl <- list.files(p_data, "\\.tsv\\.gz$")
phenos <- str_match(fl, "^GWAS_([^-]+)-\\d")[, 2]

message("\n--------------------------\n")
message("loading SNP data...\n")

n.cores <- min(max.cores, length(fl))
my.cluster <- parallel::makeCluster(n.cores, type = "PSOCK")
tmp_out <- clusterCall(my.cluster, function(x) .libPaths(x), .libPaths())
doParallel::registerDoParallel(cl = my.cluster)
d_phenotype <- foreach(infile = fl, .packages = loadedNamespaces()) %dopar%
  {
    d <- load_data(paste0(p_data, infile))
    d[, plinkID := NULL] # remove plink ID as this will be attached from bim file later
    d
  }
parallel::stopCluster(cl = my.cluster)

names(d_phenotype) <- phenos


# CREDIBLE SET DEFINITION WITH SUSIE --------------------------------------

message("\n--------------------------\n")
message("Perform SUSIE...\n")
message(
  "Pay attention to lambda (or s) values. Values near one indicate allele mismatches between LD reference and regression."
)

for (r in 1:nrow(loci)) {
  region <- loci[r]
  snps <- d_phenotype[[region$top_phenotype]]
  snps <- snps[
    chr == region$chr & pos >= region$region_start & pos <= region$region_end
  ]

  ## merge the plink SNP IDs ####
  bim <- fread(
    str_glue("{p_plink}LIFE_Adult_chr{region$chr}.bim"),
    nThread = max.cores
  )
  setnames(bim, c("chr", "plinkID", "?", "pos", "a1", "a2"))
  snps <- merge(snps, bim, by = c("chr", "pos"), all.x = TRUE)
  snps[, matching_alleles := FALSE]
  snps[effect_allele == a1 & other_allele == a2, matching_alleles := TRUE]
  snps[effect_allele == a1 & other_allele == a2, betaFEM := -1 * betaFEM] # change effect direction to harmonize allele between  gwas and plink (otherwise the LD matrix does not match the allele from the meta analysis)
  snps[effect_allele == a2 & other_allele == a1, matching_alleles := TRUE] # note that a2 is the reference and therefore this is the correct matching
  snps <- snps[matching_alleles == TRUE]

  setorder(snps, pos)
  snp_id_match <- snps[, .(markerID, plinkID)]

  # calculate LD matrix ####
  f_out_snps <- str_glue(
    "{p_susie_ld}snp_list_region_{region$region}_{region$top_phenotype}.txt"
  )
  writeLines(snps[, plinkID], f_out_snps)

  f_out_snp_id_conversion <- str_glue(
    "{p_susie_ld}snp_id_conversion_region_{region$region}_{region$top_phenotype}.csv"
  )
  fwrite(snp_id_match, f_out_snp_id_conversion)

  f_out_matrix <- str_glue(
    "{p_susie_ld}LD_matrix_region_{region$region}_{region$top_phenotype}"
  )
  plink_ld_command <- str_glue(
    "{p_plink_exe} --bfile {paste0(p_plink, 'LIFE_Adult_chr', region$chr)} --extract {f_out_snps} --r{square_r}-{phasing} square --out {f_out_matrix}"
  ) # do not use r2
  system(plink_ld_command, ignore.stdout = TRUE)

  # perform SUISE ####

  # prepare LD matrix
  ld_matrix <- fread(str_glue(
    "{f_out_matrix}.{phasing}.vcor{ifelse(square_r == '2', 2, 1)}"
  )) %>%
    as.matrix()
  ld_snps <- readLines(str_glue(
    "{f_out_matrix}.{phasing}.vcor{ifelse(square_r == '2', 2, 1)}.vars"
  ))
  snp_convert <- snp_id_match$markerID
  names(snp_convert) <- snp_id_match$plinkID
  ld_snps <- snp_convert[ld_snps]
  rownames(ld_matrix) <- ld_snps
  colnames(ld_matrix) <- ld_snps

  # LD matrix might not be positive semi-definite as we are not using an in-sample LD matrix (XtX)
  s <- estimate_s_rss(
    snps$betaFEM / snps$seFEM,
    R = ld_matrix,
    n = Mode(snps$N)
  )

  stopifnot(all(snps$markerID == ld_snps))

  # run susie
  res <- susie_rss(
    R = ld_matrix,
    n = Mode(snps$N),
    bhat = snps$betaFEM,
    shat = snps$seFEM,
    coverage = cs_threshold
  )

  # results formatting ####
  # create pip plot to visualize credible sets
  png(
    str_glue("{p_susie_out}pip_plot_region_{region$region}.png"),
    width = 2000,
    height = 2000,
    pointsize = 24
  )
  susie_plot(res, y = "PIP")
  dev.off()

  # format output
  res <- res$sets$cs
  for (i in seq_along(res)) {
    cs <- res[[i]]
    cs_meta_ids <- snps$markerID[cs]
    f_out <- str_glue(
      "{p_susie_out}region_{region$region}_{region$top_phenotype}_cs_{i}.txt"
    )
    writeLines(cs_meta_ids, f_out)
  }

  message("Done ", r, " out of ", nrow(loci), ". s = ", round(s, 3))
}


# COLLECTION OF CREDIBLE SET SIZES ----------------------------------------

fl <- list.files(p_susie_out, ".txt")

res <- foreach(infile = fl) %do%
  {
    d <- readLines(paste0(p_susie_out, infile))
    region <- str_match(infile, "region_(\\d+)_")[2] %>% as.numeric()
    cs <- str_match(infile, "_cs_(\\d+)\\.")[2] %>% as.numeric()

    tmp <- data.table(region = region, cs = cs, size = length(d))
  }
res <- rbindlist(res)

WriteXLS(
  res,
  paste0(p_cs_annot, "credible_set_sizes_susie.xlsx"),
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
