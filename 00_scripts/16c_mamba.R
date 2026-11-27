# HEADER -----------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 02.11.2026
#
# Script Description: Perform Mamba analysis
#
#
# Notes:
# Script does not handle multiple associated phenotypes at one locus.
# Only the top-phenotype is considered
#
# The mamba package contains some errors (may caused by changes in newer R versions)
# 1. make_mamba_summary_files: parameters for renaming chr and pos
# columns are defined but not used by the function.
# Position columns have to use chr and pos
#
# 2. mamba: When supplying snpids, the function will always fail due to
# an erroneous quality check: !is.na(snpids) && length(snpids) == nrow(res$outliermat) (source1.R:595)
# solved by applying an all: all(!is.na(snpids)) && length(snpids)==nrow(outliermat)

# INIT -------------------------------------------------------------------
rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

# VARIABLES --------------------------------------------------------------

loci <- fread(paste0(p_locusdef, fn_locusdef), dec = ",")
f_pruned <- paste0(p_mamba, "prunded_snps.prune.in")
sig_phenos <- loci$phenotypes_in_region %>%
  str_split(., " | ") %>%
  unlist() %>%
  unique()

# match old pehno names
new_phenonames <- c(
  death_icu = "anyEP",
  death = "death_28",
  sofa_d0 = "sofa_d0",
  sofa_d0_d4 = "worst_sofa_d0_4"
)

perform_gwama <- TRUE
max.cores <- 30


# PRUNED SNPS PREPARATION ------------------------------------------------

# extract chrom & pos for easier removal of loci
snps_prunded <- readLines(f_pruned)
d_pruned <- data.table(snpid = snps_prunded)
d_pruned[, chr := str_split_i(snpid, ":", 1)]
d_pruned[chr == "X", chr := 23]
d_pruned[, chr := as.numeric(chr)]
d_pruned[, pos := as.numeric(str_split_i(snpid, ":", 2))]

# remove snps within defined loci
# removes all snps within region without regard for respective phenotype
# the goal of the inclusion of pruned variants is only estimation
# of non-replicable mixuture component.
# Exclusion of a few additional SNPs should not infer with this estimation.

d_pruned[, locus_overlap := FALSE]
for (r in 1:nrow(loci)) {
  row <- loci[r]
  d_pruned[
    chr == row$chr & pos >= row$region_start & pos <= row$region_end,
    locus_overlap := TRUE
  ]
}
d_pruned <- d_pruned[locus_overlap == FALSE]


# DEBUG ------------------------------------------------------------------

p <- sig_phenos[3]
old_pheno <- new_phenonames[p]
fl <- list.files(
  p_mamba_prep,
  pattern = str_glue("\\.{old_pheno}\\."),
  full.names = TRUE
)


# MAMBA ------------------------------------------------------------------

future::plan(multisession, workers = min(length(sig_phenos), max.cores))
res <- foreach(
  p = sig_phenos,
  .options.future = list(packages = "parallel", seed = TRUE)
) %dofuture%
  {
    old_pheno <- new_phenonames[p]

    # gwama
    fl <- list.files(
      p_mamba_prep,
      pattern = str_glue("\\.{old_pheno}\\."),
      full.names = TRUE
    )
    f_gwama <- paste0(p_mamba, "sumstats_mamba_", p, ".RData")
    if (perform_gwama) {
      mamba_sum <- make_mamba_summary_files(
        fl,
        standardize_beta_and_s2_datasets = FALSE,
        beta_name = "BETA",
        s2_name = "SE2",
        n_name = "OBS_CT",
        af_name = "A1_FREQ",
        ref_name = "A2",
        alt_name = "A1"
      )
      save(mamba_sum, file = f_gwama)
    } else {
      load(f_gwama)
    }

    # select snpset (index variants + pruned variants)
    mamba_snps <- c(
      loci[top_phenotype == p, plinkID],
      d_pruned$snpid
    )

    # match ids between mamba and plink
    # by switching alleles for mismatching ids
    stopifnot(all(mamba_sum$beta$snp == mamba_sum$s2$snp))
    stopifnot(all(mamba_sum$beta$snp == mamba_sum$assoc$snp))
    mamba_ids <- mamba_sum$beta[, .(snp, chr, bp, ref, alt)]
    mamba_ids[, snp := str_replace_all(snp, "_", ":")]
    mamba_ids[
      !(snp %in% mamba_snps),
      snp := paste(chr, bp, alt, ref, sep = ":")
    ]

    mamba_sum$beta[, snp := mamba_ids$snp]
    mamba_sum$s2[, snp := mamba_ids$snp]
    mamba_sum$assoc[, snp := mamba_ids$snp]
    # rm(mamba_ids)

    # check that only fraction of snps mismatches
    stopifnot(
      length(intersect(mamba_snps, mamba_sum$beta$snp)) - length(mamba_snps) <
        10
    )

    # run mamba
    res <- mamba(
      betajk = mamba_sum$beta[
        snp %in% mamba_snps,
        -c("chr", "bp", "snp", "ref", "alt"),
        with = F
      ],
      sjk2 = mamba_sum$s2[
        snp %in% mamba_snps,
        -c("chr", "bp", "snp", "ref", "alt"),
        with = F
      ],
      snpids = mamba_sum$beta[
        snp %in% mamba_snps,
        snp
      ]
    )
    save(res, file = paste0(p_mamba, "mamba_result_", p, ".RData"))

    # format mamba output
    result_mamba <- res$outliermat
    result_mamba[, effect := res$mu.hat]
    result_mamba[, se := res$se.hat]
    result_mamba[, phenotype := p]

    out <- result_mamba[snp %in% loci[top_phenotype == p, plinkID]]
    out
  }
future::plan(sequential)
res <- rbindlist(res, fill = TRUE)
setcolorder(res, c("snp", "phenotype", "ppr", "effect", "se"))
WriteXLS(
  res,
  paste0(p_mamba, "mamba_results.xlsx"),
  AdjWidth = TRUE,
  AutoFilter = TRUE,
  BoldHeaderRow = TRUE
)


# END --------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

#sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
