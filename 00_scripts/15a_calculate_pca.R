# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2026-05-29
#
# Script Description: Create PCA-plot comparing individuals from SYMPATH (LIFE,
# PROGRESS + other pneumonia cohorts, with 1000G populations)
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

pvar <- fread(paste0(f_geno, ".pvar"), nThread = 20)

f_complex_ld <- "_data/long_range_ld_regions.xlsx" # complex ld regions that need to be excluded

p_out <- p_pca
p_prep <- p_pca_prep

# PROGRESS SNP LIST -------------------------------------------------------
# create list of top snps from sympath
# filter for autosomal genotyped variants
pvar <- pvar[`#CHROM` != "X"]
pvar[, `#CHROM` := as.numeric(`#CHROM`)]

# filter for genotyped variants
pvar <- pvar[str_detect(INFO, "TYPED")]

# filter out complex ld regions
complex_ld <- read_excel(f_complex_ld) %>% as.data.table()
complex_ld <- complex_ld[genomeBuilt == "hg19"]

pvar[, remove := FALSE]
for (r in 1:nrow(complex_ld)) {
  row <- complex_ld[r]
  pvar[`#CHROM` == row$chr & POS >= row$start & POS <= row$stop, remove := TRUE]
}
pvar <- pvar[remove == FALSE]
pvar[, remove := NULL]

# filter for maf (does not provide substantial reduction)
# pvar[, maf := str_match(INFO, "MAF=([^;]+);")[,2]]
# pvar[, maf := as.numeric(maf)]
# pvar <- pvar[maf >= 0.01, .N]

# output
walk(
  c(p_out, p_prep),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)

# f_snplist_sympath <- paste0(p_prep, "snplist_sympath.csv")
# fwrite(pvar, f_snplist_sympath)

# FIND SNP EQUIVALENTS IN 1000G -------------------------------------------

pvar_1kg <- fread(paste0(f_1kg, ".bim"), nThread = 20)
setnames(pvar, "#CHROM", "CHROM")
names(pvar_1kg) <- c("CHROM", "ID", "CM", "POS", "ALT", "REF")

intersection <- merge(
  pvar,
  pvar_1kg,
  by = c("CHROM", "POS"),
  all = FALSE,
  suffixes = c(".sympath", ".1kg")
)

# check for matching alleles
intersection[, allele_match := "mismatch"] # allele mismatch
intersection[
  REF.sympath == REF.1kg & ALT.sympath == ALT.1kg,
  allele_match := "match"
]
intersection[
  REF.sympath == ALT.1kg & ALT.sympath == REF.1kg,
  allele_match := "inversion"
]

stopifnot(intersection[allele_match == "mismatch", .N] <= 10) # as we have only small number of allele mismatches it is easier to disregard these snps rather than switching alleles. If the number inceases, allele switches should be considered

intersection <- intersection[allele_match == "match"]

# output
f_extract_1kg <- paste0(p_prep, "extract_snps_1kg.txt")
writeLines(intersection$ID.1kg, f_extract_1kg)

# select 1kg samples to extract
psam_1kg <- fread(paste0(f_1kg, ".fam"))
psam_1kg[, ancestry := substr(V2, 1, 3)]
psam_1kg <- psam_1kg[ancestry %in% c("EUR", "AFR", "EAS")]
setnames(psam_1kg, c("V1", "V2"), c("#FID", "IID"))
f_samples_1kg <- paste0(p_prep, "extract_samples_1kg.txt")
fwrite(
  psam_1kg[, .(`#FID`, IID)],
  f_samples_1kg,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


# LD PRUNING --------------------------------------------------------------

# extract samples & snps from 1000G and use this dataset for pruning
walk(
  c(paste0(p_prep, "1kg/")),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)

f_geno_1kg <- paste0(p_prep, "1kg/1kg_p3")
command <- str_glue(
  "{p_plink_exe} --bfile {f_1kg} --extract {f_extract_1kg} --keep {f_samples_1kg} --indep-pairwise 50 5 0.2 --out {f_geno_1kg}"
)
system(command)


# FILE PREPARATION --------------------------------------------------------

# limit intersecting snps to those which are in the puned snplist
# extract snps from sympath
# extract snps and samples from 1kg
# convert both files to bed format and use plink1.9 for merging
# (pgen merging in plink2.0 across different cohorts is not yet supported)

# limit intersection to pruned snplist
snps_prunded <- readLines(paste0(f_geno_1kg, ".prune.in"))
intersection <- intersection[ID.1kg %in% snps_prunded]

# overwrite previous snp extraction files
f_intersection <- paste0(p_prep, "intersection_sympath_1kg.csv")
f_extract_sympath <- paste0(p_prep, "extract_snps_sympath.txt")
f_extract_1kg <- paste0(p_prep, "extract_snps_1kg.txt")
fwrite(intersection, f_intersection)
writeLines(intersection$ID.sympath, f_extract_sympath)
writeLines(intersection$ID.1kg, f_extract_1kg)

# prepare 1kg
command <- str_glue(
  "{p_plink_exe} --bfile {f_1kg} --extract {f_extract_1kg} --keep {f_samples_1kg} --make-bed --out {f_geno_1kg}"
)
system(command)

# prepare sympath
walk(
  paste0(p_prep, "sympath/"),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)
f_geno_sympath <- paste0(p_prep, "sympath/sympath")

command <- str_glue(
  "{p_plink_exe} --pfile {f_geno} --extract {f_extract_sympath} --make-bed --out {f_geno_sympath}"
)
system(command)

# change ID of sympath variants to that of 1kg for matching
f_update_sympath_ids <- paste0(p_prep, "update_ids.txt")
fwrite(
  intersection[, .(ID.sympath, ID.1kg)],
  f_update_sympath_ids,
  quote = FALSE,
  na = "NA",
  sep = "\t",
  col.names = FALSE
)

command <- str_glue(
  "{p_plink_exe} --bfile {f_geno_sympath} --update-name {f_update_sympath_ids} --make-bed --out {f_geno_sympath}"
)
system(command)
del_files <- list.files(paste0(p_prep, "sympath/"), "~$", full.names = TRUE)
file.remove(del_files)

# merge to combined genetics file
f_geno_comb <- paste0(p_prep, "sympath_1kg_combined")
command <- str_glue(
  "{p_plink_1.9_exe} --bfile {f_geno_1kg} --bmerge {f_geno_sympath} --make-bed --out {f_geno_comb}"
)
system(command)


# PCA CALCULATION ---------------------------------------------------------

command <- str_glue(
  "{p_plink_exe} --bfile {f_geno_comb} --mac 6 --pca --out {f_geno_comb}"
)
system(command)

# END ---------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

# sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
