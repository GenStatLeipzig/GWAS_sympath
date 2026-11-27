# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2024-10-22
#
# Script Description: Define loci over all phenotypes
#
#
# Notes: loci are defined as +-500kb regions around index variants.
# Overlapping regions are merged across phenotypes.
#

# INIT --------------------------------------------------------------------
rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

# VARIABLES ---------------------------------------------------------------

exclude_sofa_all <- TRUE # as per revision sofa_all should only be included as a sensitivity analysis

f_out <- "locus_definition_raw.csv"
fl <- list.files(p_data, pattern = "\\.tsv\\.gz$")

max.cores <- 40

cols2keep <- c(
  "region",
  "region_start",
  "region_end",
  "markerID",
  "plinkID",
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
  "impuqual",
  "pheno",
  "phenotypes_in_region"
)

# FUNCTIONS ---------------------------------------------------------------

# helper function to get minimal distance between significant SNPs --> do we have to collapse or not?
getSmallestDist <- function(x) {
  # if there is only one significant SNP we want to beak the while loop
  if (length(x) <= 1) {
    return(500000)
  }

  y <- c(x[2:length(x)], max(x) + 1000000)
  return(min(y - x))
}

# PROCESSING --------------------------------------------------------------

# remove sofa_all for revised manuscript
if (exclude_sofa_all) {
  fl <- fl[!str_detect(fl, "sofa_all")]
}


# 1. Step: get genome-wide significant SNPs of all phenotypes (and settings) ####

message("\n--------------------------\n")
message("Loading data...\n")

# Loop over the data files
n.cores <- min(max.cores, length(fl))
my.cluster <- parallel::makeCluster(n.cores, type = "PSOCK")
tmp_out <- clusterCall(my.cluster, function(x) .libPaths(x), .libPaths())
doParallel::registerDoParallel(cl = my.cluster)
result.1 <- foreach(infile = fl, .packages = loadedNamespaces()) %dopar%
  {
    d <- load_data(paste0(p_data, infile))
    d[, pheno := str_match(infile, "^GWAS_([^-]+)-\\d")[, 2]]
  }
parallel::stopCluster(cl = my.cluster)
result.1 <- rbindlist(result.1)

result.1 <- result.1[qc_pass == TRUE & pFEM < p_filter]
result.1[, position := chr * 250000000 + pos] # create a pseudo position so we can ignore chromosome (length is larger than longest human chromosome to prevent merging of loci across chromosomes (if one is at the end and one is at the beginning))


# 2. Step: shrink list to best SNPs in phenotype and setting (loop: take best SNP and remove SNPs in +/- 500 kb range until no SNPs left to remove from range of a better SNP) ####

message("\n--------------------------\n")
message("Shrinking SNP sets per phenotype...\n")
subsets <- unique(result.1[, pheno])

result.2 <- foreach(s = subsets) %do%
  {
    # s = subsets[1]
    subdata <- copy(result.1)
    subdata <- subdata[pheno == s, ]
    setkey(subdata, position)
    subdata[, keep := NA]
    subdata[, NR_SNPs := as.numeric(NA)]

    smallestDist <- getSmallestDist(subdata[, position])
    while (smallestDist < 500000) {
      minP <- min(subdata[is.na(keep), pFEM])
      myPos <- subdata[minP == pFEM, position]
      if (length(myPos) > 1) {
        # select fist SNP to work on if they are on different chromosomes (and do therefore not effect locus definition table)
        # for SNPs on same chromosome, take the snp in the middle (i.e. the position closest to median)
        d_same_pos <- subdata[minP == pFEM]
        if (all(!duplicated(d_same_pos$chr))) {
          myPos <- myPos[1]
        } else {
          stopifnot(length(unique(d_same_pos$chr)) == 1) # if still multiple chroms are in data set, an implementation is necessary to perform selection chromosome wise
          if (length(myPos) %% 2 == 0) {
            myPos <- sort(myPos)[length(myPos) / 2]
          } else {
            myPos <- median(myPos)
          }
        }
      }

      stopifnot(length(myPos) == 1)
      subdata[minP == pFEM & position == myPos, keep := TRUE] # keep new index variant
      # filter for SNPs that can stay within the set (outside the +- 500 kb range or keep==T)
      myFilt <- (subdata[, position] < (myPos - 500000)) |
        (subdata[, position] > (myPos + 500000)) |
        subdata[, keep]
      myFilt[is.na(myFilt)] <- FALSE
      subdata <- subdata[myFilt == TRUE, ]
      # NR_SNPs sums the filtered SNPs for a locus
      subdata[minP == pFEM, NR_SNPs := sum(myFilt == F)]
      smallestDist <- getSmallestDist(subdata[, position])
    }

    # stopifnot(sum(is.na(subdata[,keep])) <= 1)
    subdata[is.na(keep), NR_SNPs := 0]
    subdata[is.na(keep), keep := TRUE]
    subdata
  }
result.2 <- rbindlist(result.2)

# add regions
result.2[, region_start := position - 500000]
result.2[, region_end := position + 500000]
# result.2

# 3. Step: again shrink list to best SNPs of either phenotype ####
#  Same procedure as step 2. Collapse regions over phenotypes.
message("\n--------------------------\n")
message("Merging loci across phenotypes...\n")

subdata <- copy(result.2)
setkey(subdata, position)

# assign new region number to all lines of data.table
subdata[, region := as.numeric(NA)]
subdata[1, region := 1]
done <- foreach(l = c(2:nrow(subdata))) %do%
  {
    if (subdata[l, region_start] <= subdata[l - 1, region_end]) {
      subdata[l, region := subdata[l - 1, region]]
    } else {
      subdata[l, region := subdata[l - 1, region] + 1]
    }
  }

# keep best SNPs per region
allRegions <- unique(subdata[, region])

result.4 <- foreach(r = allRegions) %do%
  {
    subdata.2 <- copy(subdata)
    subdata.2 <- subdata.2[region == r, ]
    minP <- min(subdata.2[, "pFEM"])
    subdata.2[pFEM == minP, region_start := min(subdata.2[, region_start])]
    subdata.2[pFEM == minP, region_end := max(subdata.2[, region_end])]
    subdata.2[
      pFEM == minP,
      NR_SNPs := sum(subdata.2[, NR_SNPs], na.rm = T) + nrow(subdata.2) - 1
    ]
    subdata.2[
      pFEM == minP,
      phenotypes_in_region := paste(
        unique(subdata.2[, pheno]),
        collapse = " | "
      )
    ]
    subdata.2[pFEM == minP, ]
  }
result.4 <- rbindlist(result.4)

# correct the region coordinates back to chrosome wise coordinates
result.4[, "region_start"] <- result.4[, region_start] -
  result.4[, chr] * 250000000
result.4[, "region_end"] <- result.4[, region_end] - result.4[, chr] * 250000000


colsOut <- setdiff(colnames(result.4), cols2keep)
result.4[, get("colsOut") := NULL]
setcolorder(result.4, cols2keep)
setnames(result.4, "pheno", "top_phenotype")


message("\n--------------------------\n")
message(" Writing locus definiton file...\n")

directory <- p_locusdef
if (!dir.exists(directory)) {
  dir.create(directory)
}

write.table(
  result.4,
  file = paste0(p_locusdef, f_out),
  col.names = T,
  row.names = F,
  quote = F,
  sep = ";",
  dec = ","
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
