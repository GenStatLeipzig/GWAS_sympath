# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2023-06-13
#
# Script Description: Perform the COJO analysis
#
#
# Notes: Performs COJO-Select analysis on the loci in the locus definition.
# Cojo will be performed on all associated phenotypes of a locus.
#

# INIT --------------------------------------------------------------------
rm(list = ls())

source("00_scripts/00_source.R")
setwd(p_project)


# VARIABLES ---------------------------------------------------------------

# fn_locusdef = "" # overwrite locus definition file if default is not wanted
max.cores <- 40

# load data for COJO input creation ---------------------------------------

walk(
  c(p_cojo_input, p_cojo_output),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)

loci <- fread(paste0(p_locusdef, fn_locusdef), dec = ",")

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
    load_data(paste0(p_data, infile))
  }
parallel::stopCluster(cl = my.cluster)

names(d_phenotype) <- phenos

# filter SNPs from defined loci as COJO input --------------------------

message("\n--------------------------\n")
message("Preparing COJO input files...\n")

for (row in 1:nrow(loci)) {
  phenotypes <- loci[row, phenotypes_in_region]
  phenotypes <- str_split(phenotypes, " \\| ", simplify = TRUE)
  region_chrom <- loci[row, chr]
  region <- loci[row, region]
  locus <- loci[row, cytoband]
  region_start <- loci[row, region_start]
  region_end <- loci[row, region_end]
  region_pos <- loci[row, pos]

  for (phenotype in phenotypes) {
    data_tmp <- d_phenotype[[phenotype]]

    # create old ID as is used in reference
    data_tmp[,
      cojo_id := ifelse(
        str_starts(markerID, "rs"),
        paste0(
          markerID,
          ":",
          str_split(plinkID, ":", n = 2, simplify = TRUE)[, 2]
        ),
        str_remove(markerID, "chr")
      )
    ]

    # note that A1 should be the effect allele and A2 the other allele
    cojo_input <- data_tmp[
      (chr == region_chrom) &
        (pos >= region_start) &
        (pos <= region_end),
      c(
        "cojo_id",
        "effect_allele",
        "other_allele",
        "eaf",
        "betaFEM",
        "seFEM",
        "pFEM",
        "N"
      )
    ]

    setnames(cojo_input, c("SNP", "A1", "A2", "freq", "b", "se", "p", "N"))

    fwrite(
      cojo_input,
      file = paste0(
        p_cojo_input,
        "cojo_input_region_",
        region,
        "_",
        locus,
        "_",
        phenotype,
        "_pos_",
        region_pos,
        "__chr",
        region_chrom,
        ".ma"
      ),
      row.names = FALSE,
      quote = FALSE,
      sep = " "
    )
  }
}

# Build and execute COJO command for each created input file --------------
message("\n--------------------------\n")
message("Performing COJO...\n")
input_files <- list.files(p_cojo_input)
i <- 0
for (input_file in input_files) {
  chrom <- str_split(input_file, "__")[[1]][2]
  chrom <- str_remove(chrom, ".ma")
  chrom <- str_remove(chrom, "chr")
  output_file <- str_replace(input_file, "input", "output")
  output_file <- str_replace(output_file, "\\.ma", "")

  gctaCommand <- str_glue(
    "{gctaCall} --bfile {p_plink}LIFE_Adult_chr{chrom} --chr {chrom} --cojo-slct --maf 0.01 --cojo-p 5e-8 --cojo-file {p_cojo_input}{input_file} --out {p_cojo_output}{output_file}"
  )
  system(gctaCommand)

  i <- i + 1
  message("\n--------------------------\n")
  message(str_glue("Done {i} of {length(input_files)} files...\n"))
}
message("\n--------------------------\n")
message("Finished COJO select.\n")
