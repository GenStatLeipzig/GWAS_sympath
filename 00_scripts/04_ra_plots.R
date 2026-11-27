# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2024-10-22
#
# Script Description: Plot RA-plots for each region
#
#
# Notes: Allows for either plotting only the top phenotype or all phenotypes
#
#

# INIT --------------------------------------------------------------------

rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
source(ra_plot_function)
setwd(p_project)

# VARIABLES ---------------------------------------------------------------

use_cleaned_loci <- FALSE # if true only RA-plots for supported loci will be plotted
plot_all_phenotypes <- TRUE
max.cores <- 30

# not to modify
fl <- list.files(p_data, pattern = "\\.tsv\\.gz$")
if (use_cleaned_loci) {
  f_locusdef <- paste0(p_locusdef, fn_locusdef)
} else {
  f_locusdef <- paste0(p_locusdef, "locus_definition_raw.csv")
}

if (plot_all_phenotypes) {
  fn_out <- "RA_plots_all_phenotypes_raw.pdf"
} else {
  fn_out <- "RA_plots_top_phenotypes_raw.pdf"
}
if (!str_detect(f_locusdef, "_raw")) {
  fn_out <- str_replace_all(fn_out, "_raw\\.pdf$", "\\.pdf")
}

# PROCESSING --------------------------------------------------------------
## load data ####
message("\n--------------------------\n")
message("PLOTTING RA PLOTS\n")
message("Loading data...")

directory <- p_ra_forest
if (!dir.exists(directory)) {
  dir.create(directory)
}
phenos <- str_match(fl, "^GWAS_([^-]+)-\\d")[, 2]

n.cores <- min(max.cores, length(fl))
my.cluster <- parallel::makeCluster(n.cores, type = "PSOCK")
tmp_out <- clusterCall(my.cluster, function(x) .libPaths(x), .libPaths())
doParallel::registerDoParallel(cl = my.cluster)
d <- foreach(infile = fl, .packages = loadedNamespaces()) %dopar%
  {
    d <- load_data(paste0(p_data, infile))

    # reformat ID to match with 1000G reference
    d[, refID := markerID]
    d[
      str_starts(refID, "rs"),
      refID := paste0(
        markerID,
        ":",
        str_split(plinkID, ":", n = 2, simplify = TRUE)[, 2]
      )
    ]
  }
parallel::stopCluster(cl = my.cluster)
names(d) <- phenos

## make RA plot for each region ####
message("\n--------------------------\n")
message("Plotting RA...\n")

loci <- fread(f_locusdef, dec = ",")

pdf(paste0(p_ra_forest, fn_out), width = 14, height = 7)

# use foreach as for loops have problems directing the output to the pdf (even with print)
# no parallelization possible due to common pdf output file
tmp <- foreach(r = 1:nrow(loci)) %do%
  {
    if (plot_all_phenotypes) {
      myPhenos <- loci[r, phenotypes_in_region]
      myPhenos <- str_split(myPhenos, " \\| ")[[1]]
    } else {
      myPhenos <- loci[r, top_phenotype]
    }
    myPmin <- loci[r, pFEM]
    mySnp <- loci[r, markerID]
    myRegion <- loci[r, region]
    myChrom <- loci[r, chr]
    myStart <- loci[r, region_start]
    myEnd <- loci[r, region_end]
    myMAF <- round(loci[r, maf], 2)
    myPos <- loci[r, pos]
    myWidth <- ((myEnd - myStart) / 2) %/% 1000
    myInfo <- round(loci[r, impuqual], 2)

    tmp2 <- foreach(myPheno = myPhenos) %do%
      {
        locus <- d[[myPheno]]

        # reformat ID to work with 1000Genomes reference
        # TODO remove
        # locus[, refID := markerID]
        # locus[str_starts(refID, "rs"), refID := paste0(markerID, ":", str_split(plinkID, ":", n = 2, simplify = TRUE)[,2])]
        myRefSnp <- locus[markerID == mySnp, refID]

        locus <- locus[
          (chr == myChrom) &
            (pos >= myStart) &
            (pos <= myEnd),
          c("refID", "pos", "pFEM", "chr")
        ]

        colnames(locus) <- c("snp", "position", "pvalue", "chr")

        input <- createInputfilesRegAssocPlot1kg19Ensembl(
          locus,
          r_on_server = TRUE,
          gene_validation_level = c("KNOWN"),
          path_ldreference = fn_ldreference,
          path_ldreference_snps = paste0(fn_ldreference, "._snps.txt"),
          leadsnp = ifelse(plot_all_phenotypes, "min_pval", myRefSnp)
        )

        # get characteristics for non-index SNPs from other associated phenotypes
        if (plot_all_phenotypes) {
          mySnp <- input$leadsnp
          snp_data <- d[[myPheno]][refID == mySnp]
          stopifnot(nrow(snp_data) == 1)
          myInfo <- round(snp_data$impuqual, 2)
          myMAF <- round(snp_data$maf, 2)
        }

        customASplot_woBROAD(
          locus = input$myLocus,
          lead_snp = input$leadsnp,
          map = input$myMap,
          genes = input$myGenes,
          shownregion_kb = myWidth,
          maintitle = paste0("Region ", myRegion, ": ", mySnp),
          subtitle = paste0(
            "trait: ",
            myPheno,
            ";  Infoscore: ",
            myInfo,
            ";  MAF: ",
            myMAF
          ),
          weakR2 = 0.2,
          center_lead_snp = TRUE,
          cex_genname = 0.5,
          title_size = 1,
          subtitle_size = 0.65,
          gene_lines = 5,
          sf = c(2, 3)
          # logpmax = -log10(myPmin)
        )
      }
  }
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
