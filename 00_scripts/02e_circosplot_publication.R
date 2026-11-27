# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2025-03-05
#
# Script Description: Circosplot showing overview of pneumonia GWAS results
#
#
# Notes:
#

# INIT --------------------------------------------------------------------

rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)

# VARIABLES ---------------------------------------------------------------
message("CIRCOS PLOT")

fn_out <- "circos_plot_publication.pdf"

# raw loci and filtered loci are identical in the pneumonia GWAS
d_loci_raw <- fread(paste0(p_locusdef, "locus_definition_raw.csv"), dec = ",") # use raw loci, as circos plot is not filtered for support by neighouring loci
d_loci <- fread(paste0(p_locusdef, fn_locusdef), dec = ",")


# plot all phenos instead of only the top-phenotype
phenos <- c("sofa_d0_d4", "sofa_d0", "death", "death_icu", "cc") # sofa_all was dropped during revision

unsupported_loci <- c("6q21")

# candidate genes
cand_genes <- read_excel("table1.xlsx") %>%
  as.data.table() %>%
  .[, .(Cytoband, `Candidate gene`)]
cand_genes <- unique(cand_genes)
setnames(cand_genes, "Candidate gene", "Gene")
max.cores <- 30

logp_threshold <- NULL # either NULL (no filtering) or a value for the maximal log10-p-value. SNPs with a p-value higher than that will be shown with the specified threshold p-value


# LOAD DATA ---------------------------------------------------------------
message("\n--------------------------\n")
message("Loading data...\n")

future::plan(multisession, workers = max.cores)
d_pheno <- foreach(pheno = phenos) %dofuture%
  {
    file_tmp <- list.files(
      p_data,
      pattern = str_glue("GWAS_{pheno}-"),
      full.names = TRUE
    )
    stopifnot(length(file_tmp) == 1)
    d_tmp <- load_data(file_tmp)
    d_tmp[, phenotype := pheno]
  }
future::plan(sequential)

# names(d_pheno) <- sig_phenos
d_pheno <- rbindlist(d_pheno)
phenos <- unique(d_pheno$phenotype)

# PREPARE DATA ------------------------------------------------------------

# add cumulative position for x-axis labeling
d_pheno <- d_pheno[, .(markerID, chr, pos, pFEM, phenotype)] %>%
  group_by(chr) %>%
  # Compute chromosome size
  summarise(chrlength = max(pos)) %>%
  # Calculate cumulative position of each chromosome
  mutate(cumulativechrlength = cumsum(as.numeric(chrlength)) - chrlength) %>%
  # select(-chrlength) %>%
  # Temporarily add the cumulative length of each chromosome to the initial
  # dataset
  left_join(
    d_pheno[, .(markerID, chr, pos, pFEM, phenotype)],
    .,
    by = c("chr" = "chr")
  ) %>%
  # Sort by chr then position
  arrange(chr, pos) %>%
  # Add the position to the cumulative chromosome length to get the position of
  # this probe relative to all other probes
  mutate(rel_pos = pos + cumulativechrlength)

d_pheno[, logP := -log10(d_pheno$pFEM)]
d_pheno <- d_pheno[logP >= 2]
# d_pheno[logP <= -log10(5 * 10^-8) & chr %% 2 == 0, color := "grey"]
d_pheno[logP <= -log10(5 * 10^-8), color := "grey"]
# d_pheno[logP <= -log10(5 * 10^-8) & chr %% 2 != 0, color := "grey30"]
d_pheno[logP > -log10(5 * 10^-8), color := "darkred"]
d_pheno[logP <= -log10(5 * 10^-8), size := 0.4]
d_pheno[logP > -log10(5 * 10^-8), size := 0.9]

# truncate p-values if desired
if (!is.null(logp_threshold)) {
  d_pheno[logP > logp_threshold, logP := logp_threshold]
}

maxp <- max(d_pheno$logP)


# PREPARE ANNOTATION ------------------------------------------------------

d_loci_raw[, chr_plot := paste0("chr", chr)]
d_loci_raw[chr_plot == "chr23", chr_plot := "chrX"]
d_loci_raw[, supported := FALSE]
d_loci_raw[cytoband %in% d_loci$cytoband, supported := TRUE]
d_loci_raw[cytoband %in% unsupported_loci, supported := FALSE]
d_loci_raw[, novel := TRUE] #  all loci are novel
# d_loci_raw[cytoband %in% novel_loci, novel := TRUE]

dupl_cytos <- cand_genes$Cytoband[duplicated(cand_genes$Cytoband)]

cand_genes <- unique(cand_genes)
d_loci_raw <- merge(
  d_loci_raw,
  cand_genes,
  by.x = "cytoband",
  by.y = "Cytoband",
  all.x = TRUE,
  sort = FALSE
)
d_loci_raw[,
  label := map2_chr(cytoband, top_phenotype, ~ str_glue("{.x} - {.y}"))
]
d_loci_raw[
  !is.na(Gene),
  label := map2_chr(label, Gene, ~ str_glue("{.x}\n{.y}"))
]
# d_loci_raw[, label := map2_chr(cytoband, top_phenotype, ~ str_glue("{.x}\n{.y}"))]

# update phenotype names
d_loci_raw[, label := str_replace(label, "death", "mort_d28")]

# BUILD CIRCOS PLOT -------------------------------------------------------

message("\n--------------------------\n")
message("Creating circos plot...\n")

pdf(paste0(p_meta_stats, fn_out), width = 12, height = 13)

circos.par("track.height" = 0.3) # increase track height form default 0.2

## initialize ####
circos.par(
  start.degree = 90,
  gap.degree = c(rep(1, 22), 9) # ori 15
)
circos.initializeWithIdeogram(
  species = "hg19",
  # plotType = c("ideogram","axis"),
  plotType = NULL,
  chromosome.index = c(paste0("chr", 1:22), "chrX")
)

# add locus labels
sizes <- ifelse(d_loci_raw$supported, 1.2, 1.2)
fonts <- rep(1, nrow(d_loci_raw)) # unsupported in italics, supported known in plain text and supported novel in bold
# fonts[d_loci_raw$novel] <- 2
fonts[!d_loci_raw$supported] <- 3
cols <- rep("black", nrow(d_loci_raw)) # colour lable according to trait
cols[str_detect(d_loci_raw$top_phenotype, "sofa")] <- "blue"
cols[str_detect(d_loci_raw$top_phenotype, "death")] <- "red"

locus_annot <- d_loci_raw[, .(chr_plot, region_start, region_end, label)]
circos.genomicLabels(
  locus_annot,
  labels.column = 4,
  side = "outside",
  cex = sizes,
  font = fonts,
  col = cols
)

# add ideogramms
circos.genomicIdeogram(species = "hg19", track.height = mm_h(4))


## add sofa score related traits ####
sofa <- phenos[str_detect(phenos, "sofa")]
d_plot <- d_pheno[phenotype %in% sofa]
d_plot[, chr_plot := paste0("chr", chr)]
d_plot[chr_plot == "chr23", chr_plot := "chrX"]
d_plot[color == "darkred", color := "blue"]

circos.track(
  ylim = c(2, maxp + 1),
  panel.fun = function(x, y) {
    # add genome-wide significance line
    circos.lines(x = CELL_META$xlim, y = rep(-log10(5e-8), 2), col = "darkred")
    circos.genomicAxis("top", direction = "inside")
  }
)
circos.trackPoints(
  sectors = d_plot$chr_plot,
  x = d_plot$pos,
  y = d_plot$logP,
  col = d_plot$color,
  cex = d_plot$size,
  pch = 16
)
circos.yaxis(side = "left", sector.index = "chr1", labels.cex = 0.8)

## add death and icu phenotype ####
death <- phenos[str_detect(phenos, "death")]
d_plot <- d_pheno[phenotype %in% death]
d_plot[, chr_plot := paste0("chr", chr)]
d_plot[chr_plot == "chr23", chr_plot := "chrX"]
d_plot[color == "darkred", color := "red"]

circos.track(
  ylim = c(2, maxp + 1),
  panel.fun = function(x, y) {
    # add chromosome labels to innermost plot
    circos.text(
      CELL_META$xcenter,
      CELL_META$cell.ylim[1] - mm_y(0.5),
      str_remove(CELL_META$sector.index, "chr"),
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(1, 0.5),
      cex = 0.7
    )

    # add genome-wide significance line
    circos.lines(
      x = CELL_META$xlim,
      y = rep(-log10(5e-8), 2),
      col = "darkred"
    )
  }
)
circos.trackPoints(
  sectors = d_plot$chr_plot,
  x = d_plot$pos,
  y = d_plot$logP,
  col = d_plot$color,
  cex = d_plot$size,
  pch = 16
)
circos.yaxis(side = "left", sector.index = "chr1", labels.cex = 0.8)

legend(
  "bottomleft",
  legend = c("SOFA related", "mortality related"),
  fill = c("blue", "red"),
  cex = 1.5
)

circos.clear()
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
