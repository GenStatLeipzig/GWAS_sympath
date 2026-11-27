# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2026-04-02
#
# Script Description: Create heatmap of loci showing association pattern across traits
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

fl <- list.files(p_data, ".tsv.gz$")
max.cores <- 30

# significance thresholds for visualisation
gw_sig <- 5e-8
sug_sig <- 1e-6
nom_sig <- 0.05

pheno_renaming <- c(
  "cc" = "susceptibility",
  "death_icu" = "mort_icu_d28",
  "death" = "mort_d28",
  "sofa_d0" = "sofa_d0",
  "sofa_d0_d4" = "sofa_d0_d4",
  "sofa_all" = "sofa_all"
)

fn_out <- "clusterplot.pdf"

exclude_sofa_all <- TRUE # exclude sofa_all for revision

# LOAD DATA ---------------------------------------------------------------

if (exclude_sofa_all) {
  fl <- fl[!str_detect(fl, "sofa_all")]
  pheno_renaming <- pheno_renaming[pheno_renaming != "sofa_all"]
}

loci <- fread(paste0(p_locusdef, fn_locusdef), dec = ",")

future::plan(multisession, workers = min(max.cores, length(fl)))
d <- foreach(infile = fl) %dofuture%
  {
    d_tmp <- load_data(paste0(p_data, infile), qc_filter = FALSE) # no qc filter to ensure snp is present in all phenotypes
    d_tmp
  }
future::plan(sequential)

names(d) <- str_match(fl, "^GWAS_([^-]+)-\\d")[, 2]

# DATA PREPARATION --------------------------------------------------------

d_plot <- data.table(
  cyto = rep(rev(loci$cytoband), each = length(names(d))),
  variant = rep(rev(loci$markerID), each = length(names(d))),
  phenotype = rep(names(pheno_renaming), times = nrow(loci)),
  phenotype_newname = rep(pheno_renaming, times = nrow(loci))
)

## get p-values ####
for (r in 1:nrow(d_plot)) {
  row <- d_plot[r]
  d_tmp <- d[[row$phenotype]]
  snp_tmp <- d_tmp[markerID == row$variant]
  d_plot[r, pval := snp_tmp$pFEM]
  d_plot[r, direction := sign(snp_tmp$betaFEM)]
}

## encode significance ####
d_plot[, sig_level := "not significant"]
d_plot[pval < nom_sig, sig_level := "nominal"]
d_plot[pval < sug_sig, sig_level := "suggestive"]
d_plot[pval < gw_sig, sig_level := "genome-wide"]

# convert to factor to keep order of phenotypes and snps

d_plot[, variant := factor(d_plot$variant, levels = unique(d_plot$variant))]
d_plot[,
  phenotype_newname := factor(
    d_plot$phenotype_newname,
    levels = unique(d_plot$phenotype_newname)
  )
]
d_plot[,
  phenotype := factor(d_plot$phenotype, levels = unique(d_plot$phenotype))
]

# create axis labels
labels_x <- pheno_renaming[levels(d_plot$phenotype)]
names(labels_x) <- levels(d_plot$phenotype)

labels_y <- c()
for (snp in levels(d_plot$variant)) {
  snp_tmp <- loci[markerID == snp]
  labels_y[snp] <- str_glue(
    "Locus {snp_tmp$region}: {snp_tmp$cytoband} - {snp_tmp$markerID}"
  )
}

# collect data of top-phenotypes
d_plot[, is_top_pheno := FALSE]
for (r in 1:nrow(loci)) {
  row <- loci[r]
  d_plot[
    variant == row$markerID & phenotype == row$top_phenotype,
    is_top_pheno := TRUE
  ]
}

# prepare effect direction
d_plot[!pval < sug_sig, direction := 0]
triangles_df <- d_plot %>%
  rowwise() %>%
  mutate(group_id = paste(phenotype, variant, sep = "_")) %>%
  do({
    x <- .$phenotype
    y <- .$variant
    dir <- .$direction
    group <- .$group_id

    # Triangle in bottom-right corner
    data.frame(
      phenotype = c(x, x, x),
      variant = c(y, y, y),
      x_pos = c(0.5, 0.1, 0.5),
      y_pos = c(-0.5, -0.5, -0.1),
      group = group,
      direction = dir
    )
  }) %>%
  ungroup()

# PLOT GENERATION ---------------------------------------------------------

plot2 <- ggplot(d_plot, aes(x = phenotype, y = variant, fill = sig_level)) +
  geom_tile(color = "white", linewidth = 1.5) +
  scale_fill_manual(
    name = "significance level",
    values = c(
      "not significant" = "#2e3440",
      "nominal" = "#4c566a",
      "suggestive" = "#a3be8c",
      "genome-wide" = "#ebcb8b"
    ),
    limits = c(
      "genome-wide",
      "suggestive",
      "nominal",
      "not significant"
    )
  ) +
  geom_polygon(
    data = triangles_df,
    aes(
      x = as.numeric(phenotype) + x_pos,
      y = as.numeric(variant) + y_pos,
      group = group,
      fill = NULL,
      color = NULL
    ),
    inherit.aes = FALSE,
    fill = ifelse(triangles_df$direction > 0, "#81A1C1", "#7D3232"),
    alpha = ifelse(triangles_df$direction != 0, 1, 0), # make non significant effects invisible
    linewidth = 1.5
  ) +
  geom_tile(
    data = d_plot[is_top_pheno == FALSE],
    # color = "#AF1900",
    color = "white", # white border to hide the effect direction triangles
    linewidth = 2,
    fill = NA
  ) +
  geom_tile(
    data = d_plot[is_top_pheno == TRUE],
    # color = "#AF1900",
    color = "#bf616a",
    linewidth = 2,
    fill = NA
  ) +
  geom_text(
    aes(label = -log10(pval) %>% round(., 2)),
    colour = ifelse(d_plot$pval < sug_sig, "black", "white"),
    size = 6
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 90,
      vjust = 0.5,
      hjust = 1,
      size = 19,
      color = c("black", rep("red", 2), rep("blue", 4))
    )
  ) +
  theme(
    axis.text.y = element_text(
      size = 19
    )
  ) +
  theme(
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 16)
  ) +
  theme(axis.title.x = element_blank()) +
  theme(axis.title.y = element_blank()) +
  theme(axis.text.x = element_text(hjust = 0)) +
  theme(axis.text.y = element_text(hjust = 0)) +
  theme(panel.grid.major = element_blank()) +
  theme(legend.position = "left") +
  scale_x_discrete(labels = labels_x, position = "top") +
  scale_y_discrete(labels = labels_y, position = "right")
plot2


# SAVE PLOT ---------------------------------------------------------------

walk(
  c(p_heatmap),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)
ggsave(paste0(p_heatmap, fn_out), plot = plot2, height = 8, width = 13)

# END ---------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

# sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
