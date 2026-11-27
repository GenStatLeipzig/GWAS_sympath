# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2024-10-16
#
# Script Description: Plot QQ-plots based on QC filtered data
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
max.cores <- 9 # cores for parallelization

ci <- 0.95

reducePointsToPlot <- FALSE # reduce number of points by random selection

fl <- list.files(p_data, pattern = "\\.gz$")

multiplot <- FALSE # if true, multiple plots are put on one page, needs manual adjustment of page settings

# FUNCTIONS ---------------------------------------------------------------

qq_plot <- function(file) {
  phenotype_data <- load_data(paste0(p_data, file))

  # get analysis data
  pheno <- str_match(file, "^GWAS_([^-]+)-\\d")[, 2]

  plot_data_qq <- phenotype_data[, c("markerID", "chr", "pos", "pFEM")]
  plot_data_qq[, color := "black"]

  lambda <- phenotype_data[,
    median((betaFEM / seFEM)^2, na.rm = TRUE) / qchisq(0.5, 1)
  ]
  lambda <- round(lambda, 4)

  plot_data_qq <- as.data.frame(plot_data_qq)

  # build QQ-plot
  df <- data.table::data.table(
    pvalues = plot_data_qq$pFEM,
    qc = plot_data_qq$qc_snp,
    color = plot_data_qq$color
  )
  data.table::setorder(df, pvalues)
  n <- nrow(df)
  df[, observed := -log10(pvalues)]
  df[, expected := -log10(ppoints(n))]
  df[,
    clower := -log10(qbeta(
      p = (1 - ci) / 2,
      shape1 = 1:n,
      shape2 = n:1
    ))
  ]
  df[,
    cupper := -log10(qbeta(
      p = (1 + ci) / 2,
      shape1 = 1:n,
      shape2 = n:1
    ))
  ]

  # reduce the number of points
  if (reducePointsToPlot == TRUE) {
    random <- runif(n, min = 0, max = 1)
    df[, random := random]
    df[observed < 6, toPlot := random > 0.75]
    df[observed < 5, toPlot := random > 0.90]
    df[observed < 3, toPlot := random > 0.99]
    df[observed < 2, toPlot := random > 0.9999]
    df[observed >= 6, toPlot := TRUE]
    df <- df[toPlot == TRUE, ]
  }

  log10Pe <- expression(paste("Expected -log"[10], plain(P)))
  log10Po <- expression(paste("Observed -log"[10], plain(P)))

  qqplot <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = expected, y = observed, color = qc)
  ) +
    ggplot2::geom_ribbon(
      mapping = ggplot2::aes(
        x = expected,
        ymin = clower,
        ymax = cupper,
        color = "black"
      ),
      alpha = 0.1
    ) +
    ggplot2::geom_point(
      ggplot2::aes(expected, observed, col = "black"),
      size = 1
    ) +
    ggplot2::geom_abline(
      intercept = 0,
      slope = 1,
      alpha = 0.5
    ) +
    ggplot2::xlab(log10Pe) +
    ggplot2::ylab(log10Po) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::theme(
      axis.ticks = ggplot2::element_line(size = 0.5),
      panel.grid = ggplot2::element_blank(),
      # legend.position = c(0.2, 0.7)
      legend.position = "none"
      # panel.grid = element_line(size = 0.5, color = "grey80")
    ) +
    ggplot2::scale_color_manual(values = c("black")) +
    ggplot2::scale_shape_manual(values = c(1, 2)) +
    ggplot2::scale_y_continuous(breaks = scales::pretty_breaks(8)) +
    ggplot2::scale_x_continuous(breaks = scales::pretty_breaks(6)) +
    ggplot2::ggtitle(pheno, subtitle = bquote(lambda == .(lambda))) # unicode \u03BB

  if (!multiplot) {
    png(
      paste0(
        p_qq,
        str_glue("qq_plot_{pheno}.png")
      ),
      width = 9,
      height = 9,
      units = "in",
      res = 300
    )
    print(qqplot)
    dev.off()
  }

  return(qqplot)
}


# PROCESSING --------------------------------------------------------------

directory <- p_qq
if (!dir.exists(directory)) {
  dir.create(directory)
}


n.cores <- min(max.cores, length(fl))
my.cluster <- parallel::makeCluster(n.cores, type = "PSOCK")
tmp_out <- clusterCall(my.cluster, function(x) .libPaths(x), .libPaths())
doParallel::registerDoParallel(cl = my.cluster)
plots <- foreach(file = fl, .packages = loadedNamespaces()) %dopar%
  {
    qq_plot(file)
  }
parallel::stopCluster(cl = my.cluster)

if (multiplot) {
  # save to pdf
  grid.arrange(rectGrob(), rectGrob())
  multiplot <- marrangeGrob(
    plots,
    ncol = 3,
    nrow = 5,
    layout_matrix = matrix(1:15, 5, 3, TRUE),
    top = NULL
  )
  ggsave(
    paste0(path_mh_plots, "qq_plots_publication.pdf"),
    multiplot,
    width = 210,
    height = 297,
    units = "mm"
  )
}

# END ---------------------------------------------------------------------
message("\n--------------------------\n")
message("Finished.\n")

# sessionInfo()
message(
  "\nTOTAL TIME : ",
  round(difftime(Sys.time(), time0, units = "hours"), 2),
  " hours"
)
