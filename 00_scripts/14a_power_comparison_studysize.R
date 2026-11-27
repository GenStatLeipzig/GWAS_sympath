# HEADER ------------------------------------------------------------------
#
# Author: Franz Förster
#
# Date: 2025-06-24
#
# Script Description: Perform a power analysis to check for power differences between
# large biobank studies and the CC analysis of LIFE and Progress.
# Case.rates for Sympath are taken from the samplefile
# Sample size and case rates are taken from respective literature
#
# Notes:

# INIT --------------------------------------------------------------------

rm(list = ls())
time0 <- Sys.time()
source("00_scripts/00_source.R")
setwd(p_project)


# VARIABLES ---------------------------------------------------------------

fl_ind_pheno <- c("case_control_nolife_pneumo.sample") # individual level data for counting case_controls
fl_ind_pheno <- paste0(p_sample, fl_ind_pheno)

maf_list <- c(0.01, 0.05, 0.1, 0.2)
effect_sizes <- seq(0.01, 1, 0.01)
or <- exp(effect_sizes)
a <- 5e-8
max.cores <- 30


study_long_name <- c(
  "Sympath" = "Present study",
  "tian_2017" = "Tian et al. 2017",
  "campos_2021" = "Campos et al. 2021",
  "chen_2021_eur" = "Chen et al. 2021 (EUR)",
  "reay_2022" = "Reay et al. 2022",
  "tangden_2022" = "Tängdén et al. 2022",
  "covid_2023" = "COVID-19 Host Genetics Initiative 2023",
  "namkoong_2022" = "Namkoong 2022",
  "gelemanovic_2023" = "Gelemanovic 2023",
  "suarez_2024" = "Suarez-Pajes 2024"
)

sample_sizes <- c(
  Sympath = 9182,
  tian_2017 = 130639,
  campos_2021 = 550375,
  chen_2021_eur = 69819,
  reay_2022 = 391044,
  tangden_2022 = 337484,
  covid_2023 = 3221597, # number for reported infection, number of controlls calculated from supplement but case numbers taken from paper as the sum over respective supplement column is larger
  namkoong_2022 = 5682,
  gelemanovic_2023 = 4624,
  suarez_2024 = 3765
)
case_rates <- c(
  Sympath = 0.2283816,
  tian_2017 = 0.3107801,
  campos_2021 = 0.04498751,
  chen_2021_eur = 0.1273149,
  reay_2022 = 0.190063,
  tangden_2022 = 0.2405418,
  covid_2023 = 0.06819351,
  namkoong_2022 = 0.4211545,
  gelemanovic_2023 = 0.0794,
  suarez_2024 = 0.06826029
)


# DATA PREPARATION --------------------------------------------------------

walk(
  c(p_power),
  ~ if (!dir.exists(.x)) {
    dir.create(.x, recursive = TRUE)
  }
)


# POWER CALCULATION AND VISUALIZATION -------------------------------------

col <- RColorBrewer::brewer.pal(n = length(sample_sizes), "Set3")

for (maf in maf_list) {
  # data collection
  f_out <- paste0(
    p_power,
    "power_plot_pneumonia_cc_studies_maf_",
    maf,
    ".pdf"
  )

  res <- foreach(
    s = names(sample_sizes),
    .options.future = list(seed = TRUE)
  ) %do%
    {
      n <- sample_sizes[[s]]
      cr <- case_rates[[s]]

      res <- foreach(odds_rat = or) %do%
        {
          pow <- genpwr.calc(
            calc = "power",
            model = "logistic",
            N = n,
            MAF = maf,
            Alpha = a,
            Case.Rate = cr,
            OR = odds_rat,
            Test.Model = "Additive",
            True.Model = "Additive"
          )

          pow <- as.data.table(pow)
          pow[,
            study := paste0(
              study_long_name[s],
              ": ",
              n,
              " (",
              round(cr, 2),
              ")"
            )
          ]
          pow[, n := n]
          pow[, OR := odds_rat]
        }
      res <- rbindlist(res)
    }
  # future::plan(sequential)
  res <- rbindlist(res)

  # visualization ####
  setorder(res, -n)
  setnames(res, paste0("Power_at_Alpha_", a), "Power")
  # col = nord::nord("aurora", n = length(sample_sizes))

  ggplot(data = res, aes(x = OR, y = Power, colour = study)) +
    geom_line(linewidth = 1.5) +
    scale_color_manual(breaks = unique(res$study), values = col) +
    labs(
      title = str_glue(
        "Alpha: {a}, MAF: {maf}"
      )
    ) +
    guides(color = guide_legend(title = "Study: sample size (case rate)")) +
    scale_x_continuous(
      trans = log_trans(),
      breaks = exp(c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1)),
      labels = label_math(e^.x, format = log)
    ) +
    ylab("Power") +
    ylim(c(0, 1))

  ggsave(f_out, width = 30, height = 10, units = "cm")
}


# CALCULATE POWER ON SAMPLE SIZE ONLY ------------------------------------
# only keep different sample size, assume identical case rate (from sympath)
# study for all other studies

for (maf in maf_list) {
  # data collection
  f_out <- paste0(
    p_power,
    "power_plot_pneumonia_cc_studies_samplesize_maf_",
    maf,
    ".pdf"
  )

  res <- foreach(
    s = names(sample_sizes),
    .options.future = list(seed = TRUE)
  ) %do%
    {
      n <- sample_sizes[[s]]
      cr <- case_rates[["Sympath"]] # keep case rate on a constant level (that of sympath)

      res <- foreach(odds_rat = or) %do%
        {
          pow <- genpwr.calc(
            calc = "power",
            model = "logistic",
            N = n,
            MAF = maf,
            Alpha = a,
            Case.Rate = cr,
            OR = odds_rat,
            Test.Model = "Additive",
            True.Model = "Additive"
          )

          pow <- as.data.table(pow)
          pow[,
            study := paste0(
              study_long_name[s],
              ": ",
              n,
              " (",
              round(cr, 2),
              ")"
            )
          ]
          pow[, n := n]
          pow[, OR := odds_rat]
        }
      res <- rbindlist(res)
    }

  res <- rbindlist(res)

  # visualization ####
  setorder(res, -n)
  setnames(res, paste0("Power_at_Alpha_", a), "Power")
  # col = nord::nord("aurora", n = length(sample_sizes))
  # col <- RColorBrewer::brewer.pal(n = length(sample_sizes), "Set3")

  ggplot(data = res, aes(x = OR, y = Power, colour = study)) +
    geom_line(linewidth = 1.5) +
    scale_color_manual(breaks = unique(res$study), values = col) +
    labs(
      title = str_glue(
        "Alpha: {a}, MAF: {maf}"
      )
    ) +
    guides(color = guide_legend(title = "Study: sample size (case rate)")) +
    scale_x_continuous(
      trans = log_trans(),
      breaks = exp(c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1)),
      labels = label_math(e^.x, format = log)
    ) +
    ylab("Power") +
    ylim(c(0, 1))

  ggsave(f_out, width = 30, height = 10, units = "cm")
}


# CALCULATE POWER ON CASE RATE ONLY --------------------------------------
# keep the case rate on a constant level (that of sympath)

for (maf in maf_list) {
  # data collection
  f_out <- paste0(
    p_power,
    "power_plot_pneumonia_cc_studies_caserate_maf_",
    maf,
    ".pdf"
  )

  res <- foreach(
    s = names(sample_sizes),
    .options.future = list(seed = TRUE)
  ) %do%
    {
      n <- sample_sizes[["Sympath"]]
      n_ori <- sample_sizes[[s]] # original sample size to keep order of studies constant
      cr <- case_rates[[s]] # keep case rate constant for all studies (take sympath level)

      res <- foreach(odds_rat = or) %do%
        {
          pow <- genpwr.calc(
            calc = "power",
            model = "logistic",
            N = n,
            MAF = maf,
            Alpha = a,
            Case.Rate = cr,
            OR = odds_rat,
            Test.Model = "Additive",
            True.Model = "Additive"
          )

          pow <- as.data.table(pow)
          pow[,
            study := paste0(
              study_long_name[s],
              ": ",
              n,
              " (",
              round(cr, 2),
              ")"
            )
          ]
          pow[, n := n]
          pow[, n_ori := n_ori]
          pow[, OR := odds_rat]
        }
      res <- rbindlist(res)
    }

  res <- rbindlist(res)

  # visualization ####
  setorder(res, -n_ori)
  setnames(res, paste0("Power_at_Alpha_", a), "Power")
  # col = nord::nord("aurora", n = length(sample_sizes))
  # col <- RColorBrewer::brewer.pal(n = length(sample_sizes), "Set3")

  ggplot(data = res, aes(x = OR, y = Power, colour = study)) +
    geom_line(linewidth = 1.5) +
    scale_color_manual(breaks = unique(res$study), values = col) +
    labs(
      title = str_glue(
        "Alpha: {a}, MAF: {maf}"
      )
    ) +
    guides(color = guide_legend(title = "Study: sample size (case rate)")) +
    scale_x_continuous(
      trans = log_trans(),
      breaks = exp(c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1)),
      labels = label_math(e^.x, format = log)
    ) +
    ylab("Power") +
    ylim(c(0, 1))

  ggsave(f_out, width = 30, height = 10, units = "cm")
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
