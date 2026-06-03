#===============================================================================
#
#  PROGRAM: alphafold.R
#
#  PURPOSE:
#    Analyzes AlphaFold protein disorder predictions with post-translational
#    modifications (PTMs). Demonstrates inference with predicted data (IPD)
#    methods for protein structure analysis using phosphorylation status as
#    the exposure of interest.
#
#  INPUT DATA:
#    - data/AlphaFold.RData : AlphaFold predictions with disorder labels and PTM
#
#  OUTPUTS:
#    - output/alphafold_forest.png: Odds ratio estimates & confidence intervals
#
#  DESCRIPTION:
#    1. Loads AlphaFold protein disorder predictions
#    2. Splits data into labeled (known disorder status) and unlabeled (only
#       predictions available) subsets
#    3. Fits several models: Oracle, Classical, Naive, and corrected IPD 
#       methods (PPBoot, PDC, Chen & Chen)
#    4. Compares performance through odds ratio estimates and CI coverage
#
#  UPDATED: 2026-06-02
#
#===============================================================================

#===============================================================================
# SETUP
#===============================================================================

#- To install required packages, uncomment:

# install.packages(c("ipd", "here", "broom", "tidyverse", "future", "furrr"))

#- Load required packages

suppressPackageStartupMessages({
  library(ipd)
  library(here)
  library(broom)
  library(future)
  library(furrr)
  library(tidyverse)
})

#===============================================================================
# DATA LOADING AND EXPLORATION
#===============================================================================

#- Load AlphaFold protein predictions dataset

load(here("data", "AlphaFold.RData"))

#- Display structure of the data

glimpse(alphafold)

#- Compute summary statistics

alphafold |>
  summarise(
    n = n(),
    frac_disordered = mean(Y, na.rm = TRUE),
    phosphorylated  = sum(phosphorylated == 1),
    ubiquitinated   = sum(ubiquitinated == 1),
    acetylated      = sum(acetylated == 1)
  )

#===============================================================================
# DATA PREPARATION
#===============================================================================

#- Specify post-translational modification (PTM) of interest

ptm <- "phosphorylated"

#- Create analysis dataset with key variables:
# Y: true disorder status (outcome)
# Yhat: AlphaFold predicted disorder
# X: PTM status (phosphorylation)

dat <- alphafold |>
  transmute(
    Y    = as.integer(Y),
    Yhat = as.numeric(Yhat),
    X    = as.integer(.data[[ptm]])
  )

#- Display PTM status distribution

dat |>
  count(X) |>
  mutate(pct = n / sum(n) * 100)

#===============================================================================
# HELPER FUNCTION: CREATE LABELED/UNLABELED SPLIT
#===============================================================================

#' Create Data Splits with Missing Outcome Labels
#'
#' Splits data into labeled (with known outcomes) and unlabeled (outcomes 
#' treated as missing) subsets for different modeling scenarios.
#'
#' @param dat Data frame to split
#' @param n_labeled Number of observations to label (sampled randomly)
#' @param seed Random seed for reproducibility (optional)
#'
#' @return Data frame with additional columns:
#'   - set_label: factor indicating "labeled" or "unlabeled"
#'   - Y: set to NA for unlabeled observations
#'
#' @details
#'   This function simulates the scenario where outcome measurements are
#'   expensive or unavailable. The unlabeled observations retain predictions
#'   (Yhat) but have their true outcomes masked as NA.
#'
make_split <- function(dat, n_labeled, seed = NULL) {

  #- Set seed for reproducibility if provided
  
  if (!is.null(seed)) set.seed(seed)

  #- Randomly sample labeled observation indices
  
  idx <- sample.int(nrow(dat), size = n_labeled, replace = FALSE)

  #- Extract labeled subset and mark them
  
  labeled <- dat[idx, ] |>
    mutate(set_label = "labeled")

  #- Extract unlabeled subset, mark them, and mask outcomes
  
  unlabeled <- dat[-idx, ] |>
    mutate(Y = NA_integer_, set_label = "unlabeled")

  #- Combine both subsets
  
  bind_rows(labeled, unlabeled)
}

#===============================================================================
# MODEL FITTING
#===============================================================================

#- Significance level for confidence intervals

alpha <- 0.05

#- Create data split: 500 labeled, ~9500 unlabeled

stacked <- make_split(dat = dat, n_labeled = 500, seed = 12345)

#--- Fit Oracle Model ----------------------------------------------------------

fit_oracle <- glm(Y ~ X, data = dat, family = binomial())

#--- Fit Classical Model -------------------------------------------------------

fit_classical <- glm(
  Y ~ X,
  data = dplyr::filter(stacked, set_label == "labeled"),
  family = binomial()
)

#--- Fit Naive Model -----------------------------------------------------------

fit_naive <- glm(I(Yhat > 0.5) ~ X, data = stacked, family = binomial())

#--- Fit PPBoot Model ----------------------------------------------------------

fit_efron <- ipd(
  Y - Yhat ~ X,
  method = "efron_boot",
  model = "logistic",
  data = stacked,
  label = "set_label",
  seed = 12345
)

#--- Fit PDC Model -------------------------------------------------------------

fit_pdc <- ipd(
  Y - I(Yhat > 0.5) ~ X,
  method = "pdc",
  model = "logistic",
  data = stacked,
  label = "set_label"
)

#--- Fit Chen & Chen Model -----------------------------------------------------

fit_chen <- ipd(
  Y - I(Yhat > 0.5) ~ X,
  method = "chen",
  model = "logistic",
  data = stacked,
  label = "set_label"
)

#===============================================================================
# COMPILE AND SUMMARIZE RESULTS
#===============================================================================

# Extract and organize results from all models
# Key metric: Odds Ratio (OR) and 95% confidence intervals

results <- bind_rows(
  
  #- Oracle results
  tidy(fit_oracle, conf.int = TRUE) |>
    mutate(Method = "Oracle"),

  #- Classical results
  tidy(fit_classical, conf.int = TRUE) |>
    mutate(Method = "Classical"),

  #- Naive results
  tidy(fit_naive, conf.int = TRUE) |>
    mutate(Method = "Naive"),

  #- PPBoot results
  tidy(fit_efron) |>
    mutate(Method = "PPBoot"),

  #- PDC results
  tidy(fit_pdc) |>
    mutate(Method = "PDC"),

  #- Chen & Chen results
  tidy(fit_chen) |>
    mutate(Method = "Chen + Chen")
) |>
  
  #- Keep only the coefficient for X (PTM status)
  dplyr::filter(term == "X") |>
  
  #- Compute odds ratios and confidence intervals
  mutate(
    Method = factor(Method) |>
      fct_relevel("Oracle", "Naive", "Classical", 
                  "PPBoot", "PDC", "Chen + Chen"),
    OR = exp(estimate),
    LCL = exp(conf.low),
    UCL = exp(conf.high)
  ) |>
  
  #- Select key results columns
  dplyr::select(Method, OR, LCL, UCL)

#- Display results

glimpse(results)

#===============================================================================
# VISUALIZATION: FOREST PLOT WITH CI COVERAGE
#===============================================================================

#- Extract oracle estimate for comparison

est_o <- results |>
  dplyr::filter(Method == "Oracle") |>
  pull(OR)

# Create forest plot showing:
# - All method estimates and CIs
# - Whether each CI covers the oracle estimate (true parameter)
# - Color-coded to show coverage (orange = doesn't cover, blue = covers)

alphafold_plt1 <- results |>
  mutate(covers = if_else((LCL <= est_o) & (UCL >= est_o), TRUE, FALSE)) |>
  ggplot(aes(x = OR, xmin = LCL, xmax = UCL, y = Method, color = covers)) +
    theme_bw() +
    geom_vline(xintercept = est_o, linetype = 2, linewidth = 1.1) +
    geom_linerange(linewidth = 5) +
    geom_point(size = 3, color = "white") +
    scale_y_discrete(limits = rev) +
    scale_color_manual(values = palette.colors(4)[2:3]) +
    labs(
      x = "Odds Ratio (95% CI)",
      y = NULL,
      color = "Covers the Oracle Estimate?") +
    theme(
      legend.position = "top",
      axis.text = element_text(face = "bold", size = 12),
      axis.title.x = element_text(
        face = "bold",
        size = 14,
        margin = margin(t = 20, unit = "pt")))

print(alphafold_plt1)

 #- Save Figure 1

ggsave(
  filename = here("output", "alphafold_forest.png"),
  plot = alphafold_plt1,
  width = 16,
  height = 5,
  dpi = 300
)


#===============================================================================
# SESSION INFORMATION
#===============================================================================

sessionInfo()
