#===============================================================================
#
#  PROGRAM: simulated.R
#
#  PURPOSE:
#    Generates reproducible simulation examples for appendix of the manuscript.
#    Illustrates inference with predicted data methods across four settings.
#
#  SETTINGS:
#    1. Ideal 1: Predictions preserve the true regression structure
#    2. Ideal 2: Predictions omit signal in covariates of interest
#    3. Shift 1: Predictions include spurious signal
#    4. Shift 2: Coefficient drift (distributional shift)
#
#  OUTPUTS:
#    - output/sim_results.csv : Model results
#    - output/sim_data.png    : Scatter plots of true vs predicted outcomes
#    - output/sim_forest.png  : Forest plots of coefficient estimates
#    - output/sim_panels.png  : Combined visualization of all scenarios
#    - output/ideal1, ideal2, shift1, shift2.png : Individual scenario plots
#
#  NOTES:
#    - This script requires the simulated_helpers.R file
#    - Each sub-setting parameter value generates one fresh dataset
#
#  UPDATED: 2026-06-02
#
#===============================================================================

#===============================================================================
# SETUP
#===============================================================================

#- To install required packages, uncomment:

# install.packages(c("here", "patchwork", "tidyverse"))

suppressPackageStartupMessages({
  library(here)
  library(patchwork)
  library(tidyverse)
})

#- Source helper functions

source(here("code", "simulated_helpers.R"))

#===============================================================================
# GLOBAL PARAMETERS
#===============================================================================

#- Set random seed for reproducibility

set.seed(12345)

#- Sample size

n <- 10000

#- Total number of covariates (divided into X1 and X2)

p <- 10

#- Proportion of observations with true labels (labeled)

prop_lab <- 0.10

#- Standard deviation of outcome noise

sigma_eps <- 1

#- Total variance for splitting between X1 and X2 in ideal settings\

total_var <- 20

#--- Define parameter grids for each setting -----------------------------------

#- For ideal1/ideal2: ratio of sigma_X2^2 / sigma_X1^2

ideal_param_seq <- seq(0.5, 2, by = 0.5)

#- For shift1: ratio of sigma_X3^2 / sigma_X2^2

shift1_param_seq <- seq(0.5, 2, by = 0.5)

#- For shift2: coefficient drift magnitude ||theta1 - beta1||

shift2_param_seq <- seq(0, 2, by = 0.5)

#===============================================================================
# RUN ALL FOUR SETTING SCENARIOS
#===============================================================================

#- Each call to run_setting_grid() generates one dataset per parameter value,
#- fits all methods (oracle, classical, naive, IPD), and returns results

cat("Running Ideal Setting 1 simulations...\n")
res_ideal1 <- run_setting_grid(
  setting = "ideal1",
  param_seq = ideal_param_seq,
  n = n,
  p = p,
  prop_lab = prop_lab,
  sigma_eps = sigma_eps,
  total_var = total_var
)

cat("Running Ideal Setting 2 simulations...\n")
res_ideal2 <- run_setting_grid(
  setting = "ideal2",
  param_seq = ideal_param_seq,
  n = n,
  p = p,
  prop_lab = prop_lab,
  sigma_eps = sigma_eps,
  total_var = total_var
)

cat("Running Distributional Shift 1 simulations...\n")
res_shift1 <- run_setting_grid(
  setting = "shift1",
  param_seq = shift1_param_seq,
  n = n,
  p = p,
  prop_lab = prop_lab,
  sigma_eps = sigma_eps,
  total_var = total_var
)

cat("Running Distributional Shift 2 simulations...\n")
res_shift2 <- run_setting_grid(
  setting = "shift2",
  param_seq = shift2_param_seq,
  n = n,
  p = p,
  prop_lab = prop_lab,
  sigma_eps = sigma_eps,
  total_var = total_var
)

#- Combine all results and data

all_results <- bind_rows(
  res_ideal1$model_results,
  res_ideal2$model_results,
  res_shift1$model_results,
  res_shift2$model_results
)

all_plot_data <- bind_rows(
  res_ideal1$plot_data,
  res_ideal2$plot_data,
  res_shift1$plot_data,
  res_shift2$plot_data
)

#===============================================================================
# SAVE RESULTS TO CSV
#===============================================================================

# Export model results for inspection and downstream analysis
write.csv(
  all_results,
  file = "output/sim_results.csv",
  row.names = FALSE
)

cat("Saved results to output/sim_results.csv\n")

#===============================================================================
# CREATE FACETED FIGURES
#===============================================================================

#- Plot 1: Raw data visualization
#- Shows true vs predicted outcomes for each setting/sub-setting

cat("Creating data scatter plot...\n")
p_data <- plot_setting_data(all_plot_data)

#- Plot 2: Forest plot of coefficient estimates
#- Compares all methods across settings/sub-settings

cat("Creating forest plot of coefficient estimates...\n")
p_forest <- plot_model_forest(all_results)

#- Save plots

ggsave(
  filename = "output/sim_dat.png",
  plot = p_data,
  width = 14,
  height = 8,
  dpi = 300
)

ggsave(
  filename = "output/sim_forest.png",
  plot = p_forest,
  width = 14,
  height = 8,
  dpi = 300
)

cat("Saved data plot and forest plot to output/\n")

#===============================================================================
# CREATE SCENARIO-SPECIFIC PANEL FIGURES
#===============================================================================

#- For each scenario, create a combined visualization showing both
#- data scatter plots and forest plots side by side

cat("Creating individual scenario panel plots...\n")

#--- Ideal Setting 1 -----------------------------------------------------------

p_ideal1 <- plot_scenario_panel(
  setting_name = "ideal1",
  model_results = all_results,
  plot_data = all_plot_data
)

ggsave(
  filename = "output/ideal1.png",
  plot = p_ideal1,
  width = 12,
  height = 6,
  dpi = 300
)

#--- Ideal Setting 2 -----------------------------------------------------------

p_ideal2 <- plot_scenario_panel(
  setting_name = "ideal2",
  model_results = all_results,
  plot_data = all_plot_data
)

ggsave(
  filename = "output/ideal2.png",
  plot = p_ideal2,
  width = 12,
  height = 6,
  dpi = 300
)

#--- Distributional Shift 1 ----------------------------------------------------

p_shift1 <- plot_scenario_panel(
  setting_name = "shift1",
  model_results = all_results,
  plot_data = all_plot_data
)

ggsave(
  filename = "output/shift1.png",
  plot = p_shift1,
  width = 12,
  height = 6,
  dpi = 300
)

#--- Distributional Shift 2 ----------------------------------------------------

p_shift2 <- plot_scenario_panel(
  setting_name = "shift2",
  model_results = all_results,
  plot_data = all_plot_data
)

ggsave(
  filename = "output/shift2.png",
  plot = p_shift2,
  width = 12,
  height = 6,
  dpi = 300
)

cat("Saved individual scenario plots to output/\n")

#===============================================================================
# CREATE COMBINED PATCHWORK FIGURE
#===============================================================================

#- Combine all four scenario panels into a 2x2 grid with overall title

cat("Creating combined 2x2 scenario panel figure...\n")

combined_plot <- (p_ideal1 | p_ideal2) /
  (p_shift1 | p_shift2) +
  plot_annotation(
    theme = theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
    )
  )

ggsave(
  filename = "output/sim_panels.png",
  plot = combined_plot,
  width = 16,
  height = 12,
  dpi = 300
)

cat("Saved combined scenario panel figure to output/\n")

#===============================================================================
# DISPLAY RESULTS
#===============================================================================

#- Print summary of results to console

cat("\nMODEL RESULTS SUMMARY\n")

print(all_results, n = Inf)

cat("\nDISPLAYING FIGURES\n")

print(p_data)
print(p_forest)
print(combined_plot)

#===============================================================================
# SESSION INFORMATION
#===============================================================================

sessionInfo()
