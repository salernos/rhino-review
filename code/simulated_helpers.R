#===============================================================================
#
#  PROGRAM: simulated_helpers.R
#
#  PURPOSE:
#    Helper functions for the illustrative simulation examples in the appendix. 
#    These functions implement the four settings discussed in the manuscript:
#
#      1. ideal1: theta1 == beta1, theta2 == beta2, theta3 == 0
#      2. ideal2: theta1 == 0,     theta2 == beta2, theta3 == 0
#      3. shift1: theta1 == 0,     theta2 == beta2, theta3 != 0
#      4. shift2: theta1 != beta1, theta2 == beta2, theta3 == 0
#
#    The code generates one dataset per sub-setting, fits benchmark estimators,
#    computes the Chen and Chen estimator using the {ipd} package, and provides
#    plotting helpers for the paper.
#
#  NOTES:
#    - One replicate per sub-setting (not a full Monte Carlo study).
#    - The scientific target is the coefficient in a regression of Y on x1.
#    - For ideal settings, the sub-setting parameter controls
#      sigma_X2^2 / sigma_X1^2 while holding total variance fixed.
#    - For shift setting 1, the sub-setting parameter controls
#      sigma_X3^2 / sigma_X2^2.
#    - For shift setting 2, the sub-setting parameter controls
#      ||theta1 - beta1||.
#
#  UPDATED: 2026-06-02
#
#===============================================================================

#- To install required packages, uncomment:

# install.packages(
#   c("MASS", "dplyr", "tidyr", "tibble", "purrr", 
#     "ggplot2", "broom", "ipd", "patchwork")
# )

suppressPackageStartupMessages({
  library(MASS)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(ggplot2)
  library(broom)
  library(ipd)
  library(patchwork)
})

#===============================================================================
# BASIC HELPERS
#===============================================================================

#-------------------------------------------------------------------------------
# unit_vec()
#
# PURPOSE:
#   Generate a random unit-norm vector in R^d by drawing standard normal entries
#   and normalizing by the Euclidean norm.
#
# INPUTS:
#   d : integer, dimension of the vector
#
# OUTPUTS:
#   Numeric vector of length d with Euclidean norm 1
#-------------------------------------------------------------------------------
unit_vec <- function(d) {
  v <- rnorm(d)
  v / sqrt(sum(v^2))
}

#-------------------------------------------------------------------------------
# generate_covariates()
#
# PURPOSE:
#   Generate mutually independent Gaussian covariate blocks X1, X2, and X3.
#   The scientific target depends on X1; X2 is nuisance signal; X3 is used only
#   for the spurious prediction component in shift setting 1.
#
# INPUTS:
#   n         : sample size
#   p         : total covariate dimension (must be even)
#   sigma_x1  : variance for each component of X1
#   sigma_x2  : variance for each component of X2
#   sigma_x3  : variance for each component of X3
#
# OUTPUTS:
#   List with matrices X1, X2, X3, each with n rows and p/2 columns
#-------------------------------------------------------------------------------
generate_covariates <- function(n,
                                p,
                                sigma_x1 = 10,
                                sigma_x2 = 10,
                                sigma_x3 = 10) {
  stopifnot(p %% 2 == 0)
  
  d <- p / 2
  
  X1 <- MASS::mvrnorm(n, mu = rep(0, d), Sigma = sigma_x1 * diag(d))
  X2 <- MASS::mvrnorm(n, mu = rep(0, d), Sigma = sigma_x2 * diag(d))
  X3 <- MASS::mvrnorm(n, mu = rep(0, d), Sigma = sigma_x3 * diag(d))
  
  colnames(X1) <- paste0("x", 1:d)
  colnames(X2) <- paste0("x", (d + 1):p)
  colnames(X3) <- paste0("z", 1:d)
  
  list(X1 = X1, X2 = X2, X3 = X3)
}

#-------------------------------------------------------------------------------
# construct_theta()
#
# PURPOSE:
#   Construct the prediction coefficients (theta1, theta2, theta3) for one of
#   the four simulation settings.
#
# INPUTS:
#   setting     : one of "ideal1", "ideal2", "shift1", "shift2"
#   beta1       : true coefficient vector for X1
#   beta2       : true coefficient vector for X2
#   shift_value : setting-specific magnitude parameter
#
# OUTPUTS:
#   List with theta1, theta2, theta3
#
# DETAILS:
#   ideal1: prediction preserves the full conditional mean
#   ideal2: prediction omits the X1 signal
#   shift1: prediction omits X1 and adds spurious X3 signal
#   shift2: prediction preserves X2 but shifts the X1 coefficient
#-------------------------------------------------------------------------------
construct_theta <- function(setting, beta1, beta2, shift_value = 0) {
  d <- length(beta1)
  
  if (setting == "ideal1") {
    theta1 <- beta1
    theta2 <- beta2
    theta3 <- rep(0, d)
    
  } else if (setting == "ideal2") {
    theta1 <- rep(0, d)
    theta2 <- beta2
    theta3 <- rep(0, d)
    
  } else if (setting == "shift1") {
    theta1 <- rep(0, d)
    theta2 <- beta2
    theta3 <- sqrt(shift_value) * unit_vec(d)
    
  } else if (setting == "shift2") {
    direction <- unit_vec(d)
    theta1 <- beta1 + shift_value * direction
    theta2 <- beta2
    theta3 <- rep(0, d)
    
  } else {
    stop("Unknown setting: ", setting)
  }
  
  list(theta1 = theta1, theta2 = theta2, theta3 = theta3)
}

#===============================================================================
# DATA GENERATION
#===============================================================================

#-------------------------------------------------------------------------------
# simulate_one_dataset()
#
# PURPOSE:
#   Simulate one dataset for a given setting and sub-setting parameter value.
#
# INPUTS:
#   setting     : one of "ideal1", "ideal2", "shift1", "shift2"
#   param_value : value of the sub-setting parameter
#   n           : sample size
#   p           : total covariate dimension (must be even)
#   prop_lab    : proportion of labeled observations
#   sigma_eps   : standard deviation of the outcome noise
#   total_var   : total variance used to split X1 and X2 variances in ideal
#                 settings
#
# OUTPUTS:
#   Tibble containing:
#     - true outcome y
#     - predicted outcome pred
#     - labeled indicator
#     - x1,...,xp, z1,...,z_(p/2)
#
# ATTRIBUTES:
#   The returned tibble stores the true and predicted coefficient vectors:
#     beta1_true : scalar target coefficient on x1
#     beta1_vec, beta2_vec, theta1_vec, theta2_vec, theta3_vec
#-------------------------------------------------------------------------------
simulate_one_dataset <- function(setting,
                                 param_value,
                                 n = 10000,
                                 p = 10,
                                 prop_lab = 0.10,
                                 sigma_eps = 1,
                                 total_var = 20) {
  stopifnot(p %% 2 == 0)
  
  d <- p / 2
  
  # Generate beta1 and beta2 from the unit sphere
  beta1 <- unit_vec(d)
  beta2 <- unit_vec(d)
  
  # Set variance structure by scenario
  if (setting %in% c("ideal1", "ideal2")) {
    
    # param_value = sigma_X2^2 / sigma_X1^2
    ratio_var <- param_value
    sigma_x1 <- total_var / (1 + ratio_var)
    sigma_x2 <- ratio_var * sigma_x1
    sigma_x3 <- sigma_x2
    shift_value <- 0
    
  } else if (setting == "shift1") {
    
    # param_value = sigma_X3^2 / sigma_X2^2
    sigma_x1 <- 10
    sigma_x2 <- 10
    sigma_x3 <- param_value * sigma_x2
    shift_value <- param_value
    
  } else if (setting == "shift2") {
    
    # param_value = ||theta1 - beta1||
    sigma_x1 <- 10
    sigma_x2 <- 10
    sigma_x3 <- 10
    shift_value <- param_value
    
  } else {
    stop("Unknown setting: ", setting)
  }
  
  covs <- generate_covariates(
    n = n,
    p = p,
    sigma_x1 = sigma_x1,
    sigma_x2 = sigma_x2,
    sigma_x3 = sigma_x3
  )
  
  theta <- construct_theta(
    setting = setting,
    beta1 = beta1,
    beta2 = beta2,
    shift_value = shift_value
  )
  
  eps <- rnorm(n, sd = sigma_eps)
  
  Y <- as.numeric(covs$X1 %*% beta1 + covs$X2 %*% beta2 + eps)
  Yhat <- as.numeric(
    covs$X1 %*% theta$theta1 +
      covs$X2 %*% theta$theta2 +
      covs$X3 %*% theta$theta3
  )
  
  labeled <- rbinom(n, 1, prop_lab)
  
  dat <- tibble(
    y = Y,
    pred = Yhat,
    labeled = labeled
  ) |>
    bind_cols(as.data.frame(covs$X1)) |>
    bind_cols(as.data.frame(covs$X2)) |>
    bind_cols(as.data.frame(covs$X3))
  
  # Store truth and setting metadata as attributes
  attr(dat, "beta1_true") <- beta1[1]
  attr(dat, "beta1_vec")  <- beta1
  attr(dat, "beta2_vec")  <- beta2
  attr(dat, "theta1_vec") <- theta$theta1
  attr(dat, "theta2_vec") <- theta$theta2
  attr(dat, "theta3_vec") <- theta$theta3
  
  dat
}

#===============================================================================
# ESTIMATION
#===============================================================================

#-------------------------------------------------------------------------------
# fit_setting_models()
#
# PURPOSE:
#   Fit the benchmark estimators for a single simulated dataset:
#     - Oracle
#     - Classical
#     - Naive
#     - Chen and Chen (CC), via the {ipd} package
#
# INPUTS:
#   dat : simulated dataset returned by simulate_one_dataset()
#
# OUTPUTS:
#   Tibble with one row per method containing:
#     Method, Estimate, Std.Error, True, Bias, Lower.CI, Upper.CI
#
# NOTES:
#   The scientific target is the coefficient on x1.
#-------------------------------------------------------------------------------
fit_setting_models <- function(dat) {
  
  # Oracle: regress true outcome on x1 using full data
  oracle_fit <- lm(y ~ x1, data = dat)
  
  # Classical: regress true outcome on x1 using labeled subset only
  classical_fit <- lm(y ~ x1, data = dat |> filter(labeled == 1))
  
  # Naive: regress predicted outcome on x1 using full data
  naive_fit <- lm(pred ~ x1, data = dat)
  
  # Chen and Chen via ipd package
  dat_ipd <- dat |>
    mutate(
      set_label = if_else(labeled == 1, "labeled", "unlabeled")
    )
  
  chen_fit <- ipd::ipd(
    y - pred ~ x1,
    method = "chen",
    model = "ols",
    data = dat_ipd,
    label = "set_label"
  )
  
  chen_tidy <- broom::tidy(chen_fit)
  
  true_beta1 <- attr(dat, "beta1_true")
  
  bind_rows(
    tibble(
      Method = "Oracle",
      Estimate = coef(oracle_fit)[["x1"]],
      Std.Error = summary(oracle_fit)$coef["x1", "Std. Error"]
    ),
    tibble(
      Method = "Classical",
      Estimate = coef(classical_fit)[["x1"]],
      Std.Error = summary(classical_fit)$coef["x1", "Std. Error"]
    ),
    tibble(
      Method = "Naive",
      Estimate = coef(naive_fit)[["x1"]],
      Std.Error = summary(naive_fit)$coef["x1", "Std. Error"]
    ),
    chen_tidy |>
      filter(term == "x1") |>
      transmute(
        Method = "IPD Corrected",
        Estimate = estimate,
        Std.Error = std.error
      )
  ) |>
    mutate(
      True = true_beta1,
      Bias = Estimate - True,
      Lower.CI = Estimate - 1.96 * Std.Error,
      Upper.CI = Estimate + 1.96 * Std.Error
    )
}

#===============================================================================
# RUNNER
#===============================================================================

#-------------------------------------------------------------------------------
# run_setting_grid()
#
# PURPOSE:
#   Run one illustrative replicate for each value in a grid of sub-setting
#   parameters within a single scenario.
#
# INPUTS:
#   setting       : one of "ideal1", "ideal2", "shift1", "shift2"
#   param_seq     : vector of sub-setting parameter values
#   n, p          : sample size and total dimension
#   prop_lab      : proportion labeled
#   sigma_eps     : outcome noise SD
#   total_var     : total variance for ideal settings
#   sample_n_plot : number of observations to retain for plotting
#
# OUTPUTS:
#   List with:
#     model_results : stacked model summaries across param_seq
#     plot_data     : sampled data for plotting across param_seq
#
# NOTES:
#   Each value of param_seq gets its own fresh simulated dataset.
#-------------------------------------------------------------------------------
run_setting_grid <- function(setting,
                             param_seq,
                             n = 10000,
                             p = 10,
                             prop_lab = 0.10,
                             sigma_eps = 1,
                             total_var = 20,
                             sample_n_plot = 1000) {
  
  out <- purrr::map(param_seq, function(param_value) {
    
    dat <- simulate_one_dataset(
      setting = setting,
      param_value = param_value,
      n = n,
      p = p,
      prop_lab = prop_lab,
      sigma_eps = sigma_eps,
      total_var = total_var
    )
    
    true_beta1 <- attr(dat, "beta1_true")
    
    model_res <- fit_setting_models(dat) |>
      mutate(
        Setting = setting,
        Param = param_value
      )
    
    dat_plot <- dat |>
      mutate(
        Setting = setting,
        Param = param_value,
        True = true_beta1,
        labeled = factor(labeled, levels = c(0, 1), labels = c("Unlabeled", "Labeled"))
      ) |>
      slice_sample(n = min(sample_n_plot, nrow(dat)))
    
    list(
      model_results = model_res,
      plot_data = dat_plot
    )
  })
  
  list(
    model_results = bind_rows(purrr::map(out, "model_results")),
    plot_data = bind_rows(purrr::map(out, "plot_data"))
  )
}

#===============================================================================
# PLOTTING HELPERS
#===============================================================================

#-------------------------------------------------------------------------------
# make_param_label()
#
# PURPOSE:
#   Create setting-specific, human-readable facet labels for the sub-setting
#   parameter values.
#
# INPUTS:
#   setting : character vector of setting names
#   param   : numeric vector of parameter values
#
# OUTPUTS:
#   Character vector of pretty parameter labels
#-------------------------------------------------------------------------------
# make_param_label <- function(setting, param) {
# 
#   case_when(
#     setting %in% c("ideal1", "ideal2") ~
#       paste0("\u03C3\u00B2[X[\u2082]] / \u03C3\u00B2[X[\u2081]] = ", param),
# 
#     setting == "shift1" ~
#       paste0("\u03C3\u00B2[X[\u2083]] / \u03C3\u00B2[X[\u2082]] = ", param),
# 
#     setting == "shift2" ~
#       paste0("\u2016\u03B8\u2081 \u2212 \u03B2\u2081\u2016 = ", param),
# 
#     TRUE ~ paste0("Parameter = ", param)
#   )
# }

make_param_label <- function(setting, param) {
  
  case_when(
    setting %in% c("ideal1", "ideal2") ~
      paste0("sigma[X[2]]^{2}/sigma[X[1]]^{2}==", param),
    
    setting == "shift1" ~
      paste0("sigma[X[3]]^{2}/sigma[X[2]]^{2}==", param),
    
    setting == "shift2" ~
      paste0("theta[1] - beta[1] == ", param),
    
    TRUE ~ paste0("Parameter = ", param)
  )
}

#-------------------------------------------------------------------------------
# plot_setting_data()
#
# PURPOSE:
#   Plot true and predicted outcomes against x1 across settings and sub-settings.
#
# INPUTS:
#   plot_data : stacked plotting data returned by run_setting_grid()
#
# OUTPUTS:
#   ggplot object
#-------------------------------------------------------------------------------

setting_labs <- c("ideal1" = "Ideal~Setting~1",
                  "ideal2" = "Ideal~Setting~2",
                  "shift1" = "Distributional~Shift~1",
                  "shift2" = "Distributional~Shift~2")

plot_setting_data <- function(plot_data) {
  
  dat_long <- bind_rows(
    plot_data |>
      transmute(
        Setting,
        Param,
        labeled,
        x1,
        value = y,
        Outcome = "True"
      ),
    plot_data |>
      transmute(
        Setting,
        Param,
        labeled,
        x1,
        value = pred,
        Outcome = "Predicted"
      )
  ) |>
    mutate(
      SettingLabel = factor(
        Setting,
        levels = names(setting_labs),
        labels = setting_labs
      ),
      ParamLabel = make_param_label(Setting, Param)
    )
  
  ggplot(dat_long, aes(x = x1, y = value, color = Outcome)) +
    geom_point(alpha = 0.25, size = 0.9) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
    facet_grid(SettingLabel ~ ParamLabel, scales = "free_y", 
      labeller = label_parsed) +
    scale_color_manual(
      values = c(
        "True" = "#56B4E9",
        "Predicted" = "#E69F00"
      )
    ) +
    labs(
      x = expression(X[1]),
      y = "Outcome\n",
      color = "Outcome",
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      strip.background = element_rect(fill = "gray95")
    )
}

#-------------------------------------------------------------------------------
# plot_model_forest()
#
# PURPOSE:
#   Create a forest plot of coefficient estimates and 95% confidence intervals
#   across methods, settings, and sub-settings.
#
# INPUTS:
#   model_results : stacked model summaries returned by run_setting_grid()
#
# OUTPUTS:
#   ggplot object
#-------------------------------------------------------------------------------
plot_model_forest <- function(model_results) {
  
  model_results |>
    mutate(
      SettingLabel = factor(Setting, names(setting_labs), setting_labs),
      Method = factor(
        Method,
        levels = c("Oracle", "Classical", "Naive", "IPD Corrected")
      ),
      ParamLabel = make_param_label(Setting, Param)
    ) |>
    ggplot(aes(x = Estimate, y = Method, color = Method)) +
    geom_vline(aes(xintercept = True),
               linetype = 2,
               color = "gray50",
               linewidth = 0.8) +
    geom_linerange(
      aes(xmin = Lower.CI, xmax = Upper.CI),
      linewidth = 5
    ) +
    geom_point(size = 3, fill = "white", color = "white") +
    facet_grid(SettingLabel ~ ParamLabel, scales = "free_x", labeller = label_parsed) +
    scale_y_discrete(limits = rev) +
    scale_color_manual(
      values = c(
        "Oracle" = "black",
        "Classical" = "#56B4E9",
        "Naive" = "#E69F00",
        "IPD Corrected" = "#1B365D"
      )
    ) +
    labs(
      x = expression("\nEstimates and 95% Confidence Intervals for " * beta[1],
      y = "Method\n",
      color = "Method:")
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      strip.background = element_rect(fill = "gray95")
    )
}

#-------------------------------------------------------------------------------
# plot_scenario_panel()
#
# PURPOSE:
#   Create a vertically stacked visualization for a single scenario, displaying
#   both raw data and model estimation results side by side.
#
# INPUTS:
#   setting_name  : one of "ideal1", "ideal2", "shift1", "shift2"
#   model_results : tibble of model summaries (from run_setting_grid)
#   plot_data     : tibble of plotting data (from run_setting_grid)
#
# OUTPUTS:
#   patchwork object combining data scatter plot and forest plot
#
# DETAILS:
#   The output combines two plots:
#     1. Top: scatter plots of true vs predicted outcomes by sub-setting
#     2. Bottom: forest plot of coefficient estimates and CIs by method
#
#   This allows visual inspection of both data characteristics and estimation
#   performance in a single panel per scenario.
#
# REFERENCES:
#   Uses helper functions make_param_label, plot_setting_data, plot_model_forest
#
#-------------------------------------------------------------------------------
plot_scenario_panel <- function(setting_name,
                                model_results,
                                plot_data) {

  # Create descriptive title based on setting
  scenario_title <- case_when(
    setting_name == "ideal1" ~
      "Ideal Setting 1: predictions preserve the true regression structure",
    setting_name == "ideal2" ~
      "Ideal Setting 2: predictions omit signal in x₁",
    setting_name == "shift1" ~
      "Distributional Shift 1: predictions include spurious signal",
    setting_name == "shift2" ~
      "Distributional Shift 2: coefficient drift in x₁",
    TRUE ~ setting_name
  )

  # Filter results and data for this scenario
  scenario_results <- model_results |>
    filter(Setting == setting_name)

  scenario_data <- plot_data |>
    filter(Setting == setting_name)

  # Create data plot with customized theme
  p_data <- plot_setting_data(scenario_data) +
    theme(
      legend.position = "right",
      strip.background.x = element_rect(fill = "#56B4E9"),
      strip.text.x = element_text(face = "bold", color = "white"),
      strip.background.y = element_blank(),
      strip.text.y = element_blank()
    )

  # Create forest plot with matching theme
  p_forest <- plot_model_forest(scenario_results) +
    theme(
      legend.position = "right",
      strip.background = element_blank(),
      strip.text = element_blank()
    )

  # Stack plots vertically using patchwork
  (p_data / p_forest)
}

#===============================================================================
# END OF simulated_helpers.R
#===============================================================================

