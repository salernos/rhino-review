#===============================================================================
#
#  PROGRAM: bmi.R
#
#  PURPOSE:
#    Analyzes obesity classification using BMI and waist circumference as 
#    proxies compared to DXA (Dual-energy X-ray Absorptiometry) % body fat 
#    measurements. Demonstrates inference with predicted data (IPD) methods 
#    for classification error correction in epidemiological studies.
#
#  INPUT DATA:
#    - data/NHANES.RData: National Health and Nutrition Examination Survey data
#
#  OUTPUTS:
#    - output/bmi_scatter.png: Scatter plots showing proxy vs DXA measurements
#    - output/bmi_forest.png: Coefficient estimates comparing approaches
#
#  DESCRIPTION:
#    The script performs two main analyses:
#
#    FIGURE 1: Scatter plot analysis
#      - Compares BMI and waist circumference (proxies) to DXA % body fat
#      - Shows agreement between proxy- and DXA-based obesity classification
#      - Stratified by sex due to different obesity thresholds
#
#    FIGURE 2: Regression coefficient estimation
#      - Compares coefficients estimated using proxies alone (naive) vs
#        corrected estimates using IPD methods
#      - Models association of sex with obesity status
#      - Uses labeled data (2017-2018) and unlabeled data (2021-2023)
#
#  UPDATED: 2026-06-02
#
#===============================================================================

#===============================================================================
# SETUP
#===============================================================================

#- To install required packages, uncomment:

# install.packages(
#   c("ipd", "here", "patchwork", "broom", 
#     "scales", "ggh4x", "tidytext", "tidyverse")
# )

#- Load required packages

suppressPackageStartupMessages({
  library(ipd)
  library(here)
  library(patchwork)
  library(broom)
  library(scales)
  library(ggh4x)
  library(tidytext)
  library(tidyverse)
})

#===============================================================================
# DATA LOADING AND PREPARATION
#===============================================================================

#- Load NHANES data with BMI, waist circumference, and DXA measurements

load(here("data", "NHANES.RData"))

#===============================================================================
# FIGURE 1: OBESITY CLASSIFICATION AGREEMENT BY SEX AND MEASUREMENT TYPE
#===============================================================================

#- Prepare data for scatter plot
#- Compare proxy measures (BMI, WC) to DXA measurement

dat <- NHANES |>
  dplyr::filter(Cohort == "2017-2018") |>
  dplyr::select(DXDTOPF, BMXBMI, BMXWAIST, Sex) |>
  pivot_longer(c(BMXBMI, BMXWAIST)) |>
  mutate(
    name = fct_recode(
      name,
      "Body Mass Index" = "BMXBMI",
      "Waist Circumference" = "BMXWAIST"
    )
  )

#- Define obesity thresholds for each measurement and sex
#- BMI >= 30 is standard for both sexes
#- Waist circumference thresholds differ by sex (NHLBI guidelines)
#- DXA thresholds also differ by sex

cut_dat <- tibble::tribble(
  ~name,                 ~Sex,      ~x_cut,  ~y_cut,
  "Body Mass Index",     "Female",   30,     42,
  "Body Mass Index",     "Male",     30,     30,
  "Waist Circumference", "Female",   88,     42,
  "Waist Circumference", "Male",    102,     30
)

#- Apply thresholds to create obesity classifications

dat2 <- dat |>
  left_join(cut_dat, by = c("name", "Sex")) |>
  mutate(
    obese_dxa = DXDTOPF >= y_cut,
    obese_proxy = value >= x_cut,
    agree = obese_dxa == obese_proxy
  )

#- Define shaded regions for visualization
#- Vertical rectangle: proxy-defined obese region

rect_y <- cut_dat |>
  mutate(xmin = -Inf, xmax = Inf, ymin = y_cut, ymax = Inf)

#- Horizontal rectangle: DXA-defined obese region

rect_x <- cut_dat |>
  mutate(xmin = x_cut, xmax = Inf, ymin = -Inf, ymax = Inf)

#- Calculate agreement percentage for annotation

agree_dat <- dat2 |>
  group_by(name, Sex) |>
  summarise(acc = mean(agree, na.rm = TRUE), .groups = "drop") |>
  mutate(
    x = -Inf,
    y = -Inf,
    label = paste0("Agreement: ", percent(acc, accuracy = 0.1))
  )

#--- Create Scatter Plot -------------------------------------------------------

bmi_plt1 <- ggplot(dat2, aes(x = value, y = DXDTOPF)) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    data = rect_x, inherit.aes = FALSE, fill = "#E69F00", alpha = 0.12, 
    color = NA) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    data = rect_y, inherit.aes = FALSE, fill = "#56B4E9", alpha = 0.12,
    color = NA) +
  geom_vline(aes(xintercept = x_cut), data = cut_dat, inherit.aes = FALSE,
    linetype = 2, color = "#E69F00") +
  geom_hline(aes(yintercept = y_cut),
    data = cut_dat, inherit.aes = FALSE, linetype = 2, color = "#56B4E9") +
  geom_point(alpha = 0.55, size = 1.3, color = "grey25") +
  annotate("text", x = Inf, y = -Inf, label = "Obese (Proxy)", 
    color = "#E69F00", size = 3, fontface = "bold", hjust = 1.1, vjust = -1) +
  annotate("text", x = -Inf, y = Inf, label = "Obese (% Body Fat)",
    color = "#56B4E9", size = 3, fontface = "bold", hjust = -0.1, vjust = 2) +
  annotate("text", x = Inf, y = Inf, label = "Obese (Both)",
    color = "grey50", size = 3, fontface = "bold", hjust = 1.1, vjust = 2) +
  geom_label(aes(x = x, y = y, label = label),
    data = agree_dat, inherit.aes = FALSE, size = 3.1, linewidth = 0.15,
    fill = "grey25", color = "white", fontface = "bold", hjust = 0, 
    vjust = -0.5) +
  facet_nested(~ name + Sex, scales = "free_x", solo_line = TRUE) +
  labs(
    x = "\nBody Mass Index (kg/m²) or Waist Circumference (cm)",
    y = "% Body Fat\n") +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    ggh4x.facet.nestline = element_line(),
    strip.text = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(face = "bold"))

print(bmi_plt1)

#- Save Figure 1

ggsave(
  filename = here("output", "bmi_scatter.png"),
  plot = bmi_plt1,
  width = 16,
  height = 5,
  dpi = 300
)

#===============================================================================
# FIGURE 2: COEFFICIENT COMPARISON - NAIVE VS IPD-CORRECTED ESTIMATES
#===============================================================================

#- Create obesity classification variables with sex-specific thresholds

NHANES2 <- NHANES |>
  mutate(
    #- BMI-based obesity (standard cutoff: 30)
    obese_BMI = BMXBMI >= 30,

    #- Waist circumference-based obesity (sex-specific)
    obese_WC = case_when(
      Sex == "Male" & BMXWAIST >= 102 ~ TRUE,
      Sex == "Female" & BMXWAIST >= 88 ~ TRUE,
      .default = FALSE
    ),

    #- DXA-based obesity (sex-specific thresholds)
    obese_DXA = case_when(
      is.na(DXDTOPF) ~ NA,
      Sex == "Male" & DXDTOPF > 30 ~ TRUE,
      Sex == "Female" & DXDTOPF > 42 ~ TRUE,
      .default = FALSE
    )
  )

#- Separate labeled (with DXA measurements) and unlabeled data

labeled <- NHANES2 |>
  dplyr::filter(Cohort == "2017-2018")

unlabeled <- NHANES2 |>
  dplyr::filter(Cohort == "2021-2023")

#- Combine for IPD analysis

combined <- bind_rows(
  labeled |> mutate(set_label = "labeled"),
  unlabeled |> mutate(set_label = "unlabeled")
)

#--- Fit PSPA MODELS -----------------------------------------------------------

ipd_bmi_df <- ipd(
  formula = obese_DXA - obese_BMI ~ Sex,
  method = "pspa",
  model = "logistic",
  data = combined,
  label = "set_label"
) |>
  tidy() |>
  mutate(method = "PSPA (BMI)")

ipd_wc_df <- ipd(
  formula = obese_DXA - obese_WC ~ Sex,
  method = "pspa",
  model = "logistic",
  data = combined,
  label = "set_label"
) |>
  tidy() |>
  mutate(method = "PSPA (WC)")

#--- Fit Naive Models ----------------------------------------------------------

naive_bmi_df <- glm(
  obese_BMI ~ Sex,
  family = binomial,
  data = unlabeled
) |>
  broom::tidy() |>
  mutate(method = "Naive (BMI)")

naive_wc_df <- glm(
  obese_WC ~ Sex,
  family = binomial,
  data = unlabeled
) |>
  broom::tidy() |>
  mutate(method = "Naive (WC)")

#--- Fit Classical Model -------------------------------------------------------

class_df <- glm(
  obese_DXA ~ Sex,
  family = binomial,
  data = labeled
) |>
  broom::tidy() |>
  mutate(method = "Classical (DXA)")

#--- Combine Results -----------------------------------------------------------

coef_df <- bind_rows(
  ipd_bmi_df, ipd_wc_df, naive_bmi_df, naive_wc_df, class_df) |>
  dplyr::filter(term != "(Intercept)") |>
  mutate(
    method = factor(method),
    lwr = estimate - 1.96 * std.error,
    upr = estimate + 1.96 * std.error)

#--- Create Figure 2: Sex Coefficient Comparison -------------------------------

bmi_plt2 <- coef_df |>
  dplyr::filter(grepl("Sex", term)) |>
  mutate(term = "Sex (Female vs. Male)") |>
  ggplot(aes(x = term, y = estimate, ymin = lwr, ymax = upr, 
      color = method, fill = method, shape = method)) +
    theme_minimal() +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_linerange(size = 5, position = position_dodge(width = 0.85), 
      alpha = 0.5) +
    geom_point(size = 3, color = "white", stroke = 1,
      position = position_dodge(width = 0.85)) +
    scale_x_discrete(limits = rev, drop = TRUE) +
    scale_fill_manual(values = c(
      "Classical (DXA)" = "#009E73",
      "Naive (BMI)" = "#56B4E9",
      "Naive (WC)" = "#E69F00",
      "PSPA (BMI)" = "#56B4E9",
      "PSPA (WC)" = "#E69F00")) +
    scale_color_manual(values = c(
      "Classical (DXA)" = "#009E73",
      "Naive (BMI)" = "#56B4E9",
      "Naive (WC)" = "#E69F00",
      "PSPA (BMI)" = "#56B4E9",
      "PSPA (WC)" = "#E69F00")) +
    scale_shape_manual(values = c(
      "Classical (DXA)" = 21,
      "Naive (BMI)" = 21,
      "Naive (WC)" = 21,
      "PSPA (BMI)" = 24,
      "PSPA (WC)" = 24)) +
    ylim(-3.5, 3.5) +
    labs(
      x = NULL,
      y = "\nLog-Odds Estimate (95% CI)",
      color = "Model Type",
      fill = "Model Type",
      shape = "Model Type") +
    coord_flip() +
    theme(
      legend.position = "bottom",
      axis.title.x = element_text(face = "bold"),
      axis.text.y = element_text(face = "bold"))

print(bmi_plt2)

#- Save Figure 2

ggsave(
  filename = here("output", "bmi_forest.png"),
  plot = bmi_plt2,
  width = 16,
  height = 5,
  dpi = 300
)

#===============================================================================
# SESSION INFORMATION
#===============================================================================

sessionInfo()
