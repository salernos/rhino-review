# Do We Really Even Need Data? A Modern Look at Drawing Inference with Predicted Data

This repository contains all code and data necessary to reproduce the analyses 
and results presented in the manuscript, "Do We Really Even Need Data? A Modern 
Look at Drawing Inference with Predicted Data."

## Overview

Artificial intelligence and machine learning are increasingly used to "fill in" 
missing or expensive data, by predicting data points we cannot directly observe. 
Those predictions can be accurate for individuals, yet still mislead scientific 
conclusions if we treat them as if they were real measurements. This review 
explains why predictions can carry bias into analyses, make uncertainty look 
smaller than it is, and subtly distort relationships between variables. We then 
show how a new class of methods seeks to address these issues by intervening at 
different points in the analysis pipeline.

## Repository Structure

```
rhino-review/
├── README.md                    # This file
├── rhino-review.Rproj           # RStudio project file
├── code/
│   ├── alphafold.R              # AlphaFold protein predictions analysis
│   ├── bmi.R                    # NHANES obesity classification analysis
│   ├── simulated.R              # Supplemental simulation examples
│   └── simulated_helpers.R      # Helper functions for simulations
├── data/
│   ├── AlphaFold.RData          # AlphaFold example data
│   ├── AlphaFold.rds            # AlphaFold example data (RDS format)
│   ├── NHANES.RData             # NHANES example data
│   └── NHANES.rds               # NHANES example data (RDS format)
└── output/
    └── alphafold_forest.png     # AlphaFold forest plot
    ├── bmi_scatter.png          # NHANES scatter plot
    ├── bmi_forest.png           # NHANES forest plot
    ├── sim_results.csv          # Simulation model results
    ├── sim_data.png             # Simulation scatter plots of outcomes
    ├── sim_forest.png           # Simulation forest plots
    ├── sim_panels.png           # Simulation combined visualization
    ├── ideal1.png               # Simulation individual scenario plot 
    ├── ideal2.png               # Simulation individual scenario plot 
    ├── shift1.png               # Simulation individual scenario plot 
    └── shift2.png               # Simulation individual scenario plot 
```

## Getting Started

### System Requirements

- **R**: Version 4.1 or higher
- **Operating System**: Windows, macOS, or Linux

### Required R Packages

Install the following packages before running the analyses:

```R
install.packages(c(
  "tidyverse",      # Data manipulation and visualization
  "broom",          # Model result tidying
  "patchwork",      # Multi-panel figure composition
  "here",           # Project-relative file paths
  "scales",         # Ggplot2 scale utilities
  "ggh4x",          # Extended ggplot2 functionality
  "tidytext",       # Text mining utilities
  "future",         # Parallel processing
  "furrr",          # Functional programming with futures
  "MASS"            # Multivariate normal generation
))

# Install the ipd package
devtools::install_github("ipd-tools/ipd")
```

### Quick Start

1. **Open the RStudio Project**
   ```
   Open rhino-review.Rproj in RStudio
   ```

2. **Install dependencies**
   ```
   Manually install the packages listed above
   ```

3. **Run individual analyses** (from the project root directory):
   ```R
   # AlphaFold protein predictions (5 minutes)
   source("code/alphafold.R")
   
   # NHANES obesity classification (5 minutes)
   source("code/bmi.R")
   
   # Simulation examples (5 minutes)
   source("code/simulated.R")
   ```

## Contributing and Issues

For questions, suggestions, or to report issues, please submit an issue on 
GitHub or contact Stephen Salerno ([salerno.s@wustl.edu](salerno.s@wustl.edu))

## Usage

This code and documentation are provided for reproducible research purposes. 

---

**Last Updated**: 2026-04-18  
**Repository Version**: 1.0  
**R Version**: 4.1+  
