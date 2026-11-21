# TwoPhaseHighD

### A Two-Stage Modeling Approach to Risk Prediction with High-Dimensional Two-Phase Data

R code for the simulation study and real-data application presented in the accompanying paper.

![Two-stage risk prediction for 180-day mortality in an oncology cohort. An EHR risk score is recalibrated using patient-reported outcomes available for a subset of patients.](two-stage-risk-prediction.png)

[Overview](#overview) · [Repository structure](#repository-structure) · [Simulation settings](#simulation-settings) · [Getting started](#getting-started) · [Real-data application](#real-data-application)

---

## Overview

This repository implements a two-stage modeling framework for risk prediction with high-dimensional two-phase data. It includes:

- **The proposed method**, with adaptive lasso or Super Learner used in stage I.
- **Comparison methods**, including a two-stage benchmark fitted to fully observed simulated data and complete-case (CC) analysis.
- **Model evaluation**, including log-odds ratio and area under the receiver operating characteristic curve (AUC) estimation.

The adaptive-lasso implementation also provides asymptotic variance estimates for the log-odds ratios and AUC. The Super Learner implementation provides point estimates.

## Repository structure

```text
TwoPhaseHighD/
├── README.md
├── Format_Data.R          # Simulated data generation and formatting
├── Model_Estimation.R     # Model fitting and coefficient estimation
├── Model_Evaluation.R     # AUC estimation and evaluation
├── Simulation_Run/        # Scripts for 18 simulation scenarios
│   ├── Linear_*.R         # Linear missingness mechanism
│   ├── Single_*.R         # Single-index missingness mechanism
│   └── SRS_*.R            # Simple random sampling
└── Data_Analysis.R        # Real-data analysis workflow
```

| File or directory | Description |
| :--- | :--- |
| [`Format_Data.R`](Format_Data.R) | Functions for generating simulated datasets and phase-II observation indicators. |
| [`Model_Estimation.R`](Model_Estimation.R) | Functions for fitting the proposed method with adaptive lasso or Super Learner in stage I, as well as the two-stage benchmark and CC models. Includes asymptotic variance estimation for the adaptive-lasso implementation. |
| [`Model_Evaluation.R`](Model_Evaluation.R) | Functions for estimating AUC for the proposed and comparison methods, including asymptotic variance estimation for the proposed adaptive-lasso method. |
| [`Simulation_Run/`](Simulation_Run/) | Scenario-specific scripts for generating data, fitting models, and collecting simulation results. |
| [`Data_Analysis.R`](Data_Analysis.R) | Code illustrating the real-data application using electronic health records and patient survey information. |

## Simulation settings

The simulation study covers **18 scenarios**, defined by combinations of the following design factors:

| Design factor | Settings |
| :--- | :--- |
| Missingness mechanism | Linear, single-index (`Single`), or simple random sampling (`SRS`) |
| Availability of phase-II predictors `Z` | 5% or 20% |
| Correlation parameter `rho` | 0, 0.3, or 0.5 |

Scenario filenames encode these settings. For example:

```text
Linear_R005_rho03.R
│      │    └── Correlation parameter: 0.3
│      └─────── Availability of Z: 5%
└────────────── Linear missingness mechanism
```

Each script generates simulated data, fits the proposed and comparison models, and collects coefficient and AUC estimates. The proposed adaptive-lasso method additionally returns asymptotic variance estimates.

## Getting started

### 1. Download the repository

Clone the repository, or download it as a ZIP file from GitHub:

```bash
git clone https://github.com/chenyubi-code/TwoPhaseHighD.git
cd TwoPhaseHighD
```

### 2. Install the R dependencies

The simulation scripts and their configured Super Learner library use the following packages:

```r
install.packages(c(
  "MASS",
  "gam",
  "nleqslv",
  "MESS",
  "glmnet",
  "numDeriv",
  "SuperLearner",
  "randomForest",
  "rpart",
  "nnet"
))
```

The `splines` package is included with R.

### 3. Run a simulation scenario

Start R with the repository root as the working directory. The scenario scripts use relative paths to load the helper files.

Load Super Learner and the spline functions before sourcing a scenario; the script loads its other packages:

```r
library(SuperLearner)
library(splines)

# Example: linear missingness, 5% availability of Z, rho = 0
source("Simulation_Run/Linear_R005_rho0.R")

# Inspect and save the results
names(simulation_results)
saveRDS(simulation_results, file = "Linear_R005_rho0_results.rds")
```

> **Runtime:** The example scenario is configured for 1,000 simulation iterations (`m <- 1000`) and may take substantial time to complete. For an initial trial, reduce `m` **inside the scenario script** before running it. Restore the original value for the full simulation study.

### 4. Inspect the output

The scenario scripts collect results in the `simulation_results` object:

```text
simulation_results
├── Coef / Var_coef         # Proposed adaptive-lasso method: coefficients and variances
├── Auc / Var_auc           # Proposed adaptive-lasso method: AUC and variance
├── Two_stage_coef          # Fully observed two-stage benchmark: coefficients
├── Two_stage_auc           # Fully observed two-stage benchmark: AUC
├── CC_coef / CC_auc        # Complete-case analysis: coefficients and AUC
└── SL_coef / SL_auc        # Proposed Super Learner method: coefficients and AUC
```

Results remain in the R session unless explicitly saved, for example with `saveRDS()` as shown above.

## Real-data application

[`Data_Analysis.R`](Data_Analysis.R) illustrates the application of the proposed method to mortality risk prediction among oncology patients. The analysis combines electronic health records from the **University of Pennsylvania Health System (UPHS)** with patient survey information.

> **Data availability:** The patient-level data are not publicly available because of privacy, ethical, and institutional restrictions. The script is provided to illustrate the analytical workflow; the real-data results cannot be reproduced from this public repository alone.

