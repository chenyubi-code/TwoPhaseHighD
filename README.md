# TwoPhaseHighD

### A Two-Stage Modeling Approach to Risk Prediction with High-Dimensional Two-Phase Data

R code for the simulation study and real-data application presented in the accompanying paper.

![Two-stage risk prediction for 180-day mortality in an oncology cohort. An EHR risk score is recalibrated using patient-reported outcomes available for a subset of patients.](two-stage-risk-prediction.png)

[Overview](#overview) · [Repository structure](#repository-structure) · [Simulation study](#simulation-study) · [Getting started](#getting-started) · [Real-data application](#real-data-application) · [Manuscript guide](#correspondence-with-the-manuscript)

---

## Overview

The outcome `Y` and high-dimensional phase I predictors `X` are observed for everyone. Phase II predictors `Z` are observed only when `R = 1`.

- **Stage I** estimates a risk score from `X` using adaptive lasso or Super Learner with two-fold sample splitting.
- **Stage II** recalibrates the score and adds `Z`, using an offset to adjust for phase II availability.

## Repository structure

| File or directory | Purpose |
|---|---|
| [`Format_Data.R`](Format_Data.R) | Generate coefficients, complete data and availability indicators |
| [`Model_Estimation.R`](Model_Estimation.R) | Fit risk and availability models and estimate coefficient variances |
| [`Model_Evaluation.R`](Model_Evaluation.R) | Estimate the area under the ROC curve (AUC) and its variance |
| [`Simulation_Run/`](Simulation_Run/) | One script per scenario |
| [`Data_Analysis.R`](Data_Analysis.R) | Five-fold cross-validation of full-population AUC |

## Simulation study

### Simulation settings

The **18 scenarios** combine the following settings.

| Setting | Values |
|---|---|
| Availability mechanism | Linear (`Linear`), single-index (`Single`) or simple random sampling (`SRS`) |
| Target availability of `Z` | 5% or 20% |
| Correlation between adjacent predictors (`rho`) | 0, 0.3 or 0.5 |

Each scenario runs 1,000 repetitions with 10,000 subjects, 20% target outcome prevalence, 300 phase I predictors (10 nonzero coefficients) and 3 phase II predictors.

### Comparison methods

- Each **fully observed benchmark** reuses its learner's Stage I score and fits Stage II with `Z` available for everyone.
- **Complete-case (CC) analysis** uses adaptive lasso in Stage I. Both stages and the simulated CC AUC use only subjects with `R = 1`.

## Getting started

### Download the repository

```bash
git clone https://github.com/chenyubi-code/TwoPhaseHighD.git
cd TwoPhaseHighD
```

### Install dependencies

Start R in the repository root. Install the simulation dependencies once.

```r
install.packages(c(
  "MASS", "gam", "nleqslv", "MESS", "glmnet", "numDeriv",
  "SuperLearner", "randomForest", "rpart", "nnet"
))
```

For the real-data example alone, install `glmnet`.

### Run a simulation scenario

[`Linear_R005_rho0.R`](Simulation_Run/Linear_R005_rho0.R) uses linear availability, a 5% target and `rho = 0`. For a trial run, set `m <- 1` inside the script.

```r
source("Simulation_Run/Linear_R005_rho0.R")
names(simulation_results)
saveRDS(simulation_results, "Linear_R005_rho0_results.rds")
```

### Simulation output

In `simulation_results`, coefficient matrices are `m × 5` (intercept, Stage I score and three `Z` coefficients). AUC matrices are `1 × m`.

| Method or quantity | Coefficients | AUC |
|---|---|---|
| Proposed (adaptive lasso) | `Coef` | `Auc` |
| Adaptive lasso asymptotic variances | `Var_coef` | `Var_auc` |
| Adaptive lasso benchmark | `Two_stage_coef` | `Two_stage_auc` |
| Complete cases | `CC_coef` | `CC_auc` |
| Proposed (Super Learner) | `SL_coef` | `SL_auc` |
| Super Learner benchmark | `SL_benchmark_coef` | `SL_benchmark_auc` |

## Real-data application

### Analysis workflow

The study combined electronic health records and patient surveys to predict 180-day mortality among oncology patients at the University of Pennsylvania Health System.

`five_fold_auc()` stratifies five folds by `Y` and `R`. Within each training set, Stage I uses adaptive lasso with two-fold sample splitting. All four AUC estimates target the full population, including the availability-adjusted CC estimates.

### Input data

Supply a `study` list with consistent subject order.

| Input | Description |
|---|---|
| `X` | Fully observed numeric phase I matrix |
| `Z` | Numeric phase II matrix. Missing values are allowed when `R = 0`. |
| `Y`, `R` | Binary outcome and phase II availability vectors (0/1) |
| `xr` | Column indices of `X` for availability model II (10 in the study) |

### Example usage

```r
source("Data_Analysis.R")
study <- readRDS("analysis_data.rds")  # Your own prepared data
auc_by_fold <- with(study, five_fold_auc(X, Z, Y, R, xr))
cbind(mean = colMeans(auc_by_fold), sd = apply(auc_by_fold, 2, sd))
```

### Output

The five rows represent held-out folds. Columns are `Two-Stage I`, `Two-Stage II`, `Two-Stage CC (I)` and `Two-Stage CC (II)`.

Availability model I fits a residual spline within each outcome group. Model II adds the `X` columns indexed by `xr`. Both CC columns use the same risk predictions.

### Data availability

Patient-level data are not publicly available because of privacy, ethical and institutional restrictions. The script illustrates AUC estimation with your own data.

## Correspondence with the manuscript

| Manuscript results | Relevant scripts or outputs |
|---|---|
| Tables 1–2 | Adaptive lasso results and benchmarks from `Linear_*.R` |
| Figure 1 and Appendix Figure A1 | `Auc`, `CC_auc` and `Two_stage_auc` from `Linear_*.R` |
| Appendix Tables A2–A3 | `SRS_*.R` |
| Appendix Tables A4–A5 | `Single_*.R` |
| Appendix Tables A8–A9 | Super Learner results and benchmarks from `Linear_*.R` |
| Table 3 (AUC) | First three columns of `five_fold_auc()` |
