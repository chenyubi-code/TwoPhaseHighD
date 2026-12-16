### Scenario: Single-index, P(R=1)=0.05, rho=0.5 ####################################################################################

library(MASS)
library(gam)
library(nleqslv)
library(MESS)
library(glmnet)
library(numDeriv)
library(SuperLearner)
source("Format_Data.R")
source("Model_Estimation.R")
source("Model_Evaluation.R")

###################################################  Set Parameters #########################################################

N <- 10000
dim_X <- 300
rho <- 0.5
prob_y <- 0.2  # Target prevalence and spline knot for controls
m <- 1000      # Simulation repetitions
nfold <- 2     # Stage I sample splitting

# Outcome model and joint covariance of X and Z (Equation 9).
phi_0 <- -2.078
theta <- rep(c(log(2), -log(1.8), log(1.6), -log(1.4), log(1.2)), 2)
phi_Z <- c(log(1.5), log(2), -log(1.8))
dim_Z <- length(phi_Z)
phi <- generate_coefficients(dim_X, theta, phi_Z)
Sigma <- stats::toeplitz(rho^(seq_len(dim_X + dim_Z) - 1))

# Phase II availability intercepts for Y = 0 and Y = 1, targeting 5% in each group.
intercepts <- c(-10.495, -11.245)
n_availability <- ceiling(sqrt(dim_X))

# Super Learner library
SL.library <- c(
  "SL.glm",
  "SL.glmnet",
  "SL.randomForest",
  "SL.rpart",
  "SL.nnet"
)

###################################################  Fit Models #########################################################

results_list <- vector("list", m)

for (iter in 1:m) {
  cat("Running iteration:", iter, "\n")

  set.seed(iter)

  data.full <- generate_full_data(N, Sigma, phi_0, phi)
  data.full <- generate_availability(
    data.full, "single_index", intercepts = intercepts, n_availability = n_availability
  )

  # Proposed method with adaptive lasso, including coefficient and AUC inference.
  stage_I <- stage_I_adaptive_lasso(data.full)
  availability <- fit_phase_II_availability(data.full, stage_I$prob_I, prob_y)
  stage_II <- stage_II_proposed(data.full, stage_I$score, availability)
  inference <- stage_II_variance(data.full, stage_I, availability, stage_II)
  auc_fit <- proposed_auc_variance(data.full, stage_II, availability, inference)

  # Fully observed benchmark using the same adaptive lasso score.
  benchmark <- stage_II_logistic(data.full, stage_I$score)
  benchmark_auc <- model_auc(benchmark$risk)

  # Fit both stages on complete cases.
  data.cc <- data.full[data.full$R == 1, , drop = FALSE]
  cc_stage_I <- stage_I_adaptive_lasso(data.cc)
  cc_fit <- stage_II_logistic(data.cc, cc_stage_I$score)
  cc_auc <- model_auc(cc_fit$risk)

  # Super Learner uses the same availability and Stage II models.
  sl_stage_I <- stage_I_super_learner(data.full, SL.library)
  sl_availability <- fit_phase_II_availability(data.full, sl_stage_I$prob_I, prob_y)
  sl_stage_II <- stage_II_proposed(data.full, sl_stage_I$score, sl_availability)
  sl_auc <- proposed_auc(data.full, sl_stage_II)

  # Fully observed benchmark using the same Super Learner score.
  sl_benchmark <- stage_II_logistic(data.full, sl_stage_I$score)
  sl_benchmark_auc <- model_auc(sl_benchmark$risk)

  results_list[[iter]] <- list(
    coef = stage_II$beta,
    var_coef = inference$var,
    auc = auc_fit$auc,
    var_auc = auc_fit$var,
    two_stage_coef = benchmark$beta,
    two_stage_auc = benchmark_auc$auc,
    cc_coef = cc_fit$beta,
    cc_auc = cc_auc$auc,
    sl_coef = sl_stage_II$beta,
    sl_auc = sl_auc$auc,
    sl_benchmark_coef = sl_benchmark$beta,
    sl_benchmark_auc = sl_benchmark_auc$auc
  )
}

Coef <- t(sapply(results_list, function(x) x$coef))
Var_coef <- t(sapply(results_list, function(x) x$var_coef))
Auc <- t(sapply(results_list, function(x) x$auc))
Var_auc <- t(sapply(results_list, function(x) x$var_auc))
Two_stage_coef <- t(sapply(results_list, function(x) x$two_stage_coef))
Two_stage_auc <- t(sapply(results_list, function(x) x$two_stage_auc))
CC_coef <- t(sapply(results_list, function(x) x$cc_coef))
CC_auc <- t(sapply(results_list, function(x) x$cc_auc))
SL_coef <- t(sapply(results_list, function(x) x$sl_coef))
SL_auc <- t(sapply(results_list, function(x) x$sl_auc))
SL_benchmark_coef <- t(sapply(results_list, function(x) x$sl_benchmark_coef))
SL_benchmark_auc <- t(sapply(results_list, function(x) x$sl_benchmark_auc))

simulation_results <- list(
  Coef = Coef,
  Var_coef = Var_coef,
  Auc = Auc,
  Var_auc = Var_auc,
  Two_stage_coef = Two_stage_coef,
  Two_stage_auc = Two_stage_auc,
  CC_coef = CC_coef,
  CC_auc = CC_auc,
  SL_coef = SL_coef,
  SL_auc = SL_auc,
  SL_benchmark_coef = SL_benchmark_coef,
  SL_benchmark_auc = SL_benchmark_auc
)
