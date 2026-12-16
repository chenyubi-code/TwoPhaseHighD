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

# Total number of individuals in Phase I
N <- 10000
# Prevalence of y
prob_y <- 0.2
# Number of Phase I predictors, X
dim_X <- 300
# Number of Phase I non-zero predictors, X
nonzero_X <- 10
# Dimension of Phase II predictors, Z
dim_Z <- 3
# set sparsity for model for R
q=ceiling(sqrt(dim_X))
# proportion of individuals in phase II sample
prob_n_II <- 0.05
# rho in covariance matrix
rho <- 0.5
# set log odds ratios for the nonzero X predictors
nonzeroX_logOR <- c(log(2),-log(1.8),log(1.6),-log(1.4),log(1.2),log(2),-log(1.8),log(1.6),-log(1.4),log(1.2))
# set log odds ratios for phase II predictors, Z
Z_logOR <- c(log(1.5),log(2),-log(1.8))
# number of beta coefficients in prediction model
numbeta <- length(nonzeroX_logOR)+length(Z_logOR)+1
# set log odds ratios for all X predictors
X_logOR <- NULL
for (i in 1:nonzero_X) {
  X_logOR <- c(X_logOR,nonzeroX_logOR[i],rep(log(1),dim_X/nonzero_X-1))
}
# log odds ratios for all predictors
gamma_logOR <- c(X_logOR,Z_logOR)
# number of simulation iterations
m <- 1000
# Number of folds for Stage I sample splitting
nfold <- 2
# set the intercepts for Phase I and II model
gamma_0 <- -2.078
tao_00 <- -10.495
tao_01 <- -11.245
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
  
  # generate full data
  data.full <- data_gen(N, prob_y, nonzero_X, Z_logOR, rho, gamma_0)
  
  # generate missingness indicator R
  data.full.y0 <- data.full[data.full$Y == 0,]
  data.full.y1 <- data.full[data.full$Y == 1,]
  R_Y0 <- Dat_gensingle_index(data.full.y0[, c(1:dim_X)], tao_00)
  R_Y1 <- Dat_gensingle_index(data.full.y1[, c(1:dim_X)], tao_01)
  R <- R_Y1
  data.full.y1 <- cbind(data.full.y1, R)
  R <- R_Y0
  data.full.y0 <- cbind(data.full.y0, R)
  data.full <- rbind(data.full.y1, data.full.y0)
  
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
