# Simulation models (Sections 2-4). The first dim_X columns are X, followed
# by dim_Z columns of Z. The scenario sets these dimensions and nfold.

# Stage I (Section 2.1). Obtain each subject's score from the other fold.
stage_I_adaptive_lasso <- function(data) {
  X <- as.matrix(data[, seq_len(dim_X), drop = FALSE])
  fold <- sample(seq_len(nfold), nrow(data), replace = TRUE)
  score <- prob_I <- numeric(nrow(data))
  coefficients <- matrix(NA_real_, nfold, dim_X + 1,
                         dimnames = list(NULL, c("(Intercept)", colnames(X))))

  for (k in seq_len(nfold)) {
    train <- which(fold != k)
    test <- which(fold == k)
    x <- X[train, , drop = FALSE]
    y <- data$Y[train]
    ridge <- glmnet::cv.glmnet(x, y, family = "binomial", alpha = 0)
    weights <- 1 / abs(as.numeric(coef(ridge, s = "lambda.min"))[-1])
    lasso <- glmnet::cv.glmnet(x, y, family = "binomial", alpha = 1,
                              penalty.factor = weights)
    new_x <- X[test, , drop = FALSE]
    prob_I[test] <- predict(lasso, new_x, s = "lambda.min", type = "response")
    score[test] <- predict(lasso, new_x, s = "lambda.min", type = "link")
    coefficients[k, ] <- as.numeric(coef(lasso, s = "lambda.min"))
  }

  # Only the variance calculation uses the fold-averaged coefficients.
  list(score = score, prob_I = prob_I, zeta = colMeans(coefficients, na.rm = TRUE))
}

# Super Learner uses the same sample-splitting procedure, with three-fold
# cross-validation for the ensemble within each training set.
stage_I_super_learner <- function(data, learners) {
  X <- data[, seq_len(dim_X), drop = FALSE]
  fold <- sample(seq_len(nfold), nrow(data), replace = TRUE)
  prob_I <- numeric(nrow(data))

  for (k in seq_len(nfold)) {
    train <- which(fold != k)
    test <- which(fold == k)
    fit <- SuperLearner::SuperLearner(
      Y = data$Y[train], X = X[train, , drop = FALSE], family = binomial(),
      SL.library = learners, cvControl = list(V = 3), method = "method.NNLS"
    )
    prob_I[test] <- predict(fit, newdata = X[test, , drop = FALSE], onlySL = TRUE)$pred
  }
  list(score = qlogis(prob_I), prob_I = prob_I)
}

# Phase II availability (Equation 3). Use the specified simulation prevalence
# to place the interior knot in each outcome stratum.
fit_phase_II_availability <- function(data, prob_I, prevalence) {
  estimate <- function(y, residual, knot) {
    frame <- data.frame(R = data$R, residual = residual)
    fit <- glm(R ~ splines::bs(residual, knots = knot, Boundary.knots = c(0, 1)),
               data = frame[data$Y == y, , drop = FALSE], family = binomial())
    list(eta = predict(fit, newdata = frame, type = "response"), tau = coef(fit))
  }
  cases <- estimate(1, 1 - prob_I, 1 - prevalence)
  controls <- estimate(0, prob_I, prevalence)
  list(eta1 = cases$eta, eta0 = controls$eta, tau1 = cases$tau, tau0 = controls$tau,
       prevalence = prevalence)
}

# Proposed Stage II fit (Equations 1 and 4), shared by both Stage I learners.
stage_II_proposed <- function(data, score, availability) {
  Z <- data[, dim_X + seq_len(dim_Z), drop = FALSE]
  design <- as.matrix(cbind(1, score, Z))
  # Preserve the coefficient labels in simulation_results$Var_coef.
  colnames(design)[1:2] <- c("rep(1, nrow(data))", "as.numeric(X_gamma)")
  eta1 <- as.numeric(availability$eta1)
  eta0 <- as.numeric(availability$eta0)

  # The availability ratio is the exponentiated offset in the estimating
  # equation. Keep the original odds arithmetic for numerical reproducibility.
  observed_risk <- function(beta) {
    odds <- exp(design %*% beta) * (eta1 / eta0)
    odds / (1 + odds)
  }
  equation <- function(beta) {
    colSums(design * data$R * as.numeric(data$Y - observed_risk(beta)))
  }
  fit <- nleqslv::nleqslv(numeric(ncol(design)), equation)
  if (!all(is.finite(c(fit$x, fit$fvec)))) stop("Non-finite Stage II fit.")
  if (!fit$termcd %in% c(1, 2)) warning(fit$message)

  # The population risk excludes the offset. Only observed Z contribute to AUC.
  odds <- exp(design %*% fit$x)
  risk <- odds / (1 + odds)
  auc_weight <- data$R / (eta1 * risk + eta0 * (1 - risk)) / nrow(data)
  list(beta = fit$x, risk = risk, auc_weight = auc_weight,
       design = design, u = observed_risk(fit$x))
}

# Stage II coefficient inference for the adaptive lasso implementation (Section 3).
stage_II_variance <- function(data, stage_I, availability, stage_II) {
  N <- nrow(data)
  Y <- data$Y
  R <- data$R
  p <- as.numeric(stage_I$prob_I)
  eta1 <- as.numeric(availability$eta1)
  eta0 <- as.numeric(availability$eta0)
  W <- stage_II$design
  u <- as.numeric(stage_II$u)

  # Use the active set of the fold-averaged coefficients and the out-of-fold risks.
  active <- which(stage_I$zeta != 0)
  zeta <- stage_I$zeta[active]
  X <- as.matrix(cbind(rep(1, nrow(data)), data[, seq_len(dim_X), drop = FALSE]))
  X_active <- X[, active, drop = FALSE]
  S_zeta <- t(X_active * (Y - p))
  I_zeta <- crossprod(X_active * (p * (1 - p)), X_active) / N
  h_zeta <- solve(I_zeta) %*% S_zeta

  # Availability scores and information for cases and controls.
  basis <- function(x, knot) {
    cbind(1, splines::bs(x, knots = knot, Boundary.knots = c(0, 1)))
  }
  basis1 <- basis(1 - p, 1 - availability$prevalence)
  basis0 <- basis(p, availability$prevalence)
  S_tau1 <- t(basis1 * (Y * (R - eta1)))
  S_tau0 <- t(basis0 * ((1 - Y) * (R - eta0)))
  colnames(S_tau1) <- names(availability$eta1)
  colnames(S_tau0) <- names(availability$eta0)
  I_tau1 <- crossprod(basis1 * (Y * eta1 * (1 - eta1)), basis1) / N
  I_tau0 <- crossprod(basis0 * ((1 - Y) * eta0 * (1 - eta0)), basis0) / N

  # Differentiate all three mean scores at the same fold-averaged zeta.
  mean_scores <- function(candidate) {
    score <- X_active %*% candidate
    odds <- exp(score)
    prob <- odds / (1 + odds)
    B1 <- basis(1 - prob, 1 - availability$prevalence)
    B0 <- basis(prob, availability$prevalence)
    odds1 <- exp(B1 %*% availability$tau1)
    odds0 <- exp(B0 %*% availability$tau0)
    e1 <- as.numeric(odds1 / (1 + odds1))
    e0 <- as.numeric(odds0 / (1 + odds0))
    design <- W
    design[, 2] <- score
    selected_odds <- exp(design %*% stage_II$beta) * (e1 / e0)
    selected_risk <- as.numeric(selected_odds / (1 + selected_odds))
    c(colMeans(B1 * (Y * (R - e1))),
      colMeans(B0 * ((1 - Y) * (R - e0))),
      colMeans(design * (R * (Y - selected_risk))))
  }
  J <- numDeriv::jacobian(mean_scores, zeta)
  i1 <- seq_len(ncol(basis1))
  i0 <- ncol(basis1) + seq_len(ncol(basis0))
  ib <- ncol(basis1) + ncol(basis0) + seq_len(ncol(W))
  h_tau1 <- solve(I_tau1) %*% (S_tau1 + J[i1, , drop = FALSE] %*% h_zeta)
  h_tau0 <- solve(I_tau0) %*% (S_tau0 + J[i0, , drop = FALSE] %*% h_zeta)

  # Propagate the stage I and availability contributions to the stage II score.
  U <- t(W * (R * (Y - u)))
  weight <- R * u * (1 - u)
  I_beta <- crossprod(W * weight, W) / N
  D_tau1 <- -crossprod(W * (weight * (1 - eta1)), basis1) / N
  D_tau0 <- crossprod(W * (weight * (1 - eta0)), basis0) / N
  h_beta <- solve(I_beta) %*% (U + D_tau1 %*% h_tau1 + D_tau0 %*% h_tau0 +
                                J[ib, , drop = FALSE] %*% h_zeta)

  list(var = diag(h_beta %*% t(h_beta) / N^2), h_beta = h_beta,
       h_tau1 = h_tau1, h_tau0 = h_tau0, h_zeta = h_zeta,
       zeta = zeta, X_active = X_active, basis1 = basis1, basis0 = basis0)
}

# Standard Stage II logistic regression for each fully observed benchmark
# and for the complete cases using their own Stage I score.
stage_II_logistic <- function(data, score) {
  Z <- data[, dim_X + seq_len(dim_Z), drop = FALSE]
  frame <- data.frame(Y = data$Y, score = as.numeric(score), Z)
  fit <- glm(Y ~ ., data = frame, family = binomial())
  beta <- coef(fit)
  names(beta)[2] <- "X_gamma"  # Retain the published coefficient column name.
  design <- as.matrix(cbind(1, score, Z))
  odds <- exp(design %*% beta)
  list(beta = beta, risk = odds / (1 + odds))
}
