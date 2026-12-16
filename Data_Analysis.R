# Two-stage risk prediction with two-phase data (Section 5)
# Requires glmnet. Patient data are private. Supply an analysis-ready list
# with one row per subject in the same order throughout:
#   X   numeric matrix of phase I predictors, observed for everyone
#   Z   numeric matrix of phase II predictors (NA allowed when R = 0)
#   Y   binary outcome (0/1)
#   R   phase II availability (0/1)
#   xr  prespecified column indices of X for availability model II (10 in the study)
#
# Example with your own data:
# study <- readRDS("analysis_data.rds")
# auc_by_fold <- with(study, five_fold_auc(X, Z, Y, R, xr))

# Split within strata defined jointly by outcome and phase II availability.
stratified_folds <- function(Y, R, k, seed) {
  set.seed(seed)
  fold <- integer(length(Y))
  for (i in split(seq_along(Y), interaction(Y, R, drop = TRUE))) {
    if (length(i) < k) stop("Too few observations in a (Y, R) stratum.")
    labels <- rep(sample(seq_len(k)), length.out = length(i))
    fold[i] <- sample(labels)
  }
  fold
}

# Stage I (Section 2.1). Ridge estimates determine the adaptive lasso weights.
adaptive_lasso <- function(x, y) {
  tune <- function(alpha, penalty = rep(1, ncol(x))) {
    # Reuse the same tuning folds if the solver needs a second attempt.
    fold_id <- sample(rep(1:10, length.out = nrow(x)))
    fit <- function(...) {
      glmnet::cv.glmnet(x, y, family = "binomial", alpha = alpha,
                        penalty.factor = penalty, foldid = fold_id, ...)
    }
    tryCatch(withCallingHandlers(fit(), warning = function(w) {
      if (grepl("converg|empty model", conditionMessage(w), ignore.case = TRUE))
        stop(conditionMessage(w))
    }), error = function(e) fit(type.logistic = "modified.Newton", maxit = 1e6))
  }
  ridge <- tune(alpha = 0)
  weights <- 1 / abs(as.numeric(coef(ridge, s = "lambda.min"))[-1])
  lasso <- tune(alpha = 1, penalty = weights)
  as.numeric(coef(lasso, s = "lambda.min"))
}

stage_I_score <- function(X, Y, train, half, seed, eligible = rep(TRUE, nrow(X))) {
  links <- sapply(1:2, function(h) {
    i <- train[half != h & eligible[train]]
    set.seed(seed + h)
    beta <- adaptive_lasso(X[i, , drop = FALSE], Y[i])
    drop(cbind(1, X) %*% beta)
  })
  # Predict each training subject from the opposite half. For a new subject,
  # average the two linear predictors before converting to a probability.
  score <- rowMeans(links)
  score[train] <- links[cbind(train, half)]
  score
}

# Both the availability and Stage II models use logistic regression.
logistic_coef <- function(design, outcome, offset = NULL) {
  fit <- glm.fit(design, outcome, family = binomial(), offset = offset,
                 control = glm.control(epsilon = 1e-10))
  stopifnot(fit$converged, all(is.finite(fit$coefficients)))
  fit$coefficients
}

# Phase II availability (Equation 3). Fit within each outcome stratum using
# all training subjects. Model I uses the residual spline alone. Model II
# also includes the selected phase I predictors Xr.
phase_II_availability <- function(score, Y, R, train, Xr = NULL) {
  p <- plogis(score)
  prevalence <- mean(Y[train])
  estimate <- function(y, residual, knot) {
    i <- train[Y[train] == y]
    basis <- splines::bs(residual, knots = knot, Boundary.knots = c(0, 1))
    design <- cbind(1, Xr, basis)
    delta <- logistic_coef(design[i, , drop = FALSE], R[i])
    binomial()$linkinv(drop(design %*% delta))
  }
  data.frame(eta1 = estimate(1, 1 - p, 1 - prevalence),
             eta0 = estimate(0, p, prevalence))
}

# Stage II (Equations 1 and 4). Fit on observed Z. The availability offset
# enters the proposed estimating equation only, never the predicted risk.
stage_II_risk <- function(score, Z, Y, observed, test, eta = NULL) {
  design <- cbind(1, score, Z)
  offset <- if (!is.null(eta)) log(eta$eta1[observed]) - log(eta$eta0[observed])
  beta <- logistic_coef(design[observed, , drop = FALSE], Y[observed], offset)
  plogis(drop(design[test, , drop = FALSE] %*% beta))
}

# Full-population AUC (Section 2.3). For CC, risk is conditional on R = 1,
# so cases and controls require separate availability corrections.
population_auc <- function(risk, eta, cc = FALSE) {
  if (cc) {
    cases <- risk / eta$eta1
    controls <- (1 - risk) / eta$eta0
  } else {
    prob_R <- risk * eta$eta1 + (1 - risk) * eta$eta0
    cases <- risk / prob_R
    controls <- (1 - risk) / prob_R
  }

  stopifnot(is.finite(sum(cases)), is.finite(sum(controls)),
            sum(cases) > 0, sum(controls) > 0)
  # Integrate the weighted ROC curve on the study's threshold grid.
  cutoffs <- c(seq(0, 1, by = 0.01) * max(risk), 1)
  above <- outer(risk, cutoffs, ">=")
  tpr <- drop(crossprod(cases, above)) / sum(cases)
  fpr <- drop(crossprod(controls, above)) / sum(controls)
  i <- order(fpr)
  i <- i[!duplicated(fpr[i])]
  sum(diff(fpr[i]) * (head(tpr[i], -1) + tail(tpr[i], -1)) / 2)
}

# Fit each model on four folds and evaluate it on the held-out fold.
evaluate_fold <- function(X, Z, Y, R, xr, train, test, half, seed) {
  # Estimate the location and scale from the training data only.
  X <- sweep(X, 2, colMeans(X[train, , drop = FALSE]), "-")
  scale_x <- sqrt(colMeans(X[train, , drop = FALSE]^2))
  scale_x[scale_x == 0] <- 1
  X <- sweep(X, 2, scale_x, "/")
  Xr <- X[, xr, drop = FALSE]
  observed <- train[R[train] == 1]
  test <- test[R[test] == 1]

  score <- stage_I_score(X, Y, train, half, seed)
  proposed_auc <- function(extra = NULL) {
    eta <- phase_II_availability(score, Y, R, train, extra)
    risk <- stage_II_risk(score, Z, Y, observed, test, eta)
    population_auc(risk, eta[test, ])
  }

  # Both CC outcome stages use only complete cases. Estimate availability
  # on the entire training set using the CC score, and evaluate the same
  # CC risk predictions under both availability models.
  cc_score <- stage_I_score(X, Y, train, half, seed, eligible = R == 1)
  cc_risk <- stage_II_risk(cc_score, Z, Y, observed, test)
  cc_auc <- function(extra = NULL) {
    eta <- phase_II_availability(cc_score, Y, R, train, extra)
    population_auc(cc_risk, eta[test, ], cc = TRUE)
  }

  c("Two-Stage I" = proposed_auc(), "Two-Stage II" = proposed_auc(Xr),
    "Two-Stage CC (I)" = cc_auc(), "Two-Stage CC (II)" = cc_auc(Xr))
}

# Split each outer training set in two for Stage I.
study_folds <- function(Y, R, seed) {
  outer <- stratified_folds(Y, R, 5, seed)
  inner <- lapply(1:5, function(k) {
    train <- which(outer != k)
    stratified_folds(Y[train], R[train], 2, seed + 100L * k + 1L)
  })
  list(outer = outer, inner = inner)
}

# Supply saved assignments in the same format to reuse the original splits.
# Rows are held-out folds. Table 3 uses the first three columns.
five_fold_auc <- function(X, Z, Y, R, xr, seed = 1L, folds = study_folds(Y, R, seed)) {
  X <- as.matrix(X)
  Z <- as.matrix(Z)
  stopifnot(nrow(X) == length(Y), nrow(Z) == length(Y), length(R) == length(Y),
            all(Y %in% 0:1), all(R %in% 0:1), all(is.finite(X)),
            all(is.finite(Z[R == 1, , drop = FALSE])))
  stopifnot(length(folds$outer) == length(Y), setequal(folds$outer, 1:5))
  t(vapply(1:5, function(k) {
    train <- which(folds$outer != k)
    test <- which(folds$outer == k)
    half <- folds$inner[[k]]
    stopifnot(length(half) == length(train), setequal(half, 1:2))
    evaluate_fold(X, Z, Y, R, xr, train, test, half, seed + 100L * k + 2L)
  }, numeric(4)))
}
