# Order FPR values and retain the first point at each distinct FPR.
valid_auc <- function(fpr, tpr) {
  i <- order(fpr)
  i <- i[!duplicated(fpr[i])]
  MESS::auc(fpr[i], tpr[i])
}

auc_grid <- function(risk) {
  c(seq(0, 1, by = 0.01) * max(risk), 1)
}

# Model-based ROC curve (Section 2.3). Use the same grid for all perturbations.
weighted_roc <- function(risk, weight, cutoffs) {
  cases <- risk * weight
  controls <- (1 - risk) * weight
  total_cases <- sum(cases)
  total_controls <- sum(controls)
  tpr <- fpr <- numeric(length(cutoffs))
  for (j in seq_along(cutoffs)) {
    above <- risk >= cutoffs[j]
    tpr[j] <- sum(cases[above]) / total_cases
    fpr[j] <- sum(controls[above]) / total_controls
  }
  list(tpr = tpr, fpr = fpr, total_cases = total_cases, total_controls = total_controls)
}

# Two-stage benchmark and complete-case analysis, each on its own sample.
model_auc <- function(risk) {
  roc <- weighted_roc(risk, 1, auc_grid(risk))
  above <- risk >= 0.5
  list(auc = valid_auc(roc$fpr, roc$tpr),
       tpr_05 = sum(risk[above]) / roc$total_cases,
       fpr_05 = sum((1 - risk)[above]) / roc$total_controls)
}

# Point estimate for the proposed method, including Super Learner.
proposed_auc <- function(data, stage_II) {
  cutoffs <- auc_grid(stage_II$risk * data$R)
  roc <- weighted_roc(stage_II$risk, stage_II$auc_weight, cutoffs)
  list(auc = valid_auc(roc$fpr, roc$tpr))
}

# AUC and influence-function variance for the adaptive lasso implementation.
proposed_auc_variance <- function(data, stage_II, availability, inference) {
  N <- nrow(data)
  beta <- stage_II$beta
  risk <- stage_II$risk
  weight <- stage_II$auc_weight
  design <- stage_II$design
  eta1 <- as.vector(availability$eta1)
  eta0 <- as.vector(availability$eta0)
  tau1 <- availability$tau1
  tau0 <- availability$tau0
  zeta <- inference$zeta
  X_active <- inference$X_active

  cutoffs <- auc_grid(risk * data$R)
  roc <- weighted_roc(risk, weight, cutoffs)
  auc <- valid_auc(roc$fpr, roc$tpr)
  step <- 0.001

  # Keep the simulation's original inverse-logit arithmetic for finite differences.
  inverse_logit <- function(link) {
    odds <- exp(link)
    odds / (1 + odds)
  }

  # Each parameter changes the weights. Only beta and zeta also change the risks.
  roc_difference <- function(d_weight, risk_plus = risk, risk_minus = risk) {
    plus <- weighted_roc(risk_plus, weight + d_weight * step, cutoffs)
    minus <- weighted_roc(risk_minus, weight - d_weight * step, cutoffs)
    list(tpr = (plus$tpr - minus$tpr) / (2 * step),
         fpr = (plus$fpr - minus$fpr) / (2 * step))
  }

  # Rows correspond to thresholds and columns to coefficients.
  derivatives <- function(parameter, difference) {
    tpr <- fpr <- matrix(0, nrow = length(cutoffs), ncol = length(parameter))
    for (i in seq_along(parameter)) {
      change <- difference(i)
      tpr[, i] <- change$tpr
      fpr[, i] <- change$fpr
    }
    list(tpr = tpr, fpr = fpr)
  }

  # Stage II risk coefficients.
  scale_beta <- as.vector(-weight^2 * N * (eta1 - eta0) * risk * (1 - risk))
  d_beta <- derivatives(beta, function(i) {
    plus <- minus <- beta
    plus[i] <- beta[i] + step
    minus[i] <- beta[i] - step
    roc_difference(design[, i] * scale_beta,
                   inverse_logit(design %*% plus), inverse_logit(design %*% minus))
  })

  # Outcome-specific availability coefficients, including the intercepts.
  scale_tau1 <- as.vector(-weight^2 * N * eta1 * (1 - eta1) * risk)
  scale_tau0 <- as.vector(-weight^2 * N * eta0 * (1 - eta0) * (1 - risk))
  d_tau1 <- derivatives(tau1, function(i) {
    roc_difference(inference$basis1[, i] * scale_tau1)
  })
  d_tau0 <- derivatives(tau0, function(i) {
    roc_difference(inference$basis0[, i] * scale_tau0)
  })

  # Perturb the active Stage I coefficients and rebuild both residual splines.
  at_zeta <- function(coef) {
    score <- X_active %*% coef
    updated <- design
    updated[, 2] <- score
    p <- inverse_logit(score)
    basis1 <- cbind(1, splines::bs(1 - p, knots = 1 - availability$prevalence, Boundary.knots = c(0, 1)))
    basis0 <- cbind(1, splines::bs(p, knots = availability$prevalence, Boundary.knots = c(0, 1)))
    e1 <- inverse_logit(basis1 %*% tau1)
    e0 <- inverse_logit(basis0 %*% tau0)
    q <- inverse_logit(updated %*% beta)
    list(risk = q, weight = data$R / (e1 * q + e0 * (1 - q)) / N)
  }
  d_zeta <- derivatives(zeta, function(i) {
    plus <- minus <- zeta
    plus[i] <- zeta[i] + step
    minus[i] <- zeta[i] - step
    upper <- at_zeta(plus)
    lower <- at_zeta(minus)
    d_weight <- as.vector((upper$weight - lower$weight) / (2 * step))
    roc_difference(d_weight, upper$risk, lower$risk)
  })

  # Add the direct empirical contributions to the parameter contributions.
  direct_tpr <- direct_fpr <- matrix(0, nrow = N, ncol = length(cutoffs))
  for (j in seq_along(cutoffs)) {
    above <- risk >= cutoffs[j]
    direct_tpr[, j] <- N * weight * risk * (above - roc$tpr[j]) / roc$total_cases
    direct_fpr[, j] <- N * weight * (1 - risk) * (above - roc$fpr[j]) / roc$total_controls
  }
  h_tpr <- t(d_beta$tpr %*% inference$h_beta + d_tau1$tpr %*% inference$h_tau1 +
             d_tau0$tpr %*% inference$h_tau0 + d_zeta$tpr %*% inference$h_zeta) + direct_tpr
  h_fpr <- t(d_beta$fpr %*% inference$h_beta + d_tau1$fpr %*% inference$h_tau1 +
             d_tau0$fpr %*% inference$h_tau0 + d_zeta$fpr %*% inference$h_zeta) + direct_fpr

  h_auc <- 0 - apply(h_fpr, 1, function(x) valid_auc(roc$tpr, x)) +
    apply(h_tpr, 1, function(x) valid_auc(roc$fpr, x))
  list(auc = auc, var = t(h_auc) %*% h_auc / N^2, h_auc = h_auc)
}
