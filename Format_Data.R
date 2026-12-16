# Equation (9). The first X in each equal-sized block has a nonzero effect.
generate_coefficients <- function(dim_X, theta, phi_Z) {
  stopifnot(length(theta) > 0, dim_X > 0, dim_X %% length(theta) == 0)
  spacing <- dim_X / length(theta)
  phi_X <- numeric(dim_X)
  phi_X[seq.int(1, dim_X, by = spacing)] <- theta
  c(phi_X, phi_Z)
}

# Generate X and Z jointly, then draw the binary outcome from Equation (9).
generate_full_data <- function(n, Sigma, phi_0, phi) {
  XZ <- MASS::mvrnorm(n, numeric(length(phi)), Sigma)
  if (n == 1) XZ <- matrix(XZ, nrow = 1)
  odds <- exp(phi_0 + XZ %*% phi)
  Y <- rbinom(n, 1, odds / (1 + odds))
  data.frame(cbind(XZ, Y))
}

# Add the phase II availability indicator. Retain all Z for the benchmarks.
generate_availability <- function(data, mechanism, intercepts = NULL,
                                  n_availability = NULL, probability = NULL) {
  mechanism <- match.arg(mechanism, c("linear", "single_index", "srs"))
  if (mechanism == "srs") {
    stopifnot(length(probability) == 1, probability >= 0, probability <= 1)
    data$R <- rbinom(nrow(data), 1, probability)
    return(data)
  }

  # The two intercepts correspond to Y = 0 and Y = 1, respectively.
  stopifnot(length(intercepts) == 2, length(n_availability) == 1,
            n_availability >= 1, n_availability < ncol(data))
  X <- data[, seq_len(n_availability), drop = FALSE]
  intercept <- intercepts[data$Y + 1L]
  if (mechanism == "linear") {
    lp <- intercept + 5 * rowSums(X) / sqrt(n_availability)
  } else {
    lp <- intercept + 3 * rowSums(X) / sqrt(n_availability) +
      1.5 * rowSums(X^2) / n_availability
  }
  odds <- exp(lp)
  prob <- odds / (1 + odds)

  # Preserve the simulation's draw order and the row order used for Stage I.
  controls <- data[data$Y == 0, , drop = FALSE]
  cases <- data[data$Y == 1, , drop = FALSE]
  controls$R <- rbinom(nrow(controls), 1, prob[data$Y == 0])
  cases$R <- rbinom(nrow(cases), 1, prob[data$Y == 1])
  rbind(cases, controls)
}
