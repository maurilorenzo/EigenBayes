# ALCE / UNALCE covariance estimation, implemented in base R.
# Independent implementation of the accelerated thresholding scheme described
# by Farne and Montanari (2020), also used by their public UNALCE.m routine.
# References and numerical conventions are documented in README.md.
# No packages are required. Source this file; it does not run any examples.

.unalce_sym <- function(x) (x + t(x)) / 2
.unalce_frob <- function(x) sqrt(sum(x * x))

.unalce_scalar <- function(x, name, lower = 0, strict = FALSE) {
  if (!is.numeric(x) || is.complex(x) || length(x) != 1L ||
      !is.finite(x) || (if (strict) x <= lower else x < lower)) {
    stop(name, " must be a finite scalar ", if (strict) "> " else ">= ",
         lower, ".", call. = FALSE)
  }
}

.unalce_covariance <- function(C) {
  if (!is.matrix(C) || !is.numeric(C) || is.complex(C) ||
      nrow(C) < 1L || nrow(C) != ncol(C) || any(!is.finite(C))) {
    stop("C must be a finite, real, square numeric covariance matrix.",
         call. = FALSE)
  }
  scale <- max(abs(C))
  if (max(abs(C - t(C))) > 1e-10 * max(scale, .Machine$double.eps)) {
    stop("C must be symmetric; it is a covariance matrix, not a data matrix.",
         call. = FALSE)
  }
  C <- .unalce_sym(C)
  ev <- eigen(C, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < -1e-8 * max(abs(ev), .Machine$double.eps)) {
    stop("C must be positive semidefinite (up to rounding error).",
         call. = FALSE)
  }
  C
}

# PSD spectral thresholding. Using a symmetric eigendecomposition avoids
# treating negative eigenvalues as positive singular values.
.unalce_spectral <- function(x, threshold) {
  ee <- eigen(.unalce_sym(x), symmetric = TRUE)
  dd <- pmax(ee$values - threshold, 0)
  active <- which(dd > 0)
  U <- ee$vectors[, active, drop = FALSE]
  values <- dd[active]
  L <- if (length(active)) {
    tcrossprod(sweep(U, 2L, sqrt(values), FUN = "*"))
  } else {
    matrix(0, nrow(x), ncol(x))
  }
  list(L = .unalce_sym(L), vectors = U, values = values)
}

.unalce_soft <- function(x, threshold, penalize_diagonal) {
  out <- sign(x) * pmax(abs(x) - threshold, 0)
  if (!penalize_diagonal) diag(out) <- diag(x)
  .unalce_sym(out)
}

.unalce_pd <- function(x, floor) {
  z <- x
  diag(z) <- diag(z) - floor
  !inherits(tryCatch(chol(z), error = function(e) e), "error")
}

.unalce_settings <- function(psi, rho, unshrink, penalize_diagonal,
                             parameterization, tol, maxit, pd_tol,
                             acceleration, restart, keep_history, warn) {
  .unalce_scalar(psi, "psi")
  .unalce_scalar(rho, "rho")
  .unalce_scalar(tol, "tol", strict = TRUE)
  .unalce_scalar(pd_tol, "pd_tol")
  .unalce_scalar(maxit, "maxit", lower = 1)
  if (maxit != floor(maxit) || maxit > .Machine$integer.max) {
    stop("maxit must be a positive R integer.", call. = FALSE)
  }
  flags <- list(unshrink = unshrink, penalize_diagonal = penalize_diagonal,
                acceleration = acceleration, restart = restart,
                keep_history = keep_history, warn = warn)
  for (nm in names(flags)) {
    v <- flags[[nm]]
    if (!is.logical(v) || length(v) != 1L || is.na(v)) {
      stop(nm, " must be TRUE or FALSE.", call. = FALSE)
    }
  }
  parameterization <- match.arg(parameterization, c("threshold", "penalty"))
  step <- 0.5
  thresholds <- c(psi = unname(psi), rho = unname(rho))
  if (parameterization == "penalty") thresholds <- step * thresholds
  list(psi = unname(psi), rho = unname(rho), thresholds = thresholds,
       penalties = thresholds / step, step = step,
       parameterization = parameterization, unshrink = unshrink,
       penalize_diagonal = penalize_diagonal, tol = tol,
       maxit = as.integer(maxit), pd_tol = pd_tol,
       acceleration = acceleration, restart = restart,
       keep_history = keep_history, warn = warn)
}

.unalce_fit <- function(C, settings) {
  p <- nrow(C)
  a <- settings
  tau_L <- unname(a$thresholds["psi"])
  tau_S <- unname(a$thresholds["rho"])
  lambda_L <- unname(a$penalties["psi"])
  lambda_S <- unname(a$penalties["rho"])
  objective <- function(L, S, values) {
    sparse_norm <- sum(abs(S))
    if (!a$penalize_diagonal) sparse_norm <- sparse_norm - sum(abs(diag(S)))
    0.5 * sum((C - L - S)^2) + lambda_L * sum(values) +
      lambda_S * sparse_norm
  }
  L <- S <- matrix(0, p, p)
  diag(L) <- diag(S) <- diag(C) / 2
  A <- L
  B <- S
  momentum <- 1
  previous_objective <- objective(L, S, diag(L))
  normalization <- 1 + .unalce_frob(C)
  gradient_residual <- function(L, S) {
    R <- L + S - C
    PL <- .unalce_spectral(L - a$step * R, tau_L)$L
    PS <- .unalce_soft(S - a$step * R, tau_S, a$penalize_diagonal)
    sqrt(sum((L - PL)^2) + sum((S - PS)^2)) /
      (a$step * normalization)
  }
  hist <- if (a$keep_history) matrix(NA_real_, a$maxit, 4L) else NULL
  converged <- FALSE
  restarts <- 0L
  kkt <- Inf
  change <- Inf
  for (iteration in seq_len(a$maxit)) {
    R <- A + B - C
    spectral <- .unalce_spectral(A - a$step * R, tau_L)
    L_new <- spectral$L
    S_new <- .unalce_soft(B - a$step * R, tau_S, a$penalize_diagonal)
    obj <- objective(L_new, S_new, spectral$values)
    # Monotone restart changes the trajectory, not the convex objective.
    if (a$restart && obj > previous_objective +
        1e-12 * max(1, abs(previous_objective))) {
      momentum <- 1
      R <- L + S - C
      spectral <- .unalce_spectral(L - a$step * R, tau_L)
      L_new <- spectral$L
      S_new <- .unalce_soft(S - a$step * R, tau_S, a$penalize_diagonal)
      obj <- objective(L_new, S_new, spectral$values)
      restarts <- restarts + 1L
    }
    change <- .unalce_frob(L_new - L) / (1 + .unalce_frob(L)) +
      .unalce_frob(S_new - S) / (1 + .unalce_frob(S))
    if (a$keep_history) hist[iteration, ] <- c(iteration, obj, change, restarts)
    if (change <= a$tol) {
      kkt <- gradient_residual(L_new, S_new)
      converged <- kkt <= a$tol
    }
    next_momentum <- (1 + sqrt(1 + 4 * momentum^2)) / 2
    weight <- if (a$acceleration) (momentum - 1) / next_momentum else 0
    A <- L_new + weight * (L_new - L)
    B <- S_new + weight * (S_new - S)
    L <- L_new
    S <- S_new
    momentum <- next_momentum
    previous_objective <- obj
    if (converged) break
  }
  if (!converged) kkt <- gradient_residual(L, S)
  rank <- length(spectral$values)
  values <- spectral$values
  # The authors restore the eigenvalue threshold, NOT all rejected directions.
  # The update to diag(S) preserves the fitted total covariance diagonal.
  if (a$unshrink && rank > 0L) {
    delta <- tau_L * tcrossprod(spectral$vectors)
    L <- .unalce_sym(L + delta)
    diag(S) <- diag(S) - diag(delta)
    values <- values + tau_L
  }
  Sigma <- .unalce_sym(L + S)
  Lambda <- if (rank > 0L) {
    sweep(spectral$vectors, 2L, sqrt(values), FUN = "*")
  } else {
    matrix(0, p, 0L)
  }
  dn <- dimnames(C)
  dimnames(L) <- dimnames(S) <- dimnames(Sigma) <- dn
  rownames(Lambda) <- rownames(C)
  colnames(Lambda) <- if (rank) paste0("factor", seq_len(rank)) else character(0)
  covariance_scale <- max(abs(diag(C)))
  if (covariance_scale == 0) covariance_scale <- 1
  floor <- a$pd_tol * covariance_scale
  pd_S <- .unalce_pd(S, floor)
  pd_Sigma <- .unalce_pd(Sigma, floor)
  total_trace <- sum(diag(Sigma))
  q <- if (total_trace > 0) sum(diag(L)) / total_trace else NA_real_
  mc_raw <- Inf
  if (rank > 0L && is.finite(q) && q > 0 && q < 1 &&
      a$psi > 0 && a$rho > 0) {
    mc_raw <- max(rank * max(values) / q,
                  max(rowSums(abs(S))) / ((a$rho / a$psi) * (1 - q)))
  }
  reasons <- character(0)
  if (!converged) reasons <- c(reasons, "not_converged")
  if (!pd_S) reasons <- c(reasons, "residual_not_positive_definite")
  if (!pd_Sigma) reasons <- c(reasons, "covariance_not_positive_definite")
  if (!is.finite(mc_raw)) reasons <- c(reasons, "MC_undefined")
  eligible <- !length(reasons)
  if (a$keep_history) {
    hist <- as.data.frame(hist[seq_len(iteration), , drop = FALSE])
    names(hist) <- c("iteration", "alce_objective", "relative_change", "restarts")
  }
  fit <- list(L = L, S = S, Sigma = Sigma, Lambda = Lambda, rank = rank,
              psi = a$psi, rho = a$rho, thresholds = a$thresholds,
              objective_penalties = a$penalties,
              parameterization = a$parameterization,
              penalize_diagonal = a$penalize_diagonal,
              unshrink = a$unshrink,
              unshrink_amount = if (a$unshrink) tau_L else 0,
              converged = converged, iterations = iteration,
              relative_change = change, stationarity_residual = kkt,
              alce_objective = obj, restarts = restarts,
              pd_S = pd_S, pd_Sigma = pd_Sigma,
              pd_floor = floor, variance_share = q,
              mc_raw = mc_raw, mc = if (eligible) mc_raw else Inf,
              eligible = eligible, exclusion_reason = paste(reasons, collapse = ";"),
              history = hist)
  class(fit) <- "unalce_fit"
  if (a$warn && !converged) {
    warning("ALCE did not converge; inspect stationarity_residual or raise maxit.",
            call. = FALSE)
  }
  if (a$warn && (!pd_S || !pd_Sigma)) {
    warning("The fitted residual or total covariance is not positive definite; ",
            "this threshold pair is excluded by unalce_grid(). No repair was applied.",
            call. = FALSE)
  }
  fit
}

#' Fit one ALCE / UNALCE model to a p x p covariance matrix.
#'
#' psi, rho: nonnegative thresholds. Under parameterization="threshold"
#'   (default), these are used directly after the half-gradient step, matching
#'   the public MATLAB routine. The implied objective penalties are 2*psi and
#'   2*rho, with the sparse norm summed over BOTH triangles.
#' parameterization="penalty": psi/rho instead denote the coefficients in
#'   0.5*||C-L-S||_F^2 + psi*tr(L) + rho*sum(abs(S[penalized entries])).
#'   The numerical thresholds, and the UNALCE restoration, are then psi/2,
#'   rho/2 and psi/2, respectively. No extra hidden normalization by p or n.
#' unshrink=FALSE returns ALCE; TRUE adds the UNALCE restoration.
#' penalize_diagonal=FALSE follows the older code. TRUE thresholds all entries.
#' The iterations enforce L >= 0 and symmetry of S; they DO NOT solve a
#' constrained positive-definite-S subproblem. Positive definiteness is checked
#' after fitting, and the grid selector rejects inadmissible candidates.
#' Convergence and objective diagnostics refer to ALCE, BEFORE restoration.
#' Defaults use tighter convergence than the public MATLAB script.
unalce <- function(C, psi, rho, unshrink = TRUE, penalize_diagonal = FALSE,
                   parameterization = c("threshold", "penalty"), tol = 1e-6,
                   maxit = 2000L, pd_tol = 1e-8, acceleration = TRUE,
                   restart = TRUE, keep_history = FALSE, warn = TRUE) {
  parameterization <- match.arg(parameterization)
  settings <- .unalce_settings(psi, rho, unshrink, penalize_diagonal,
                               parameterization, tol, maxit, pd_tol,
                               acceleration, restart, keep_history, warn)
  .unalce_fit(.unalce_covariance(C), settings)
}

#' Fit a user-specified threshold grid and minimize the Maximum Criterion.
#' psi/rho must be positive numeric vectors. Ranges are scale dependent and
#' intentionally explicit. There is no claimed universal or paper-default grid.
#' Fits are processed one at a time; only the winner is retained by default.
#' MC is undefined for rank zero and variance shares outside (0,1).
#' If no fit is eligible, the error condition carries the diagnostics in $grid.
unalce_grid <- function(C, psi, rho, unshrink = TRUE,
                        penalize_diagonal = FALSE,
                        parameterization = c("threshold", "penalty"),
                        tol = 1e-6, maxit = 2000L, pd_tol = 1e-8,
                        acceleration = TRUE, restart = TRUE,
                        keep_history = FALSE, keep_fits = FALSE,
                        verbose = FALSE) {
  parameterization <- match.arg(parameterization)
  for (nm in c("psi", "rho")) {
    x <- if (nm == "psi") psi else rho
    if (!is.numeric(x) || is.complex(x) || !length(x) ||
        any(!is.finite(x)) || any(x <= 0)) {
      stop(nm, " must be a nonempty vector of positive finite thresholds.",
           call. = FALSE)
    }
  }
  for (nm in c("keep_fits", "verbose")) {
    flag <- if (nm == "keep_fits") keep_fits else verbose
    if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) {
      stop(nm, " must be TRUE or FALSE.", call. = FALSE)
    }
  }
  C <- .unalce_covariance(C)
  settings <- .unalce_settings(psi[1L], rho[1L], unshrink, penalize_diagonal,
                               parameterization, tol, maxit, pd_tol,
                               acceleration, restart, keep_history, FALSE)
  grid <- expand.grid(psi = unique(psi), rho = unique(rho),
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  rows <- vector("list", nrow(grid))
  fits <- if (keep_fits) vector("list", nrow(grid)) else NULL
  best <- NULL
  best_index <- NA_integer_
  best_score <- Inf
  for (i in seq_len(nrow(grid))) {
    settings$psi <- grid$psi[i]
    settings$rho <- grid$rho[i]
    settings$thresholds <- c(psi = settings$psi, rho = settings$rho)
    if (parameterization == "penalty") {
      settings$thresholds <- settings$step * settings$thresholds
    }
    settings$penalties <- settings$thresholds / settings$step
    fit <- .unalce_fit(C, settings)
    if (keep_fits) fits[[i]] <- fit
    rows[[i]] <- data.frame(psi = fit$psi, rho = fit$rho, rank = fit$rank,
                            mc = fit$mc, mc_raw = fit$mc_raw,
                            converged = fit$converged, iterations = fit$iterations,
                            stationarity_residual = fit$stationarity_residual,
                            pd_S = fit$pd_S, pd_Sigma = fit$pd_Sigma,
                            variance_share = fit$variance_share,
                            eligible = fit$eligible,
                            exclusion_reason = fit$exclusion_reason)
    if (fit$eligible && fit$mc < best_score) {
      best <- fit
      best_score <- fit$mc
      best_index <- i
    }
    if (verbose) message(sprintf("%d/%d: psi=%.4g rho=%.4g rank=%d MC=%.5g %s",
                                 i, nrow(grid), fit$psi, fit$rho, fit$rank,
                                 fit$mc, fit$exclusion_reason))
  }
  diagnostics <- do.call(rbind, rows)
  if (is.null(best)) {
    condition <- structure(list(
      message = paste("No converged, positive-definite fit had a defined MC.",
                      "Inspect condition$grid and revise the threshold grid or maxit."),
      call = NULL, grid = diagnostics),
      class = c("unalce_no_admissible_fit", "error", "condition"))
    stop(condition)
  }
  best$grid <- diagnostics
  best$best_index <- best_index
  if (keep_fits) best$fits <- fits
  best
}

print.unalce_fit <- function(x, ...) {
  cat(if (x$unshrink) "UNALCE" else "ALCE", "covariance fit\n")
  cat("  dimension:", nrow(x$Sigma), " rank:", x$rank,
      " psi:", format(x$psi), " rho:", format(x$rho), "\n")
  cat("  converged:", x$converged, " iterations:", x$iterations,
      " stationarity:", format(x$stationarity_residual, digits = 3L), "\n")
  cat("  residual PD:", x$pd_S, " covariance PD:", x$pd_Sigma,
      " MC:", format(x$mc, digits = 5L), "\n")
  invisible(x)
}
