# UNALCE (Farne & Montanari, "A large covariance matrix estimator under
# intermediate spikiness regimes", arXiv:1711.08950), implemented as described
# in the paper (Supplement, algorithm; Theorem on unshrinkage; MC criterion).
# Where the paper does not specify a detail, the choice made is noted below:
#   - precision eps = 0.01 and at most N_max = 1000 (k < N_max, i.e. 999
#     iterations), as in the authors' MATLAB code UNALCE.m;
#   - convergence criterion as in the paper, with 1 read as the identity:
#       ||L_t - L_{t-1}||_F / ||I + L_{t-1}||_F
#     + ||S_t - S_{t-1}||_F / ||I + S_{t-1}||_F <= eps;
#   - theta_hat = tr(L_hat) / (tr(L_hat) + tr(S_hat)) (after unshrinkage),
#     as in the authors' code;
#   - rank-0 fits: as in the authors' code, where max() ignores the undefined
#     (0/0) low-rank term, so MC equals the sparse term;
#   - grid: psi = lambda_max(Sigma_n) * {0.005, 0.015, 0.04, 0.10},
#           rho = median(diag(Sigma_n)) * {0.01, 0.04, 0.12, 0.30}
#     (the grid of example_unalce.R in competitors/unalce_R).

# Sample covariance of the paper: Sigma_n = 1/(n-1) sum_i x_i x_i' (x_i zero mean)
unalce_sample_cov <- function(Y){
  crossprod(Y) / (nrow(Y) - 1)
}

# One (psi, rho) pair: ALCE iterations followed by the UNALCE unshrinkage.
unalce_fit <- function(Sigma_n, psi, rho, eps = 0.01, N_max = 1000){
  p <- ncol(Sigma_n)
  I_p <- diag(p)
  off <- row(Sigma_n) != col(Sigma_n)

  # 1. (L_0, S_0) = (diag(Sigma_n), diag(Sigma_n)) / 2, eta_0 = 1
  L <- diag(diag(Sigma_n)) / 2
  S <- diag(diag(Sigma_n)) / 2
  eta <- 1
  # 2. Y_0 = L_0, Z_0 = S_0
  Yk <- L
  Zk <- S

  k <- 1
  criterion <- 1
  while(k < N_max && abs(criterion) > eps){
    # 3. gradient of 1/2 ||Y + Z - Sigma_n||_F^2 w.r.t. Y and Z
    G <- Yk + Zk - Sigma_n
    # 4. SVT of Y - G/2: L_t = U D_psi U'
    s <- svd(Yk - G / 2, nv = 0)
    d_psi <- pmax(s$d - psi, 0)
    r <- sum(d_psi > 0)
    U_r <- s$u[, seq_len(r), drop = FALSE]
    L_pre <- L
    L <- U_r %*% (d_psi[seq_len(r)] * t(U_r))
    # 5. soft thresholding of the off-diagonal elements of M = Z - G/2
    M <- Zk - G / 2
    S_pre <- S
    S <- M
    S[off] <- sign(M[off]) * pmax(abs(M[off]) - rho, 0)
    # convergence criterion
    k <- k + 1
    criterion <- sqrt(sum((L - L_pre)^2)) / sqrt(sum((I_p + L_pre)^2)) +
                 sqrt(sum((S - S_pre)^2)) / sqrt(sum((I_p + S_pre)^2))
    # 6. Nesterov step
    eta_new <- (1 + sqrt(1 + 4 * eta^2)) / 2
    Yk <- L + ((eta - 1) / eta_new) * (L - L_pre)
    Zk <- S + ((eta - 1) / eta_new) * (S - S_pre)
    eta <- eta_new
  }
  converged <- abs(criterion) <= eps
  iterations <- k - 1

  # Unshrinkage (UNALCE): add psi back to the r retained singular values;
  # off-diagonal of S unchanged, diag(S) = diag(Sigma_ALCE) - diag(L_UNALCE)
  Sigma_alce <- L + S
  L_un <- U_r %*% ((d_psi[seq_len(r)] + psi) * t(U_r))
  S_un <- S
  diag(S_un) <- diag(Sigma_alce) - diag(L_un)
  Sigma_hat <- L_un + S_un

  # MC criterion: max{ r ||L||_2 / theta, ||S||_{1,v} / (gamma (1 - theta)) }
  theta <- sum(diag(L_un)) / (sum(diag(L_un)) + sum(diag(S_un)))
  gamma <- rho / psi
  mc_sparse <- norm(S_un, "I") / (gamma * (1 - theta))
  mc <- if(r == 0) mc_sparse else max(r * norm(L_un, "2") / theta, mc_sparse)

  list(L = L_un, S = S_un, Sigma = Sigma_hat, rank = r, psi = psi, rho = rho,
       theta = theta, mc = mc, iterations = iterations, converged = converged,
       criterion = criterion)
}

# Grid of (psi, rho) pairs; the selected pair minimizes MC among the fits
# whose estimate Sigma_hat is positive definite.
unalce_paper <- function(Y, psi_grid = NULL, rho_grid = NULL, eps = 0.01,
                         N_max = 1000, verbose = FALSE){
  Sigma_n <- unalce_sample_cov(Y)
  if(is.null(psi_grid)){
    psi_grid <- max(eigen(Sigma_n, symmetric = TRUE, only.values = TRUE)$values) *
      c(0.005, 0.015, 0.04, 0.10)
  }
  if(is.null(rho_grid)){
    rho_grid <- median(diag(Sigma_n)) * c(0.01, 0.04, 0.12, 0.30)
  }
  grid <- expand.grid(rho = rho_grid, psi = psi_grid)
  grid$rank <- NA_integer_; grid$mc <- NA_real_; grid$pd <- NA
  grid$iterations <- NA_integer_; grid$converged <- NA

  best <- NULL
  for(i in seq_len(nrow(grid))){
    fit <- unalce_fit(Sigma_n, grid$psi[i], grid$rho[i], eps = eps, N_max = N_max)
    pd <- min(eigen(fit$Sigma, symmetric = TRUE, only.values = TRUE)$values) > 0
    grid$rank[i] <- fit$rank; grid$mc[i] <- fit$mc; grid$pd[i] <- pd
    grid$iterations[i] <- fit$iterations; grid$converged[i] <- fit$converged
    if(verbose){
      print(sprintf("UNALCE %d/%d: psi=%.4g rho=%.4g rank=%d MC=%.5g PD=%s iter=%d",
                    i, nrow(grid), fit$psi, fit$rho, fit$rank, fit$mc, pd, fit$iterations))
    }
    if(pd && (is.null(best) || fit$mc < best$mc)){
      best <- fit
    }
    rm(fit)
  }
  if(is.null(best)){
    stop("UNALCE: no (psi, rho) pair in the grid gives a positive definite estimate")
  }
  best$grid <- grid
  best
}
