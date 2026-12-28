

source('competitors/FACTOR_ANALYSIS/FACTOR_CODE_update.R')
source('competitors/fable.R')
library(FABLE)
Rcpp::sourceCpp("competitors/FABLE/src/updated-FABLE-functions.cpp")
library(infinitefactor)


library(ggplot2)
library(LaplacesDemon)
library(MASS)
library(matrixStats)
library(readxl)
library(truncnorm)
library(glt)
library(POET)
library(flashier)
library(ebcd)
source('competitors/unalce_paper.R')

source('eigenbayes_functions.R')



gen_factor_data <- function(n = 300, p = 200, r=10,
                            psi_min = 0.5, psi_max = 1.5,
                            loading_scales = rep(1, 10), adapt_to_outcome = F, sparse=F) {
  # structured Lambda (p x r)
  Lambda <- matrix(0, p, r)
  idx <- (1:p) / p
  for (j in 1:r) {
    base <- exp(-3 * abs(idx - j/(r + 1L)))
    Lambda[, j] <- loading_scales[1] * (base + 0.25 * rnorm(p))
  }
  # normalize columns to have ||col||^2 ≈ p
  #Lambda <- scale(Lambda, center = FALSE, scale = sqrt(colSums(Lambda^2) / p))
  if(! adapt_to_outcome){
    Lambda <- matrix(rnorm(p*r), ncol=r) %*% diag(as.vector(loading_scales))
  }
  #Lambda <- cbind(Lambda, loading_scale_2 * matrix(rnorm(p*r_2), ncol=r_2))
  
  if(adapt_to_outcome){
    Lambda <- matrix(NA, p, r)
    i_1 <- floor(p / 3)
    i_2 <- floor(p * 2 / 3)
    Lambda[1:i_1,] <- sqrt(3) * matrix(rnorm(i_1*r), ncol=r) %*% diag(as.vector(loading_scales))
    Lambda[(i_1+1):i_2,] <- matrix(rnorm((i_2 - i_1)*r), ncol=r) %*% diag(as.vector(loading_scales))
    Lambda[-c(1:i_2),] <- 1/sqrt(3) * matrix(rnorm((p - i_2)*r), ncol=r) %*% diag(as.vector(loading_scales))
  }
  
  if(sparse){
    sparse_idx <- sample(1:p, floor(p/3))
    Lambda[sparse_idx,] <- 0
  }else{
    sparse_idx <- c()
  }
  
  # factors F ~ N(0, I_r) across rows
  Fmat <- matrix(rnorm(n * (r)), n, r)
  
  # heteroskedastic idiosyncratic variances per column (variable)
  psi <- runif(p, psi_min, psi_max)
  E <- matrix(rnorm(n * p), n, p)
  E <- sweep(E, 2, sqrt(psi), "*")  # column-wise variance
  
  X <- Fmat %*% t(Lambda) + E
  list(Y = X, Lambda = Lambda, Sigma = psi, F_mat = Fmat, sparse_idx=sparse_idx)
}


# Serial dependence (EigenBayes_weak_dependence_simulation.md): rows of Y as a
# time series, with AR(1) factors (coefficient a) and AR(1) errors (coefficient
# b), each standardized so that Cov(y_t) = Lambda0 Lambda0' + diag(sigmas_sq) for
# every t; the first row is drawn from the stationary distribution.
# sigmas_sq: residual variances (length p).
simulate_ar1_factors <- function(Lambda0, sigmas_sq, n, a = 0.5, b = 0.5) {
  p <- nrow(Lambda0)
  k <- ncol(Lambda0)
  stopifnot(n >= 1, n == floor(n), length(sigmas_sq) == p,
            all(is.finite(sigmas_sq) & sigmas_sq > 0), abs(a) < 1, abs(b) < 1)

  draw_ar1 <- function(d, rho) {
    draws <- matrix(rnorm(n * d), nrow = n, ncol = d)
    innovation_sd <- sqrt(1 - rho^2)
    for (t in seq_len(n - 1L) + 1L) {
      draws[t, ] <- rho * draws[t - 1L, ] + innovation_sd * draws[t, ]
    }
    draws
  }

  factors <- draw_ar1(k, a)
  errors <- sweep(draw_ar1(p, b), 2L, sqrt(sigmas_sq), FUN = "*")
  Y <- tcrossprod(factors, Lambda0) + errors

  list(Y = Y, factors = factors, errors = errors)
}

# Cross-sectionally correlated errors (EigenBayes_correlated_residuals_simulation.md):
# y_i = Lambda0 f_i + e_i, e_i ~ N_p(0, Sigma_e), Sigma_e = D_sigma R_rho D_sigma, with
# R_rho block diagonal over consecutive blocks of block_size variables,
# (R_rho)_jl = rho^|j - l| within a block and 0 across blocks; rows independent.
# F: n x k factor scores, Z: n x p standard-normal draws, sigmas_sq: residual variances.
simulate_block_residuals <- function(F, Lambda0, Z, sigmas_sq,
                                     rho = 0.6, block_size = 5L) {
  p <- nrow(Lambda0)
  stopifnot(ncol(F) == ncol(Lambda0), nrow(Z) == nrow(F), ncol(Z) == p,
            length(sigmas_sq) == p, all(is.finite(sigmas_sq) & sigmas_sq > 0),
            abs(rho) < 1, block_size >= 1, block_size == floor(block_size))

  sigma <- sqrt(sigmas_sq)
  errors <- Z
  Sigma_e <- matrix(0, nrow = p, ncol = p)

  for (start in seq.int(1L, p, by = block_size)) {
    j <- seq.int(start, min(start + block_size - 1L, p))
    R_block <- rho^abs(outer(j, j, FUN = "-"))
    errors[, j] <- sweep(Z[, j, drop = FALSE] %*% chol(R_block),
                         2L, sigma[j], FUN = "*")
    Sigma_e[j, j] <- R_block * outer(sigma[j], sigma[j])
  }

  list(Y = tcrossprod(F, Lambda0) + errors,
       Theta0 = tcrossprod(Lambda0) + Sigma_e,
       Sigma_e = Sigma_e)
}

gen_factor_data_supp <- function(
    n = 300, p = 200, r=10, psi_min = 0.5, psi_max = 1.5,
    loading_scales = rep(1, 10), pi_sparsity=0.5, u_lim=1) {

  Lambda <- matrix(runif(p*r, -u_lim, u_lim), ncol=r) %*% diag(as.vector(loading_scales))
  
  sparse_idx <- matrix(rbinom(p*r, 1, pi_sparsity))
  Lambda[sparse_idx] <- 0
  # factors F ~ N(0, I_r) across rows
  Fmat <- matrix(rnorm(n * (r)), n, r)
  
  # heteroskedastic idiosyncratic variances per column (variable)
  psi <- runif(p, psi_min, psi_max)
  E <- matrix(rnorm(n * p), n, p)
  E <- sweep(E, 2, sqrt(psi), "*")  # column-wise variance
  
  X <- Fmat %*% t(Lambda) + E
  list(Y = X, Lambda = Lambda, Sigma = psi, F_mat = Fmat, sparse_idx=sparse_idx)
}




barigozzi_cho_est <- function(Y, k, c_w=1.1){
  n <- nrow(Y); p <- ncol(Y)
  s_Y <- svd(Y, nu=k, nv=k)
  V <- s_Y$v[, 1:k, drop=F]
  V_scaled <- V
  c_w <- c_w * max(abs(V[,1]))
  for(l in 1:k){
    v_l <- max(1, 1 / c_w * max(abs(V[,l])))
    V_scaled[,l] <-  V_scaled[,l] / v_l
  }
  Y_hat <- Y %*%  tcrossprod(V_scaled)
  s_Y <- svd(Y_hat, nu=k, nv=k)
  M_hat <- s_Y$u[,1:k, drop=F] * sqrt(n)
  Lambda_hat <- s_Y$v[,1:k, drop=F] %*% diag(as.vector(s_Y$d[1:k, drop=F])) / sqrt(n)
  sigmas_hat_2 <- colSums( (Y - tcrossprod(M_hat, Lambda_hat))^2) / (n - k)
  sigmas_hat <- colSums( (Y - tcrossprod(M_hat, Lambda_hat))^2) / n
  
  return(list(
    Y_hat = Y_hat,
    M_hat = M_hat,
    Lambda_hat = Lambda_hat,
    sigmas_sq_hat = sigmas_hat,
    sigmas_sq_hat_2 = sigmas_hat_2
    
  ))
}


eigenvals_cov <- function(Y, center = FALSE) {
  Y <- as.matrix(Y)
  if (center) Y <- scale(Y, center = TRUE, scale = FALSE)
  n <- nrow(Y)
  #S <- crossprod(Y) / n
  #as.numeric(eigen(S, symmetric = TRUE, only.values = TRUE)$values)
  return(svd(Y)$d^2 / n)
}

estimate_r_bn <- function(Y, rmax = NULL, g = NULL, center = FALSE) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  p <- ncol(Y)
  
  mu <- eigenvals_cov(Y, center = center)
  
  if (is.null(rmax)) rmax <- floor(sqrt(min(n, p)))
  rmax <- max(1L, min(as.integer(rmax), p - 1L))
  
  if (is.null(g)) {
    g <- (p + n) * log(min(p, n)) / (p * n)
  }
  
  IC <- numeric(rmax)
  for (q in 1:rmax) {
    l_max <- min(n, p)
    
    tail_mean <- sum(mu[(q + 1):l_max]) / p
    tail_mean <- max(tail_mean, .Machine$double.eps)
    IC[q] <- log(tail_mean) + q * g
  }
  
  list(
    k_hat = which.min(IC),
    IC = IC,
    eigenvalues = mu,
    rmax = rmax,
    g = g
  )
}

estimate_r_ah <- function(Y, rmax = NULL, center = FALSE) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  p <- ncol(Y)
  
  mu <- eigenvals_cov(Y, center = center)
  
  if (is.null(rmax)) rmax <- floor(sqrt(min(p, n)))
  rmax <- max(1L, min(as.integer(rmax), p - 2L))
  l_max <- min(n, p)
  tail_sum <- sapply(1:(l_max - 1), function(q) sum(mu[(q + 1):l_max]))
  tail_sum <- pmax(tail_sum, .Machine$double.eps)
  
  mu_star <- mu[1:(l_max - 1)] / tail_sum
  
  GR <- numeric(rmax)
  for (q in 1:rmax) {
    num <- log(1 + mu_star[q])
    den <- log(1 + mu_star[q + 1])
    den <- max(den, .Machine$double.eps)
    GR[q] <- num / den
  }
  
  list(
    k_hat = which.max(GR),
    GR = GR,
    mu_star = mu_star,
    eigenvalues = mu,
    rmax = rmax
  )
}

compute_metrics <- function(est, compute_coverage_=F, idx_cvg=1:100, idx_fr=1:100){
  res <- c()
  est_cov <- tcrossprod(est$Lambda_hat)
  
  res[1] <- fro_rel_err(est_cov, Lambda_outer_0)
  res[2] <- fro_rel_err(est_cov[idx_fr, idx_fr], Lambda_outer_0[idx_fr, idx_fr])
  
  # EigenBayes: posterior mean of the residual variances (sigmas_sq_mean, as in
  # the application); BC, PCA, ROTATE (no sigmas_sq_mean): their sigmas_sq_hat
  sigmas_sq_cov <- if(!is.null(est$sigmas_sq_mean)) est$sigmas_sq_mean else est$sigmas_sq_hat
  stopifnot(length(sigmas_sq_cov) == ncol(est_cov))
  est_cov  <- est_cov + diag(sigmas_sq_cov)
  res[3] <- fro_rel_err(est_cov, Theta_0)
  res[4] <- fro_rel_err(est_cov[idx_fr, idx_fr], Theta_0[idx_fr, idx_fr])
  res[5] <- fro_rel_err(est$Y_hat, X)
  res[6] <- fro_rel_err(est$Y_hat[,idx_fr], X[,idx_fr])
  
  if(compute_coverage_){
    eb_cis <- eigenbayes_approx_ci(est, subsample_index=idx_cvg)
    cov <- compute_coverage(Theta_0[idx_cvg,idx_cvg], eb_cis, subsample_index=1:length(idx_cvg))
    res[7] <- mean(cov$coverage_confidence_intervals)
    res[8] <- mean(cov$length_confidence_intervals)
    res[9] <- mean(cov$coverage_credible_intervals)
    res[10] <- mean(cov$length_credible_intervals)
  }
  else{
    res = c(res, rep(0,4))
  }
  
  return(res)
}

compute_metrics_fable <- function(fit, compute_coverage_=F, idx_cvg=1:100, idx_fr=1:100, k=NA){
  res <- c()
  #res[1] <- fro_rel_err(fit$Lambda_outer, Lambda_outer_0)
  #res[2] <- fro_rel_err(fit$Lambda_outer[idx_fr, idx_fr], Lambda_outer_0[idx_fr, idx_fr])
  
  res[3] <- fro_rel_err(fit$FABLEPostMean, Theta_0)
  res[4] <- fro_rel_err(fit$FABLEPostMean[idx_fr, idx_fr], Theta_0[idx_fr, idx_fr])
  
  #res[5] <- fro_rel_err(fit$Y_hat, X)
  #res[6] <- fro_rel_err(fit$Y_hat[, idx_fr], X[, idx_fr])
  
  if(compute_coverage_){
    FABLESamples = FABLEPosteriorSampler_2(data$Y, gamma0 = 1, delta0sq = 1, maxProp = 0.95, MC = 1000, k=k)
    #fable_cov_samples <- construct_fable_cov_samples(FABLESamples, idx_cvg)
    #fable_cis <- fable_monte_carlo_ci(fable_cov_samples)
    ptm <- proc.time()
    svdmod = svd(data$Y)
    U_Y = svdmod$u
    V_Y = svdmod$v
    svalsY = svdmod$d
    if(is.na(k)){
      kEst = CPPRankEstimator(data$Y, U_Y, V_Y, svalsY, 50)
      kEst
    } else{
      kEst = k
    }
   
    FABLEHypPars = FABLEHyperParameters(data$Y, U_Y, V_Y, svalsY, kEst)
    covCorrectEntries = CPPcov_correct_matrix(FABLEHypPars$SigmaSqEstimate,
                                              FABLEHypPars$G)
    varInflation = mean(covCorrectEntries)^2
    varInflation
    CPPSamplingOutput = CPPFABLESampler(data$Y, 
                                        1, 
                                        1, 
                                        1000,
                                        U_Y,
                                        V_Y,
                                        svalsY,
                                        kEst,
                                        varInflation)
    
    CPPPostProcess = CCFABLEPostProcessingSubmatrix(CPPSamplingOutput,
                                                    0.05,
                                                    idx_cvg)
    
    
    time_uq <- proc.time() - ptm; 
    fable_cis <- list()
    p <- ncol(data$Y)
    fable_cis$credible_intervals <- array(NA, dim=c(2, p, p) )
    fable_cis$credible_intervals[1,,] <- CPPPostProcess$LowerQuantileMatrix
    fable_cis$credible_intervals[2,,] <- CPPPostProcess$UpperQuantileMatrix
    
    
    fable_cov <- compute_coverage(Theta_0[idx_cvg,idx_cvg], fable_cis, confidence_intervals=F, subsample_index=1:length(idx_cvg))
    
    res[1] <- fro_rel_err(fit$Lambda_outer, Lambda_outer_0)
    res[2] <- fro_rel_err(fit$Lambda_outer[idx_fr, idx_fr], Lambda_outer_0[idx_fr, idx_fr])
    
    #Y_hat <- fable_low_rank_signal(data$Y, FABLESamples)
    
    
    #res[5] <- fro_rel_err(Y_hat, X)
    #res[6] <- fro_rel_err(Y_hat[, idx_fr], X[, idx_fr])
    
    res[7] <- 0
    res[8] <- 0
    res[9] <- mean(fable_cov$coverage_credible_intervals)
    res[10] <- mean(fable_cov$length_credible_intervals)
  }
  else{
    res = c(res, rep(0,4))
  }
  return(res)
}

.fro <- function(M) sqrt(sum(M * M))
fro_rel_err <- function(Ahat, Atrue) {
  num <- .fro(Ahat - Atrue); den <- .fro(Atrue)
  if (den == 0) return(NA_real_)
  num / den
}


rotate_est <- function(Y, k, lambda1=0.001){
  p <- ncol(Y)
  n <- nrow(Y)
  startB <- matrix(rnorm(p*k), p, k)
  alpha <- 1/p
  lambda1 <- 0.001
  epsilon <- 0.05
  lambda0=5
  start <- list(B=startB, sigma=rep(1,k), theta=rep(0.5,k))
  rotate_fit <- FACTOR_ROTATE(
    Y, lambda0, lambda1, start, k, epsilon, alpha,TRUE,TRUE,100,T, plot=F
  )
  #rotate_fit$Lambda_outer <- tcrossprod(rotate_fit$B)
  rotate_fit$Lambda_hat <- rotate_fit$B
  rotate_fit$sigmas_sq_hat <- rotate_fit$sigma^2
  
  rotate_fit$M_hat <- Y %*% diag(1/rotate_fit$sigmas_sq_hat) %*%  rotate_fit$Lambda_hat %*%
    solve(t(rotate_fit$Lambda_hat) %*% diag(1/rotate_fit$sigmas_sq_hat) %*%  rotate_fit$Lambda_hat + diag(1,k,k))
  rotate_fit$Y_hat <- rotate_fit$M_hat %*% t(rotate_fit$Lambda_hat)
  
  return(rotate_fit)
}

spectral_est <- function(Y, s_Y, k){
  n <- nrow(Y)  # was taken from the calling environment
  U <- s_Y$u[,1:k, drop=F]
  V <- s_Y$v[,1:k, drop=F]
  D <- diag(as.vector(s_Y$d[1:k, drop=F]))
  sigmas_sq_2 <- colSums((Y - tcrossprod(U) %*% Y)^2 ) /  (n - k)
  sigmas_sq <- colSums((Y - tcrossprod(U) %*% Y)^2 ) /  n
  Lambda_hat <-  V %*% D / sqrt(n)
  return(list(Lambda_hat = Lambda_hat, 
              sigmas_sq_hat = sigmas_sq,
              sigmas_sq_hat_2 = sigmas_sq_2,
              Y_hat = U %*% D %*% t(V)))
}


# POET: Fan, Liao & Mincheva (2013), authors' R package POET (CRAN), used as is.
# POET() expects variables in rows (p x n). C = 0.5 is the constant suggested
# and used for the simulations in the paper; matrix = 'vad' thresholds the
# residual covariance with the entry-adaptive threshold C * sqrt(theta_ij) * omega_T;
# thres is left at the package default ('soft').
# The package allocates a p x p x n array (93 GB at p = 5000, n = 500), so the
# fit is computed by POET_lowmem() below: the same computation as POET::POET,
# without that array (checked against POET::POET at p = 200, 500, 1000 and
# K = 1, 10, 20: max abs difference <= 4e-15, identical zero pattern).
# Same computation as POET::POET (version 2.0) for thres = 'soft', matrix = 'vad'
# and given K > 0, C (or C = -Inf, as in the package), but without the p x p x n array uu: the package stores
# uu[i, j, ] = uhat[i, ] * uhat[j, ] only to compute roottheta[i, j] = sd(uu[i, j, ]).
# Here the products for one i and all j <= i are formed at a time (an i x n
# matrix) and their standard deviation is computed as sd() does (centred sum of
# squares over n - 1). Everything else follows the package line by line, including
# the use of the lower triangle of R and lambda.
# cmin: how C_min is computed when C = -Inf: "package" (POETCmin_lowmem, as POET::POETCmin)
# or "fast" (POETCmin_fast: same SigmaU(C) at each step, eigenvalues only)
POET_lowmem <- function(Y, K, C, thres = 'soft', matrix = 'vad', cmin = c('package', 'fast')){
  cmin <- match.arg(cmin)
  if(thres != 'soft' || matrix != 'vad') stop("POET_lowmem: only thres = 'soft', matrix = 'vad'")
  # C = -Inf: data-driven C of the package, POETCmin + 0.1 (see POETCmin_lowmem)
  if(!is.finite(K) || K <= 0 || is.na(C) || C == Inf) stop("POET_lowmem: give K > 0 and a C (or C = -Inf)")
  p = nrow(Y)
  n = ncol(Y)
  Y <- Y - t(t(apply(t(Y), 2, mean))) %*% matrix(1, 1, n)
  V <- eigen(t(Y) %*% Y)$vectors
  V = as.matrix(V)
  F <- sqrt(n) * V[, 1:K]
  LamPCA = Y %*% F/n
  uhat = Y - LamPCA %*% t(F)
  Lowrank = LamPCA %*% t(LamPCA)
  rate = 1/sqrt(p) + sqrt((log(p))/n)
  SuPCA = uhat %*% t(uhat)/n
  R = SuPCA
  if (C == -Inf) {
    C1 = if (cmin == 'package') POETCmin_lowmem(Y, K, thres, matrix) else POETCmin_fast(Y, K, thres, matrix)
    C = C1 + 0.1
  }
  # lambda[i, j] = sd(uhat[i, ] * uhat[j, ]) * rate * C for j <= i, mirrored
  lambda = matrix(0, p, p)
  for (i in 1:p) {
    uu_i = uhat[1:i, , drop = FALSE] * rep(uhat[i, ], each = i)   # row j: uhat[j, ] * uhat[i, ]
    m = rowMeans(uu_i)
    roottheta_i = sqrt(rowSums((uu_i - m)^2) / (n - 1))
    lambda[i, 1:i] = roottheta_i * rate * C
  }
  lambda[upper.tri(lambda)] = t(lambda)[upper.tri(lambda)]
  # soft thresholding of the lower triangle of R, diagonal kept, mirrored
  Rl = R
  Rl[upper.tri(Rl)] = t(R)[upper.tri(R)]
  Rthresh = ifelse(abs(Rl) < lambda, 0, sign(Rl) * (abs(Rl) - lambda))
  diag(Rthresh) = diag(Rl)
  SigmaU = Rthresh
  SigmaY = SigmaU + Lowrank
  # C is returned as well (the package does not), to record the data-driven value
  list(SigmaU = SigmaU, SigmaY = SigmaY, factors = t(F), loadings = LamPCA, C = C)
}

# POET::POETCmin (version 2.0) with POET replaced by POET_lowmem: the smallest C
# for which the thresholded residual covariance SigmaU is positive definite, found
# by uniroot on (-50, 50) of its minimum eigenvalue; 0 if no sign change.
POETCmin_lowmem <- function(Y, K, thres, matrix){
  p = nrow(Y)
  n = ncol(Y)
  mineig <- function(Y, K, C, thres, matrix) {
    SigmaU = POET_lowmem(Y, K, C, thres, matrix)$SigmaU
    f = min(eigen(SigmaU)$values)
    result <- c(f)
    return(result)
  }
  f <- function(x) mineig(Y, K, x, thres, matrix)
  if (f(50) * f(-50) < 0) {
    r <- uniroot(f, c(-50, 50), tol = 0.001)
    result <- max(0, c(r)$root)
    return(result)
  }
  else {
    C = 0
    result <- C
    return(result)
  }
}

# POETCmin_lowmem with the same result, computed faster: everything in a POET fit
# that does not depend on C (centring, PCA, residuals, R, sd(uhat[i, ] * uhat[j, ]))
# is computed once, exactly as POET_lowmem computes it, and at each C only the
# thresholding is redone, so SigmaU(C) is the same as in POETCmin_lowmem; its
# minimum eigenvalue is computed with eigen(symmetric = TRUE, only.values = TRUE)
# (POET::POETCmin calls eigen(SigmaU), which also computes the eigenvectors).
POETCmin_fast <- function(Y, K, thres, matrix){
  if(thres != 'soft' || matrix != 'vad') stop("POETCmin_fast: only thres = 'soft', matrix = 'vad'")
  # as in POET_lowmem(Y, K, C) (which POETCmin_lowmem calls for each C)
  p = nrow(Y)
  n = ncol(Y)
  Y <- Y - t(t(apply(t(Y), 2, mean))) %*% matrix(1, 1, n)
  V <- eigen(t(Y) %*% Y)$vectors
  V = as.matrix(V)
  F <- sqrt(n) * V[, 1:K]
  LamPCA = Y %*% F/n
  uhat = Y - LamPCA %*% t(F)
  rate = 1/sqrt(p) + sqrt((log(p))/n)
  SuPCA = uhat %*% t(uhat)/n
  R = SuPCA
  roottheta = matrix(0, p, p)
  for (i in 1:p) {
    uu_i = uhat[1:i, , drop = FALSE] * rep(uhat[i, ], each = i)
    m = rowMeans(uu_i)
    roottheta[i, 1:i] = sqrt(rowSums((uu_i - m)^2) / (n - 1))
  }
  Rl = R
  Rl[upper.tri(Rl)] = t(R)[upper.tri(R)]
  low = lower.tri(roottheta, diag = TRUE)
  rm(Y, V, F, LamPCA, uhat, SuPCA, R); invisible(gc())
  SigmaU_C <- function(C){
    lambda = matrix(0, p, p)
    lambda[low] = roottheta[low] * rate * C
    lambda[upper.tri(lambda)] = t(lambda)[upper.tri(lambda)]
    Rthresh = ifelse(abs(Rl) < lambda, 0, sign(Rl) * (abs(Rl) - lambda))
    diag(Rthresh) = diag(Rl)
    Rthresh
  }
  # from here as POET::POETCmin
  f <- function(x) min(eigen(SigmaU_C(x), symmetric = TRUE, only.values = TRUE)$values)
  if (f(50) * f(-50) < 0) {
    r <- uniroot(f, c(-50, 50), tol = 0.001)
    result <- max(0, c(r)$root)
    return(result)
  }
  else {
    C = 0
    result <- C
    return(result)
  }
}

# C = 0.5 (default here, POET paper) or C = -Inf for the package's data-driven
# choice C = POETCmin + 0.1 (smallest C giving a positive definite SigmaU, + 0.1).
# pd_fallback = TRUE: fit with C; if SigmaY is not positive definite (chol fails,
# as in mvtnorm::dmvnorm), refit with the data-driven C (C_min from POETCmin_fast).
poet_est <- function(Y, k, C = 0.5, cmin = c('package', 'fast'), pd_fallback = FALSE){
  cmin <- match.arg(cmin)
  if(pd_fallback){
    fit <- poet_est(Y, k, C = C, cmin = cmin)
    if(isTRUE(fit$out_of_memory)) return(fit)
    pd <- !inherits(tryCatch(chol(fit$SigmaY), error = function(e) e), "error")
    fit$C_initial <- C
    fit$pd_initial <- pd
    if(pd) return(fit)
    print(paste0('POET (K = ', k, ', C = ', C, '): covariance not positive definite, refit with the data-driven C'))
    fit <- poet_est(Y, k, C = -Inf, cmin = 'fast')
    fit$C_initial <- C
    fit$pd_initial <- FALSE
    return(fit)
  }
  fit <- tryCatch(
    POET_lowmem(t(Y), K = k, C = C, thres = 'soft', matrix = 'vad', cmin = cmin),
    error = function(e){
      msg <- conditionMessage(e)
      if(grepl("vector memory limit|cannot allocate vector", msg)){
        return(list(out_of_memory = TRUE, message = msg))
      }
      stop(e)
    }
  )
  if(isTRUE(fit$out_of_memory)){
    print(paste0('POET (K = ', k, ') ran out of memory: ', fit$message))
    return(fit)
  }
  fit$out_of_memory <- FALSE
  # low-rank component: loadings %*% t(loadings) (= SigmaY - SigmaU)
  fit$Lambda_outer_hat <- tcrossprod(fit$loadings)
  # estimated low-rank signal, n x p (POET de-means the data internally)
  fit$Y_hat <- t(fit$factors) %*% t(fit$loadings)
  return(fit)
}

compute_metrics_poet <- function(fit, idx_fr=1:100){
  res <- rep(NA_real_, 10)
  if(fit$out_of_memory){
    return(res)
  }
  res[1] <- fro_rel_err(fit$Lambda_outer_hat, Lambda_outer_0)
  res[2] <- fro_rel_err(fit$Lambda_outer_hat[idx_fr, idx_fr], Lambda_outer_0[idx_fr, idx_fr])
  res[3] <- fro_rel_err(fit$SigmaY, Theta_0)
  res[4] <- fro_rel_err(fit$SigmaY[idx_fr, idx_fr], Theta_0[idx_fr, idx_fr])
  res[5] <- fro_rel_err(fit$Y_hat, X)
  res[6] <- fro_rel_err(fit$Y_hat[, idx_fr], X[, idx_fr])
  # res[7:10]: POET provides no interval estimates
  return(res)
}


# GLT: Canale & Fruhwirth-Schnatter (2026), R package glt (CRAN).
# Hmax (upper bound on the number of factors) is set as the number of factors
# of the other methods: k, k_jic, k_jic + 10, sqrt(p). MCMC settings are the
# those of the authors' simulation study (Canale & Fruhwirth-Schnatter 2026,
# Section 4): 10,000 iterations, the first 6,000 discarded as burn-in (thin = 1).
# Point estimates come from the package's own summary(), which averages over
# the draws that pass the package's counting-rule admissibility filter.
glt_est <- function(Y, Hmax){
  fit <- glt::gltfa(Y, mcmc = list(niter = 10000, nburn = 6000, thin = 1),
                    Hmax = Hmax, control = list(store_draws = TRUE),
                    verbose = FALSE)
  fit_summary <- summary(fit)
  fit$admissible <- glt:::admissible_draws(fit$draws$Delta)
  stopifnot(sum(fit$admissible) == fit_summary$n_admissible)
  # posterior mean of Lambda Lambda' + Sigma over admissible draws
  fit$Theta_hat <- unclass(fit_summary$Omega)
  # posterior mean of sigma^2 over the same admissible draws
  fit$sigmas_sq_hat <- fit_summary$sigma2
  # posterior mean of Lambda Lambda' over the same draws:
  # mean(Lambda_s Lambda_s' + diag(sigma2_s)) - diag(mean(sigma2_s))
  fit$Lambda_outer_hat <- fit$Theta_hat - diag(fit$sigmas_sq_hat)
  # posterior mean number of factors over admissible draws (from summary())
  fit$H_hat <- fit_summary$H
  return(fit)
}

compute_metrics_glt <- function(fit, compute_coverage_=F, idx_cvg=1:100, idx_fr=1:100){
  res <- rep(NA_real_, 10)
  res[1] <- fro_rel_err(fit$Lambda_outer_hat, Lambda_outer_0)
  res[2] <- fro_rel_err(fit$Lambda_outer_hat[idx_fr, idx_fr], Lambda_outer_0[idx_fr, idx_fr])
  res[3] <- fro_rel_err(fit$Theta_hat, Theta_0)
  res[4] <- fro_rel_err(fit$Theta_hat[idx_fr, idx_fr], Theta_0[idx_fr, idx_fr])
  # res[5], res[6] (low-rank signal) are not computed, as for FABLE
  # res[7], res[8]: no frequentist confidence intervals for GLT
  if(compute_coverage_){
    # Posterior draws of the idx_cvg x idx_cvg submatrix of
    # Theta = Lambda Lambda' + Sigma, over every admissible saved draw
    # (the same draws used by summary() for the point estimate).
    keep <- which(fit$admissible)
    q <- length(idx_cvg)
    theta_sub_draws <- array(NA_real_, dim = c(q, q, length(keep)))
    for(i in seq_along(keep)){
      s <- keep[i]
      Lambda_sub <- fit$draws$Lambda[[s]][idx_cvg, , drop = FALSE]
      theta_sub_draws[, , i] <- tcrossprod(Lambda_sub) +
        diag(fit$draws$sigma2[s, idx_cvg], nrow = q)
    }
    # equal-tailed 95% credible intervals, entrywise posterior quantiles
    glt_cis <- list()
    glt_cis$credible_intervals <- array(NA, dim = c(2, q, q))
    glt_cis$credible_intervals[1, , ] <- apply(theta_sub_draws, c(1, 2), quantile, probs = 0.025)
    glt_cis$credible_intervals[2, , ] <- apply(theta_sub_draws, c(1, 2), quantile, probs = 0.975)
    glt_cov <- compute_coverage(Theta_0[idx_cvg, idx_cvg], glt_cis, confidence_intervals = F,
                                subsample_index = 1:q)
    res[9] <- mean(glt_cov$coverage_credible_intervals)
    res[10] <- mean(glt_cov$length_credible_intervals)
  }
  return(res)
}


# MGSP: infinitefactor::linearMGSP (Bhattacharya & Dunson 2011).
# linearMGSP standardizes Y internally and stores
#   covMean     = mean_s (lambda_s lambda_s' + diag(1/ps_s)) * scaleMat,
#   lambdaSamps = list of standardized-scale loadings lambda_s (p x k_s),
#   sigmaSamps  = p x S matrix of standardized-scale residual variances 1/ps_s,
# with scaleMat = sqrt(VY %*% t(VY)), VY = apply(Y, 2, var).
# Requires output = c('covMean', 'factSamples', 'sigSamples', ...).
compute_metrics_mgsp <- function(out_mgsp, Y, compute_coverage_=FALSE,
                                 idx_cvg=1:100, idx_fr=1:100){
  res <- rep(NA_real_, 10)
  VY <- apply(Y, 2, var)
  scale_diag <- sqrt(VY * VY)  # diag(scaleMat), as in linearMGSP

  # posterior mean of Lambda Lambda' + Sigma (original scale)
  Theta_hat <- out_mgsp$covMean
  # posterior mean of sigma^2 (original scale), over the same draws
  sigmas_sq_hat <- rowMeans(out_mgsp$sigmaSamps) * scale_diag
  # posterior mean of Lambda Lambda' = mean(Theta_s) - diag(mean(sigma2_s))
  Lambda_outer_hat <- Theta_hat - diag(sigmas_sq_hat)

  res[1] <- fro_rel_err(Lambda_outer_hat, Lambda_outer_0)
  res[2] <- fro_rel_err(Lambda_outer_hat[idx_fr, idx_fr], Lambda_outer_0[idx_fr, idx_fr])
  res[3] <- fro_rel_err(Theta_hat, Theta_0)
  res[4] <- fro_rel_err(Theta_hat[idx_fr, idx_fr], Theta_0[idx_fr, idx_fr])
  # res[5], res[6] (low-rank signal) are not computed, as for FABLE and GLT
  # res[7], res[8]: no frequentist confidence intervals for MGSP

  if(compute_coverage_){
    # Posterior draws of the idx_cvg x idx_cvg submatrix of Theta, over every
    # saved draw, built exactly as linearMGSP builds Omega
    n_draws <- length(out_mgsp$lambdaSamps)
    q <- length(idx_cvg)
    scale_sub <- sqrt(VY[idx_cvg] %*% t(VY[idx_cvg]))
    theta_sub_draws <- array(NA_real_, dim = c(q, q, n_draws))
    for(s in 1:n_draws){
      lambda_sub <- out_mgsp$lambdaSamps[[s]][idx_cvg, , drop = FALSE]
      theta_sub_draws[, , s] <- (tcrossprod(lambda_sub) +
                                   diag(out_mgsp$sigmaSamps[idx_cvg, s], nrow = q)) * scale_sub
    }
    # equal-tailed 95% credible intervals, entrywise posterior quantiles
    mgsp_cis <- list()
    mgsp_cis$credible_intervals <- array(NA, dim = c(2, q, q))
    mgsp_cis$credible_intervals[1, , ] <- apply(theta_sub_draws, c(1, 2), quantile, probs = 0.025)
    mgsp_cis$credible_intervals[2, , ] <- apply(theta_sub_draws, c(1, 2), quantile, probs = 0.975)
    mgsp_cov <- compute_coverage(Theta_0[idx_cvg, idx_cvg], mgsp_cis, confidence_intervals = F,
                                 subsample_index = 1:q)
    res[9] <- mean(mgsp_cov$coverage_credible_intervals)
    res[10] <- mean(mgsp_cov$length_credible_intervals)
  }
  return(res)
}


# UNALCE: Farne & Montanari (2020), implemented as in the paper in
# competitors/unalce_paper.R (grid, precision and MC details listed there).
# flashier (empirical Bayes matrix factorization, Wang & Stephens 2021):
#   Y (n x p) = L F' + E,  l_ik ~ g_l^(k),  f_jk ~ g_f^(k),  e_ij ~ N(0, s_j^2)
# Fit: flash() with one residual variance per variable (var_type = 2) and
# backfitting, as in the package vignettes; every other argument at its
# default (point-normal priors, greedy_Kmax = 50, nullcheck = TRUE).
# Rows of Y are observations, so flashier's 'loadings' L are the factor scores
# and its 'factors' F (p x K) play the role of Lambda. Given F, the model
# implies Cov(y_i) = F D F' + diag(s^2), with D = diag of the second moments of
# the fitted priors g_l^(k) (point-normal, mean zero).
flash_est <- function(Y){
  fl <- flashier::flash(Y, var_type = 2L, backfit = TRUE)
  K <- fl$n_factors
  p <- ncol(Y)
  s2 <- fl$residuals_sd^2
  stopifnot(length(s2) == p)
  if(K > 0){
    stopifnot(all(sapply(fl$L_ghat, inherits, what = "normalmix")))
    d <- sapply(fl$L_ghat, function(g) sum(g$pi * (g$mean^2 + g$sd^2)))
    # posterior mean of F D F' under flashier's posterior for F (independent
    # across entries): F_pm D F_pm' + diag(sum_k d_k F_psd[, k]^2)
    Lambda_outer_hat <- fl$F_pm %*% (d * t(fl$F_pm)) + diag(as.vector(fl$F_psd^2 %*% d), p)
  } else {
    d <- numeric(0)
    Lambda_outer_hat <- matrix(0, p, p)
  }
  list(fl = fl, K = K, d = d, sigmas_sq_hat = s2,
       Lambda_outer_hat = Lambda_outer_hat,
       Theta_hat = Lambda_outer_hat + diag(s2, p),
       Y_hat = fitted(fl))
}

# res[1:6] as in compute_metrics (Y_hat = E(L) E(F)', fitted.flash);
# res[7:8] NA (no frequentist intervals); res[9:10]: equal-tailed 95%
# intervals from n_draws draws of F from flashier's posterior sampler
# (fl$sampler), Theta_s = F_s D F_s' + diag(s^2) on the idx_cvg submatrix.
compute_metrics_flash <- function(fit, compute_coverage_=F, idx_cvg=1:100, idx_fr=1:100,
                                  n_draws=4000, batch=200){
  res <- rep(NA_real_, 10)
  res[1] <- fro_rel_err(fit$Lambda_outer_hat, Lambda_outer_0)
  res[2] <- fro_rel_err(fit$Lambda_outer_hat[idx_fr, idx_fr], Lambda_outer_0[idx_fr, idx_fr])
  res[3] <- fro_rel_err(fit$Theta_hat, Theta_0)
  res[4] <- fro_rel_err(fit$Theta_hat[idx_fr, idx_fr], Theta_0[idx_fr, idx_fr])
  res[5] <- fro_rel_err(fit$Y_hat, X)
  res[6] <- fro_rel_err(fit$Y_hat[, idx_fr], X[, idx_fr])
  if(compute_coverage_){
    q <- length(idx_cvg)
    theta_sub_draws <- array(NA_real_, dim = c(q, q, n_draws))
    if(fit$K > 0){
      # draws are independent; they are generated 'batch' at a time only so
      # that the full L (n x K) and F (p x K) draws are not all kept in memory
      done <- 0
      while(done < n_draws){
        m <- min(batch, n_draws - done)
        smp <- fit$fl$sampler(m)
        for(i in 1:m){
          F_sub <- smp[[i]]$F[idx_cvg, , drop = FALSE]
          theta_sub_draws[, , done + i] <- F_sub %*% (fit$d * t(F_sub)) +
            diag(fit$sigmas_sq_hat[idx_cvg], nrow = q)
        }
        done <- done + m
        rm(smp)
      }
    } else {
      for(i in 1:n_draws) theta_sub_draws[, , i] <- diag(fit$sigmas_sq_hat[idx_cvg], nrow = q)
    }
    flash_cis <- list()
    flash_cis$credible_intervals <- array(NA, dim = c(2, q, q))
    flash_cis$credible_intervals[1, , ] <- apply(theta_sub_draws, c(1, 2), quantile, probs = 0.025)
    flash_cis$credible_intervals[2, , ] <- apply(theta_sub_draws, c(1, 2), quantile, probs = 0.975)
    flash_cov <- compute_coverage(Theta_0[idx_cvg, idx_cvg], flash_cis, confidence_intervals = F,
                                  subsample_index = 1:q)
    res[9] <- mean(flash_cov$coverage_credible_intervals)
    res[10] <- mean(flash_cov$length_credible_intervals)
  }
  return(res)
}

# EBCD (empirical Bayes covariance decomposition, Kang & Stephens), package
# ebcd from github.com/joonsukkang/ebcd: ebcd(X = Y, Kmax = K) with every other
# argument at its default (point-Laplace prior, tolerances, iteration caps).
# Model: A = Z L' + E, Z'Z = N I_K, e ~ iid N(0, 1/tau), with A = Y when
# n <= p. Lambda Lambda' is estimated by L L' (the paper's covariance
# decomposition, X'X/N ~ L L') and Theta by the model-implied L L' + (1/tau) I.
ebcd_est <- function(Y, K){
  fit <- ebcd::ebcd(X = Y, Kmax = K)
  p <- ncol(Y)
  Lambda_outer_hat <- tcrossprod(fit$EL)
  # fitted data matrix Z L' (only when ebcd worked on Y itself, i.e. n <= p)
  Y_hat <- if(nrow(fit$A) == nrow(Y) && isTRUE(all.equal(fit$A, Y, check.attributes = FALSE))){
    fit$Z %*% t(fit$EL)
  } else NULL
  list(fit = fit, K = K, Lambda_outer_hat = Lambda_outer_hat,
       sigma2_hat = 1 / fit$tau,
       Theta_hat = Lambda_outer_hat + diag(1 / fit$tau, p),
       Y_hat = Y_hat,
       backfit_iters = length(fit$vec.obj))
}

# res[1:6] as in compute_metrics (res[5:6] NA if ebcd did not work on Y);
# res[7:10] NA: ebcd gives point estimates only
compute_metrics_ebcd <- function(fit, idx_fr=1:100){
  res <- rep(NA_real_, 10)
  res[1] <- fro_rel_err(fit$Lambda_outer_hat, Lambda_outer_0)
  res[2] <- fro_rel_err(fit$Lambda_outer_hat[idx_fr, idx_fr], Lambda_outer_0[idx_fr, idx_fr])
  res[3] <- fro_rel_err(fit$Theta_hat, Theta_0)
  res[4] <- fro_rel_err(fit$Theta_hat[idx_fr, idx_fr], Theta_0[idx_fr, idx_fr])
  if(!is.null(fit$Y_hat)){
    res[5] <- fro_rel_err(fit$Y_hat, X)
    res[6] <- fro_rel_err(fit$Y_hat[, idx_fr], X[, idx_fr])
  }
  return(res)
}

unalce_est <- function(Y){
  fit <- unalce_paper(Y)
  fit$Lambda_outer_hat <- fit$L
  fit$Theta_hat <- fit$Sigma
  return(fit)
}

compute_metrics_unalce <- function(fit, idx_fr=1:100){
  res <- rep(NA_real_, 10)
  res[1] <- fro_rel_err(fit$Lambda_outer_hat, Lambda_outer_0)
  res[2] <- fro_rel_err(fit$Lambda_outer_hat[idx_fr, idx_fr], Lambda_outer_0[idx_fr, idx_fr])
  res[3] <- fro_rel_err(fit$Theta_hat, Theta_0)
  res[4] <- fro_rel_err(fit$Theta_hat[idx_fr, idx_fr], Theta_0[idx_fr, idx_fr])
  # res[5], res[6]: UNALCE estimates the covariance only (no low-rank signal)
  # res[7:10]: UNALCE provides no interval estimates
  return(res)
}


read_one_res <- function(path){
  tmp <- read.csv(path, check.names = FALSE)
  vals <- tmp$C_fr
  vals <- vals[!is.na(vals)]
  
  file <- tools::file_path_sans_ext(basename(path))
  
  method <- if(grepl("^bc_", file)) {
    "BC"
  } else if(grepl("^eb_", file)) {
    "EB"
  } else if(grepl("^rotate_", file)) {
    "ROTATE"
  } else if(grepl("^pca_", file)) {
    "PCA"
  } else if(grepl("^fable_", file)) {
    "FABLE"
  } else if(grepl("^mgsp3000_", file)) {
    "MGSP-3000"
  } else if(grepl("^mgsp_", file)) {
    "MGSP"
  } else if(grepl("^glt_", file)) {
    "GLT"
  } else if(grepl("^poetdd_", file)) {
    "POET-DD"
  } else if(grepl("^poet_", file)) {
    "POET"
  } else if(grepl("^unalce_", file)) {
    "UNALCE"
  } else if(grepl("^flash_", file)) {
    "FLASH"
  } else if(grepl("^ebcd_", file)) {
    "EBCD"
  }
  
  variant <- sub("^[^_]+_", "", file)
  variant_lab <- switch(
    variant,
    "true_k"     = "k",
    "k_jic_over" = "JIC+10",
    "k_sqrt_p"   = "sqrt(p)",
    "k_hat"      = "JIC",
    "k_jic"      = "JIC",
    'k_def'     = 'adaptive',
    variant
  )
  
  label <- if(method %in% c("FABLE","MGSP","MGSP-3000","UNALCE","FLASH")) method else paste0(method," (",variant_lab,")")  
  data.frame(
    value = vals,
    Method = method,
    label = label
  )
}
