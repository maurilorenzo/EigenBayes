source('simulations/helpers_simulations.R')

# One replication (one seed) of simulations.R, so that the 50 replications can
# run as 50 independent jobs. Replication `seed` here is identical to iteration
# `sim = seed` of the loop in simulations.R (same set.seed(sim) and the same
# sequence of calls).
#
#   Rscript simulations/simulation_one_seed.R --scenario=3 --adapt_to_outcome=T --sparse=F --seed=17
#
# Any argument not given (e.g. when run locally) takes its default below.
# Each method's result is written as soon as that method finishes, to
#   simulations/<scenario folder>/seeds/<result name>_seed<seed>.csv
# Use simulations/combine_seeds.R to merge them into the files simulations.R writes.

sim_defaults <- list(scenario = "1", adapt_to_outcome = "F", sparse = "F", seed = "1", methods = "all", serial = "none", resid = "diag")
sim_args <- sim_defaults
for(a in commandArgs(trailingOnly = TRUE)){
  kv <- regmatches(a, regexec("^--([^=]+)=(.*)$", a))[[1]]
  if(length(kv) != 3 || !(kv[2] %in% names(sim_defaults))){
    stop("Unknown argument '", a, "'. Use --scenario=, --adapt_to_outcome=, --sparse=, --seed=, --methods=, --serial=, --resid=")
  }
  sim_args[[kv[2]]] <- kv[3]
}
scenario <- as.integer(sim_args$scenario)
adapt_to_outcome <- as.logical(sim_args$adapt_to_outcome)
sparse <- as.logical(sim_args$sparse)
seed <- as.integer(sim_args$seed)
if(is.na(scenario) || !(scenario %in% 1:4)) stop("--scenario must be 1, 2, 3 or 4")
if(is.na(adapt_to_outcome)) stop("--adapt_to_outcome must be T or F")
if(is.na(sparse)) stop("--sparse must be T or F")
if(is.na(seed) || seed < 1) stop("--seed must be a positive integer")
# --serial: "none" (iid rows, default), "factors" (AR(1) factors, a = 0.5, b = 0) or
# "errors" (AR(1) errors, a = 0, b = 0.5); not with both adapt_to_outcome and sparse.
# Loadings and residual variances are those of the iid setting with the same seed,
# adapt_to_outcome and sparse.
serial <- sim_args$serial
if(!(serial %in% c("none", "factors", "errors"))) stop("--serial must be none, factors or errors")
if(serial != "none" && adapt_to_outcome && sparse) stop("--serial: not with both --adapt_to_outcome=T and --sparse=T")
ar_coef <- switch(serial, none = c(a = 0, b = 0), factors = c(a = 0.5, b = 0), errors = c(a = 0, b = 0.5))
# --resid: "diag" (independent errors, default) or "block" (cross-sectionally correlated
# errors, blocks of 5 consecutive variables, rho = 0.4); "block" with serial = none, and the
# loadings and residual variances of the iid, adapt or sparse setting (not both adapt and sparse).
resid <- sim_args$resid
if(!(resid %in% c("diag", "block"))) stop("--resid must be diag or block")
if(resid == "block" && ((adapt_to_outcome && sparse) || serial != "none")) stop("--resid=block: only with --serial=none, and not with both --adapt_to_outcome=T and --sparse=T")
block_rho <- 0.4; block_size <- 5L
# --methods: "all" (default) or a list separated by "," or "+", e.g. glt,unalce
all_methods <- c("fable", "bc", "eb", "rotate", "pca", "flash", "ebcd", "glt", "poet", "unalce", "mgsp", "mgsp3000", "poetdd")
methods <- if(sim_args$methods == "all") all_methods else strsplit(sim_args$methods, "[,+]")[[1]]
if(length(methods) == 0 || !all(methods %in% all_methods)){
  stop("--methods must be 'all' or a list of: ", paste(all_methods, collapse = ", "))
}
print(paste0('scenario = ', scenario, ', adapt_to_outcome = ', adapt_to_outcome,
             ', sparse = ', sparse, ', seed = ', seed, ', methods = ', paste(methods, collapse = ','), ', serial = ', serial, ', resid = ', resid,
             if(resid == 'block') paste0(', rho = ', block_rho) else ''))

if(scenario == 1 | scenario == 2 ){
  k <- 10
  p <- 1000
  n <- 500
  if(scenario == 2){
    n <- 1000
  }
}

if(scenario == 3 | scenario == 4 ){
  k <- 10
  p <- 5000
  n <- 500
  if(scenario == 4){
    n <- 1000
  }
}

if(adapt_to_outcome){
  scenario <- scenario + 4
}
if(sparse){
  scenario <- scenario + 8
}
# serial dependence folders, for scenarios s = 1-4 (scenario here is s + 4 adapt + 8 sparse):
#   factors: 16 + s (iid-setting loadings), 24 + s (adapt), 28 + s (sparse)
#   errors:  20 + s (iid-setting loadings), 32 + s (adapt), 36 + s (sparse)
if(serial != "none"){
  s_base <- scenario - 4 * adapt_to_outcome - 8 * sparse
  offset <- if(adapt_to_outcome) c(factors = 24, errors = 32) else
    if(sparse) c(factors = 28, errors = 36) else c(factors = 16, errors = 20)
  scenario <- s_base + offset[[serial]]
}
# block-correlated errors folders: 40 + s (iid loadings), 44 + s (adapt), 48 + s (sparse)
if(resid == "block"){
  scenario <- scenario + 40
}

subsample_index<- 1:100

test_fable <- "fable" %in% methods; test_barigozzi_cho <- "bc" %in% methods
test_eigenbayes <- "eb" %in% methods; test_rotate <- "rotate" %in% methods
test_pca <- "pca" %in% methods; test_glt <- "glt" %in% methods
test_poet <- "poet" %in% methods; test_poetdd <- "poetdd" %in% methods; test_unalce <- "unalce" %in% methods
test_mgsp <- "mgsp" %in% methods; test_mgsp3000 <- "mgsp3000" %in% methods
test_flash <- "flash" %in% methods; test_ebcd <- "ebcd" %in% methods

k_sqrt_p <- floor(sqrt(p))

# same column names as in simulations.R
names <- c('L_fr', 'L_fr_sub',  'C_fr', 'C_fr_sub', 'X_fr', 'X_fr_sub', 'ci_cov', 'ci_len', 'cr_cov', 'cr_len', 'time', 'k')

seed_dir <- file.path("simulations", scenario, "seeds")
dir.create(seed_dir, recursive = TRUE, showWarnings = FALSE)

# write one result row (one method/variant, this seed)
save_row <- function(res_name, row){
  row <- as.data.frame(t(unname(row)))
  names(row) <- names
  write.csv(row, file.path(seed_dir, paste0(res_name, "_seed", seed, ".csv")), row.names = FALSE)
}


sim <- seed
set.seed(sim)
print(sim)
data <- gen_factor_data(
  n=n, p=p, psi_min=1, psi_max=5, r=k,
  loading_scales=seq(0.15, 0.25, length.out = k),
  adapt_to_outcome = adapt_to_outcome, sparse = sparse
)


idx_cvg=sample(1:p, 100)
idx_fr=(floor(p * 2 / 3)+1):p
if(sparse){
  idx_fr = data$sparse_idx
}

# serial dependence: same loadings and residual variances as the iid setting
# (gen_factor_data above, same seed), factors and errors redrawn as AR(1)
if(serial != "none"){
  ar_data <- simulate_ar1_factors(data$Lambda, data$Sigma, n = n, a = ar_coef[["a"]], b = ar_coef[["b"]])
  data$Y <- ar_data$Y
  data$F_mat <- ar_data$factors
  rm(ar_data)
  print(paste0("serial dependence: a = ", ar_coef[["a"]], ", b = ", ar_coef[["b"]]))
}

# block-correlated errors: same loadings and residual variances as the iid setting
# (gen_factor_data above, same seed), factors F and standard-normal draws Z redrawn
if(resid == "block"){
  F_block <- matrix(rnorm(n * ncol(data$Lambda)), nrow = n)
  Z_block <- matrix(rnorm(n * nrow(data$Lambda)), nrow = n)
  block_data <- simulate_block_residuals(F_block, data$Lambda, Z_block, data$Sigma,
                                         rho = block_rho, block_size = block_size)
  data$Y <- block_data$Y
  data$F_mat <- F_block
  Sigma_e <- block_data$Sigma_e
  rm(block_data, F_block, Z_block); gc()
  print(paste0("block-correlated errors: rho = ", block_rho, ", block size = ", block_size))
}


Lambda_outer_0 <- tcrossprod(data$Lambda)
# true covariance: Lambda Lambda' + diag(sigmas_sq), or Lambda Lambda' + Sigma_e with block-correlated errors
Theta_0 <- if(resid == "block") Lambda_outer_0 + Sigma_e else Lambda_outer_0 + diag(data$Sigma)
if(resid == "block"){ rm(Sigma_e); gc() }
X <- data$F_mat %*% t(data$Lambda)

k_bn <- estimate_r_bn(data$Y)
k_ah <- estimate_r_ah(data$Y)
k_over <- floor(sqrt(n))

if(test_fable){
  ptm <- proc.time()
  fable_est <- FABLEPosteriorMean_2(data$Y)
  fable_time <- proc.time() - ptm
  save_row("fable_k_hat", c(compute_metrics_fable(fable_est, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr),
                            fable_time[3], fable_est$estRank))
  k_jic <- fable_est$estRank
  rm(fable_est)
} else if(test_barigozzi_cho || test_eigenbayes || test_rotate || test_pca || test_glt || test_poet || test_poetdd || test_ebcd){
  # FABLE not selected: its point estimate is still computed, only to obtain
  # k_jic (as above); no FABLE result is saved
  k_jic <- FABLEPosteriorMean_2(data$Y)$estRank
}

if(test_barigozzi_cho){
  # true k
  ptm <- proc.time()
  bc_est <- barigozzi_cho_est(data$Y, k)
  bc_time <- proc.time() - ptm
  save_row("bc_true_k", c(compute_metrics(bc_est, idx_cvg=idx_cvg, idx_fr=idx_fr), bc_time[3], k))
  # k_hat jic
  ptm <- proc.time()
  bc_est <- barigozzi_cho_est(data$Y, k_jic)
  bc_time <- proc.time() - ptm
  save_row("bc_k_jic", c(compute_metrics(bc_est, idx_cvg=idx_cvg, idx_fr=idx_fr), bc_time[3], k_jic))
  # k_hat jic + 10
  ptm <- proc.time()
  bc_est <- barigozzi_cho_est(data$Y, k_jic + 10)
  bc_time <- proc.time() - ptm
  save_row("bc_k_jic_over", c(compute_metrics(bc_est, idx_cvg=idx_cvg, idx_fr=idx_fr), bc_time[3], k_jic +10))
  # k sqrt p
  ptm <- proc.time()
  bc_est <- barigozzi_cho_est(data$Y, k_sqrt_p)
  bc_time <- proc.time() - ptm
  save_row("bc_k_sqrt_p", c(compute_metrics(bc_est, idx_cvg=idx_cvg, idx_fr=idx_fr), bc_time[3], k_sqrt_p))
}

if(test_eigenbayes){
  ptm <- proc.time()
  s_Y <- svd(data$Y)
  # true k
  eb_est <- eigenbayes_point_est(data$Y, s_Y, k)
  eb_time <- proc.time() - ptm
  save_row("eb_true_k", c(compute_metrics(eb_est, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr),
                          eb_time[3], k))
  # k_hat jic
  eb_est <- eigenbayes_point_est(data$Y, s_Y, k_jic)
  save_row("eb_k_jic", c(compute_metrics(eb_est, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr),
                         eb_time[3], k_jic))
  # k_hat jic + 10
  eb_est <- eigenbayes_point_est(data$Y, s_Y, k_jic+10)
  save_row("eb_k_jic_over", c(compute_metrics(eb_est, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr),
                              eb_time[3], k_jic +10))
  # k sqrt p
  eb_est <- eigenbayes_point_est(data$Y, s_Y, k_sqrt_p)
  save_row("eb_k_sqrt_p", c(compute_metrics(eb_est, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr),
                            eb_time[3], k_sqrt_p))
}

if(test_rotate){
  # true k
  ptm <- proc.time()
  rot_est <- rotate_est(data$Y, k)
  rotate_time <- proc.time() - ptm
  save_row("rotate_true_k", c(compute_metrics(rot_est, idx_cvg=idx_cvg, idx_fr=idx_fr), rotate_time[3], k))
  # k_hat jic
  ptm <- proc.time()
  rot_est <- rotate_est(data$Y, k_jic)
  rot_time <- proc.time() - ptm
  save_row("rotate_k_jic", c(compute_metrics(rot_est, idx_cvg=idx_cvg, idx_fr=idx_fr), rot_time[3], k_jic))
  # k_hat jic + 10
  ptm <- proc.time()
  rot_est <- rotate_est(data$Y, k_jic + 10)
  rot_time <- proc.time() - ptm
  save_row("rotate_k_jic_over", c(compute_metrics(rot_est, idx_cvg=idx_cvg, idx_fr=idx_fr), rot_time[3], k_jic + 10))
  # k sqrt p
  ptm <- proc.time()
  rot_est <- rotate_est(data$Y, k_sqrt_p)
  rotate_time <- proc.time() - ptm
  save_row("rotate_k_sqrt_p", c(compute_metrics(rot_est,idx_cvg=idx_cvg, idx_fr=idx_fr), rotate_time[3], k_sqrt_p))
}

if(test_pca){
  # the SVD of Y is computed in the EB block; compute it here if EB is not run
  if(!test_eigenbayes) s_Y <- svd(data$Y)
  # true k
  ptm <- proc.time()
  pca_est <- spectral_est(data$Y, s_Y, k)
  pca_time <- proc.time() - ptm
  save_row("pca_true_k", c(compute_metrics(pca_est, idx_cvg=idx_cvg, idx_fr=idx_fr), pca_time[3], k))
  # k_hat jic
  ptm <- proc.time()
  pca_est <- spectral_est(data$Y, s_Y, k_jic)
  pca_time <- proc.time() - ptm
  save_row("pca_k_jic", c(compute_metrics(pca_est, idx_cvg=idx_cvg, idx_fr=idx_fr), pca_time[3], k_jic))
  # k_hat jic + 10
  ptm <- proc.time()
  pca_est <- spectral_est(data$Y, s_Y, k_jic + 10)
  pca_time <- proc.time() - ptm
  save_row("pca_k_jic_over", c(compute_metrics(pca_est, idx_cvg=idx_cvg, idx_fr=idx_fr), pca_time[3], k_jic + 10))
  # k sqrt p
  ptm <- proc.time()
  pca_est <- spectral_est(data$Y, s_Y, k_sqrt_p)
  pca_time <- proc.time() - ptm
  save_row("pca_k_sqrt_p", c(compute_metrics(pca_est, idx_cvg=idx_cvg, idx_fr=idx_fr), pca_time[3], k_sqrt_p))
}

if(test_flash){
  # flashier: var_type = 2, backfit = TRUE, other arguments at their defaults
  # (see flash_est); intervals from 4000 draws of its posterior sampler.
  # k column: number of factors in the fit
  ptm <- proc.time()
  flash_fit <- tryCatch(flash_est(data$Y), error = function(e) e)
  flash_time <- proc.time() - ptm
  if(inherits(flash_fit, "error")){
    print(paste0('flashier failed in replication ', sim, ': ', conditionMessage(flash_fit)))
    save_row("flash_k_def", c(rep(NA_real_, 10), flash_time[3], NA_real_))
  } else {
    save_row("flash_k_def", c(compute_metrics_flash(flash_fit, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr),
                              flash_time[3], flash_fit$K))
  }
  rm(flash_fit); gc()
}

if(test_ebcd){
  # EBCD: Kmax = k, k_jic, k_jic + 10, sqrt(p), other arguments at the package
  # defaults (see ebcd_est). Failed fits give NA metrics. k column: Kmax.
  run_ebcd <- function(K){
    ptm <- proc.time()
    ebcd_fit <- tryCatch(ebcd_est(data$Y, K), error = function(e) e)
    ebcd_time <- proc.time() - ptm
    if(inherits(ebcd_fit, "error")){
      print(paste0('EBCD (Kmax = ', K, ') failed in replication ', sim, ': ', conditionMessage(ebcd_fit)))
      return(c(rep(NA_real_, 10), ebcd_time[3], K))
    }
    print(paste0('EBCD (Kmax = ', K, '): ', ebcd_fit$backfit_iters, ' backfit iterations, ', round(ebcd_time[3]), ' s'))
    c(compute_metrics_ebcd(ebcd_fit, idx_fr=idx_fr), ebcd_time[3], K)
  }
  # true k
  save_row("ebcd_true_k", run_ebcd(k))
  # k_hat jic
  save_row("ebcd_k_jic", run_ebcd(k_jic))
  # k_hat jic + 10
  save_row("ebcd_k_jic_over", run_ebcd(k_jic + 10))
  # k sqrt p
  save_row("ebcd_k_sqrt_p", run_ebcd(k_sqrt_p))
  gc()
}

if(test_glt){
  # Hmax = k, k_jic, k_jic + 10, sqrt(p); MCMC length as in the authors' simulations (10,000 iterations, 6,000 burn-in).
  # Failed fits (e.g. summary() stops when no draw passes the admissibility
  # filter) give NA metrics. k column: posterior mean number of factors.
  run_glt <- function(Hmax){
    # glt requires Hmax > 1: if k_jic = 1, Hmax = 2 is used instead
    Hmax <- max(Hmax, 2)
    ptm <- proc.time()
    glt_fit <- tryCatch(glt_est(data$Y, Hmax), error = function(e) e)
    glt_time <- proc.time() - ptm
    if(inherits(glt_fit, "error")){
      print(paste0('GLT (Hmax = ', Hmax, ') failed in replication ', sim, ': ', conditionMessage(glt_fit)))
      return(c(rep(NA_real_, 10), glt_time[3], NA_real_))
    }
    c(compute_metrics_glt(glt_fit, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr),
      glt_time[3], glt_fit$H_hat)
  }
  # true k
  save_row("glt_true_k", run_glt(k))
  # k_hat jic
  save_row("glt_k_jic", run_glt(k_jic))
  # k_hat jic + 10
  save_row("glt_k_jic_over", run_glt(k_jic + 10))
  # k sqrt p
  save_row("glt_k_sqrt_p", run_glt(k_sqrt_p))
  gc()
}

if(test_unalce){
  # grid, precision and MC selection as in competitors/unalce_paper.R
  # k column: rank of the selected fit
  ptm <- proc.time()
  unalce_fit_res <- tryCatch(unalce_est(data$Y), error = function(e) e)
  unalce_time <- proc.time() - ptm
  if(inherits(unalce_fit_res, "error")){
    print(paste0('UNALCE failed in replication ', sim, ': ', conditionMessage(unalce_fit_res)))
    save_row("unalce_k_def", c(rep(NA_real_, 10), unalce_time[3], NA_real_))
  } else {
    print(unalce_fit_res$grid)
    save_row("unalce_k_def", c(compute_metrics_unalce(unalce_fit_res, idx_fr=idx_fr),
                               unalce_time[3], unalce_fit_res$rank))
  }
  rm(unalce_fit_res); gc()
}

if(test_mgsp){
  ptm <- proc.time()
  # 'covSamples' would store a p x p x 4000 array (32 GB at p = 1000), so the
  # idx_cvg submatrix draws are rebuilt from 'factSamples' + 'sigSamples'
  out_msgp = linearMGSP(X = data$Y, nrun = 10000, burn = 6000, output=c('covMean', 'factSamples', 'sigSamples', 'numFactors'), verbose=T)
  msgp_time <- proc.time() - ptm
  res_msgp<-compute_metrics_mgsp(out_msgp, data$Y, compute_coverage_=TRUE,idx_cvg=idx_cvg,idx_fr=idx_fr)
  # k column: posterior mean number of factors (as for GLT)
  save_row("mgsp_k_def", c(res_msgp, msgp_time[3], mean(out_msgp$numFacts)))
  rm(out_msgp); gc()
}

if(test_mgsp3000){
  # MGSP with the shorter chain of the FABLE authors' code: 3,000 iterations,
  # 1,000 burn-in; everything else as for mgsp above
  ptm <- proc.time()
  out_msgp = linearMGSP(X = data$Y, nrun = 3000, burn = 1000, output=c('covMean', 'factSamples', 'sigSamples', 'numFactors'), verbose=T)
  msgp_time <- proc.time() - ptm
  res_msgp<-compute_metrics_mgsp(out_msgp, data$Y, compute_coverage_=TRUE,idx_cvg=idx_cvg,idx_fr=idx_fr)
  save_row("mgsp3000_k_def", c(res_msgp, msgp_time[3], mean(out_msgp$numFacts)))
  rm(out_msgp); gc()
}

if(test_poet){
  # C = 0.5 (paper), K as for the other methods; out-of-memory fits give NA metrics
  # true k
  ptm <- proc.time()
  poet_fit <- poet_est(data$Y, k)
  poet_time <- proc.time() - ptm
  save_row("poet_true_k", c(compute_metrics_poet(poet_fit, idx_fr=idx_fr), poet_time[3], k))
  rm(poet_fit); gc()
  # k_hat jic
  ptm <- proc.time()
  poet_fit <- poet_est(data$Y, k_jic)
  poet_time <- proc.time() - ptm
  save_row("poet_k_jic", c(compute_metrics_poet(poet_fit, idx_fr=idx_fr), poet_time[3], k_jic))
  rm(poet_fit); gc()
  # k_hat jic + 10
  ptm <- proc.time()
  poet_fit <- poet_est(data$Y, k_jic + 10)
  poet_time <- proc.time() - ptm
  save_row("poet_k_jic_over", c(compute_metrics_poet(poet_fit, idx_fr=idx_fr), poet_time[3], k_jic + 10))
  rm(poet_fit); gc()
  # k sqrt p
  ptm <- proc.time()
  poet_fit <- poet_est(data$Y, k_sqrt_p)
  poet_time <- proc.time() - ptm
  save_row("poet_k_sqrt_p", c(compute_metrics_poet(poet_fit, idx_fr=idx_fr), poet_time[3], k_sqrt_p))
  rm(poet_fit); gc()
}

if(test_poetdd){
  # POET with the package's data-driven C = POETCmin + 0.1 (smallest C giving a
  # positive definite residual covariance, + 0.1); K as for the other methods
  # true k
  ptm <- proc.time()
  poet_fit <- poet_est(data$Y, k, C = -Inf)
  print(paste0('POET data-driven C (K = ', k, '): ', poet_fit$C))
  poet_time <- proc.time() - ptm
  save_row("poetdd_true_k", c(compute_metrics_poet(poet_fit, idx_fr=idx_fr), poet_time[3], k))
  rm(poet_fit); gc()
  # k_hat jic
  ptm <- proc.time()
  poet_fit <- poet_est(data$Y, k_jic, C = -Inf)
  print(paste0('POET data-driven C (K = ', k_jic, '): ', poet_fit$C))
  poet_time <- proc.time() - ptm
  save_row("poetdd_k_jic", c(compute_metrics_poet(poet_fit, idx_fr=idx_fr), poet_time[3], k_jic))
  rm(poet_fit); gc()
  # k_hat jic + 10
  ptm <- proc.time()
  poet_fit <- poet_est(data$Y, k_jic + 10, C = -Inf)
  print(paste0('POET data-driven C (K = ', k_jic + 10, '): ', poet_fit$C))
  poet_time <- proc.time() - ptm
  save_row("poetdd_k_jic_over", c(compute_metrics_poet(poet_fit, idx_fr=idx_fr), poet_time[3], k_jic + 10))
  rm(poet_fit); gc()
  # k sqrt p
  ptm <- proc.time()
  poet_fit <- poet_est(data$Y, k_sqrt_p, C = -Inf)
  print(paste0('POET data-driven C (K = ', k_sqrt_p, '): ', poet_fit$C))
  poet_time <- proc.time() - ptm
  save_row("poetdd_k_sqrt_p", c(compute_metrics_poet(poet_fit, idx_fr=idx_fr), poet_time[3], k_sqrt_p))
  rm(poet_fit); gc()
}

print(paste0('seed ', seed, ' done'))
