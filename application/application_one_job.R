source('simulations/helpers_simulations.R')

# Out-of-sample log-likelihood on the ImmGen gene-expression data (Section 5 of
# the paper), for ONE random 80/20 train-test split, so that the 50 splits (and,
# for the slow methods, each number of factors) can run as independent jobs.
#
#   Rscript application/application_one_job.R --split=3 --methods=eb,bc,pca --k=all
#   Rscript application/application_one_job.R --split=3 --methods=glt --k=k120
#
# --split    split id (1-50); the test set is sample(1:n, floor(0.2 n)) after set.seed(split)
# --methods  "all" or a list of: eb, bc, pca, rotate, glt, ebcd, poet, poetdd (need a number of
#            factors) and fable, flash, mgsp, mgsp3000, mgsp5000 (choose it themselves);
#            mgsp = 10,000 iterations / 6,000 burn-in, mgsp3000 = 3,000 / 1,000,
#            mgsp5000 = 5,000 / 2,500
# --k        number of factors for eb, bc, pca, rotate, glt, ebcd, poet, poetdd: "all" or a list of
#            k40, k50, ..., k160 (the grid of the paper), jic10 (k_jic + 10, with
#            k_jic the FABLE rank estimate on the training data) and sqrtp (floor(sqrt(p)))
#
# Each fit is written as soon as it finishes, to
#   application/results/split<split>/<method>_<k label>.csv     (one row per test sample)
# with the log-density of every test sample under the estimated covariance (mean 0),
# so that the paired t-tests of the paper can be computed. Methods that choose the
# number of factors themselves are written as <method>_default.csv.

app_defaults <- list(split = "1", methods = "all", k = "all")
app_args <- app_defaults
for(a in commandArgs(trailingOnly = TRUE)){
  kv <- regmatches(a, regexec("^--([^=]+)=(.*)$", a))[[1]]
  if(length(kv) != 3 || !(kv[2] %in% names(app_defaults))){
    stop("Unknown argument '", a, "'. Use --split=, --methods=, --k=")
  }
  app_args[[kv[2]]] <- kv[3]
}
split_id <- as.integer(app_args$split)
if(is.na(split_id) || split_id < 1) stop("--split must be a positive integer")

k_methods <- c("eb", "bc", "pca", "rotate", "glt", "ebcd", "poet", "poetdd")
default_methods <- c("fable", "flash", "mgsp", "mgsp3000", "mgsp5000")
# poet and poetdd last, so that the seeds of the other methods (fit_seed) are unchanged
all_methods <- c(setdiff(k_methods, c("poet", "poetdd")), default_methods, "poet", "poetdd")
methods <- if(app_args$methods == "all") all_methods else strsplit(app_args$methods, "[,+]")[[1]]
if(length(methods) == 0 || !all(methods %in% all_methods)){
  stop("--methods must be 'all' or a list of: ", paste(all_methods, collapse = ", "))
}
k_grid <- seq(40, 160, by = 10)
all_k_labels <- c(paste0("k", k_grid), "jic10", "sqrtp")
k_labels <- if(app_args$k == "all") all_k_labels else strsplit(app_args$k, "[,+]")[[1]]
if(length(k_labels) == 0 || !all(k_labels %in% all_k_labels)){
  stop("--k must be 'all' or a list of: ", paste(all_k_labels, collapse = ", "))
}
print(paste0("split = ", split_id, ", methods = ", paste(methods, collapse = ","),
             ", k = ", paste(k_labels, collapse = ",")))

# data: 628 samples x 5000 genes, each gene transformed by Phi^{-1}(F_j(.))
# (supplement, Section 3)
Y_norm <- readRDS('application/data/Y_gene_norm.rds')
n_all <- nrow(Y_norm)
set.seed(split_id)
test_idx <- sample(1:n_all, floor(0.2 * n_all))
Y_train <- as.matrix(Y_norm[-test_idx, ])
Y_test <- as.matrix(Y_norm[test_idx, ])
rm(Y_norm)
n <- nrow(Y_train)
p <- ncol(Y_train)
print(paste0("train: ", n, " x ", p, ", test: ", nrow(Y_test), " x ", ncol(Y_test)))

out_dir <- file.path("application", "results", paste0("split", split_id))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# log-density of each test sample under N(0, Sigma_hat)
oos_log_lik <- function(Sigma_hat){
  stopifnot(all(dim(Sigma_hat) == c(p, p)), all(is.finite(Sigma_hat)))
  as.vector(mvtnorm::dmvnorm(Y_test, mean = rep(0, p), sigma = Sigma_hat, log = TRUE))
}
save_ll <- function(method, k_label, k, ll, time){
  out <- data.frame(split = split_id, method = method, k_label = k_label, k = k,
                    time = time, test_row = test_idx, loglik = ll)
  path <- file.path(out_dir, paste0(method, "_", k_label, ".csv"))
  write.csv(out, path, row.names = FALSE)
  print(paste0(method, " (", k_label, ", k = ", k, "): sum log-lik = ",
               format(sum(ll), digits = 10), ", time = ", round(time, 1), " s -> ", path))
}
# each fit gets its own seed, so a result does not depend on which other
# methods or k ran in the same job
fit_seed <- function(method, k){ 1e6 * split_id + 1e3 * match(method, all_methods) + k }
# mgsp3000 and mgsp5000 use the seed of mgsp, so their chains are the first 3,000
# and 5,000 iterations of the mgsp chain on the same split (burn-in only changes
# which draws are kept)
seed_method <- function(method){ if(method %in% c("mgsp3000", "mgsp5000")) "mgsp" else method }
# fit_fun() returns list(Sigma = estimated covariance, k = number of factors to
# record); time = fit + covariance construction. A failed fit is reported in the
# log, writes no result file, and the job goes on with the next fit.
fit_and_save <- function(method, label, k, fit_fun){
  tryCatch({
    set.seed(fit_seed(seed_method(method), k))
    ptm <- proc.time()
    out <- fit_fun()
    fit_time <- unname((proc.time() - ptm)[3])
    save_ll(method, label, out$k, oos_log_lik(out$Sigma), fit_time)
  }, error = function(e){
    print(paste0(method, " (", label, ", k = ", k, ") FAILED: ", conditionMessage(e)))
  })
  invisible(gc())
}

# number of factors behind each label; FABLE also gives k_jic
need_k <- any(methods %in% k_methods)
k_jic <- NA
if("fable" %in% methods || (need_k && "jic10" %in% k_labels)){
  ptm <- proc.time()
  fable_est <- FABLEPosteriorMean_2(Y_train)
  fable_time <- unname((proc.time() - ptm)[3])
  k_jic <- fable_est$estRank
  print(paste0("k_jic = ", k_jic))
  if("fable" %in% methods){
    save_ll("fable", "default", k_jic, oos_log_lik(fable_est$FABLEPostMean), fable_time)
  }
  rm(fable_est); invisible(gc())
}
k_of <- function(label){
  if(label == "jic10") return(k_jic + 10)
  if(label == "sqrtp") return(floor(sqrt(p)))
  as.integer(sub("^k", "", label))
}

if(any(c("eb", "pca") %in% methods)) s_Y <- svd(Y_train)

for(label in k_labels){
  if(!need_k) break
  k <- k_of(label)

  if("eb" %in% methods) fit_and_save("eb", label, k, function(){
    est <- eigenbayes_point_est(Y_train, s_Y, k)
    list(Sigma = tcrossprod(est$Lambda_hat) + diag(est$sigmas_sq_mean), k = k)
  })

  if("bc" %in% methods) fit_and_save("bc", label, k, function(){
    est <- barigozzi_cho_est(Y_train, k)
    list(Sigma = tcrossprod(est$Lambda_hat) + diag(est$sigmas_sq_hat), k = k)
  })

  if("pca" %in% methods) fit_and_save("pca", label, k, function(){
    est <- spectral_est(Y_train, s_Y, k)
    list(Sigma = tcrossprod(est$Lambda_hat) + diag(est$sigmas_sq_hat), k = k)
  })

  if("rotate" %in% methods) fit_and_save("rotate", label, k, function(){
    est <- rotate_est(Y_train, k)
    list(Sigma = tcrossprod(est$Lambda_hat) + diag(est$sigmas_sq_hat), k = k)
  })

  if("ebcd" %in% methods) fit_and_save("ebcd", label, k, function(){
    fit <- ebcd_est(Y_train, k)
    print(paste0("EBCD (Kmax = ", k, "): ", fit$backfit_iters, " backfit iterations"))
    list(Sigma = fit$Theta_hat, k = k)
  })

  if("glt" %in% methods) fit_and_save("glt", label, k, function(){
    # as in the simulations: Hmax >= 2
    Hmax <- max(k, 2)
    fit <- glt_est(Y_train, Hmax)
    print(paste0("GLT (Hmax = ", Hmax, "): posterior mean number of factors = ", fit$H_hat))
    list(Sigma = fit$Theta_hat, k = Hmax)
  })

  if("poet" %in% methods) fit_and_save("poet", label, k, function(){
    # as in the simulations: C = 0.5, soft thresholding, matrix = 'vad'; if the
    # estimated covariance is not positive definite, refit with the package's
    # data-driven C = POETCmin + 0.1 (C_min computed by POETCmin_fast)
    fit <- poet_est(Y_train, k, C = 0.5, pd_fallback = TRUE)
    if(isTRUE(fit$out_of_memory)) stop(fit$message)
    print(paste0("POET (K = ", k, "): C = 0.5 positive definite: ", fit$pd_initial, ", C used = ", fit$C))
    list(Sigma = fit$SigmaY, k = k)
  })

  if("poetdd" %in% methods) fit_and_save("poetdd", label, k, function(){
    # POET with the package's data-driven C = POETCmin + 0.1 (smallest C giving a
    # positive definite residual covariance, + 0.1); otherwise as poet
    fit <- poet_est(Y_train, k, C = -Inf)
    if(isTRUE(fit$out_of_memory)) stop(fit$message)
    print(paste0("POET data-driven C (K = ", k, "): ", fit$C))
    list(Sigma = fit$SigmaY, k = k)
  })
}

if("flash" %in% methods) fit_and_save("flash", "default", 0, function(){
  fit <- flash_est(Y_train)
  list(Sigma = fit$Theta_hat, k = fit$K)
})

if("mgsp" %in% methods) fit_and_save("mgsp", "default", 0, function(){
  # same chain as in the simulations: 10,000 iterations, 6,000 burn-in
  out <- linearMGSP(X = Y_train, nrun = 10000, burn = 6000,
                    output = c('covMean', 'numFactors'), verbose = TRUE)
  list(Sigma = out$covMean, k = mean(out$numFacts))
})

if("mgsp3000" %in% methods) fit_and_save("mgsp3000", "default", 0, function(){
  # shorter chain, as in the paper: 3,000 iterations, 1,000 burn-in
  out <- linearMGSP(X = Y_train, nrun = 3000, burn = 1000,
                    output = c('covMean', 'numFactors'), verbose = TRUE)
  list(Sigma = out$covMean, k = mean(out$numFacts))
})

if("mgsp5000" %in% methods) fit_and_save("mgsp5000", "default", 0, function(){
  # 5,000 iterations, the first half (2,500) as burn-in
  out <- linearMGSP(X = Y_train, nrun = 5000, burn = 2500,
                    output = c('covMean', 'numFactors'), verbose = TRUE)
  list(Sigma = out$covMean, k = mean(out$numFacts))
})

print(paste0("split ", split_id, " done"))
