source('simulations/helpers_simulations.R')

n_sim <- 50

# Settings from the command line, e.g. from a Slurm job:
#   Rscript simulations/simulations.R --scenario=3 --adapt_to_outcome=T --sparse=F
# Any argument not given (e.g. when run locally) takes its default below.
sim_defaults <- list(scenario = "1", adapt_to_outcome = "F", sparse = "F")
sim_args <- sim_defaults
for(a in commandArgs(trailingOnly = TRUE)){
  kv <- regmatches(a, regexec("^--([^=]+)=(.*)$", a))[[1]]
  if(length(kv) != 3 || !(kv[2] %in% names(sim_defaults))){
    stop("Unknown argument '", a, "'. Use --scenario=, --adapt_to_outcome=, --sparse=")
  }
  sim_args[[kv[2]]] <- kv[3]
}
scenario <- as.integer(sim_args$scenario)
adapt_to_outcome <- as.logical(sim_args$adapt_to_outcome)
sparse <- as.logical(sim_args$sparse)
if(is.na(scenario) || !(scenario %in% 1:4)) stop("--scenario must be 1, 2, 3 or 4")
if(is.na(adapt_to_outcome)) stop("--adapt_to_outcome must be T or F")
if(is.na(sparse)) stop("--sparse must be T or F")
print(paste0('scenario = ', scenario, ', adapt_to_outcome = ', adapt_to_outcome, ', sparse = ', sparse))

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

subsample_index<- 1:100 

bc_true_k <- data.frame()
bc_k_jic <- data.frame()
bc_k_jic_over <- data.frame()
bc_k_sqrt_p <- data.frame()

eb_true_k <- data.frame()
eb_k_jic <- data.frame()
eb_k_jic_over <- data.frame()
eb_k_sqrt_p <- data.frame()

rotate_true_k <- data.frame()
rotate_k_jic <- data.frame()
rotate_k_jic_over <- data.frame()
rotate_k_sqrt_p <- data.frame()

pca_true_k <- data.frame()
pca_k_jic <- data.frame()
pca_k_jic_over <- data.frame()
pca_k_over <- data.frame()
pca_k_sqrt_p <- data.frame()

fable_k_hat <- data.frame()
fable_true_k <- data.frame()
fable_k_jic_over <- data.frame()
fable_k_sqrt_p <- data.frame()

mgsp_k_def <- data.frame()

unalce_k_def <- data.frame()

flash_k_def <- data.frame()

ebcd_true_k <- data.frame()
ebcd_k_jic <- data.frame()
ebcd_k_jic_over <- data.frame()
ebcd_k_sqrt_p <- data.frame()

glt_true_k <- data.frame()
glt_k_jic <- data.frame()
glt_k_jic_over <- data.frame()
glt_k_sqrt_p <- data.frame()

poet_true_k <- data.frame()
poet_k_jic <- data.frame()
poet_k_jic_over <- data.frame()
poet_k_sqrt_p <- data.frame()

test_barigozzi_cho <- T; test_eigenbayes <- T; test_fable <- T; test_pca <- T;
test_rotate <- T; test_mgsp <- T; test_glt <- T; test_poet <- T; test_unalce <- T
test_flash <- T; test_ebcd <- T




k_sqrt_p <- floor(sqrt(p))


n_sim <- 50
for(sim in 1:n_sim){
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
  
  
  Lambda_outer_0 <- tcrossprod(data$Lambda)
  Theta_0 <- Lambda_outer_0 + diag(data$Sigma)
  X <- data$F_mat %*% t(data$Lambda)
  
  k_bn <- estimate_r_bn(data$Y)
  k_ah <- estimate_r_ah(data$Y)
  k_over <- floor(sqrt(n))
  
  if(test_fable){
    ptm <- proc.time() 
    fable_est <- FABLEPosteriorMean_2(data$Y)
    fable_time <- proc.time() - ptm
    fable_est$estRank
    fable_k_hat <- rbind(fable_k_hat, c(compute_metrics_fable(fable_est, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr),
                                        fable_time[3], fable_est$estRank))
    fable_k_hat
    k_jic <- fable_est$estRank
    rm(fable_est)
  }
  
  if(test_barigozzi_cho){
    # true k
    ptm <- proc.time() 
    bc_est <- barigozzi_cho_est(data$Y, k)
    bc_time <- proc.time() - ptm
    bc_true_k <- rbind(bc_true_k, c(compute_metrics(bc_est, idx_cvg=idx_cvg, idx_fr=idx_fr), bc_time[3], k))
    bc_true_k
    # k_hat jic
    ptm <- proc.time() 
    bc_est <- barigozzi_cho_est(data$Y, k_jic)
    bc_time <- proc.time() - ptm
    bc_k_jic <- rbind(bc_k_jic, c(compute_metrics(bc_est, idx_cvg=idx_cvg, idx_fr=idx_fr), bc_time[3], k_jic))
    # k_hat jic + 5
    ptm <- proc.time() 
    bc_est <- barigozzi_cho_est(data$Y, k_jic + 10)
    bc_time <- proc.time() - ptm
    bc_k_jic_over <- rbind(bc_k_jic_over, c(compute_metrics(bc_est, idx_cvg=idx_cvg, idx_fr=idx_fr), bc_time[3], k_jic +10))
    # k sqrt p
    ptm <- proc.time() 
    bc_est <- barigozzi_cho_est(data$Y, k_sqrt_p)
    bc_time <- proc.time() - ptm
    bc_k_sqrt_p <- rbind(bc_k_sqrt_p, c(compute_metrics(bc_est, idx_cvg=idx_cvg, idx_fr=idx_fr), bc_time[3], k_sqrt_p))
    
  }
  
  if(test_eigenbayes){
    ptm <- proc.time() 
    s_Y <- svd(data$Y)
    # true k
    #ptm <- proc.time() 
    eb_est <- eigenbayes_point_est(data$Y, s_Y, k)
    eb_time <- proc.time() - ptm
    eb_true_k <- rbind(eb_true_k, c(compute_metrics(eb_est, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr), 
                                    eb_time[3], k))
    eb_true_k
    # k_hat jic
    #ptm <- proc.time() 
    eb_est <- eigenbayes_point_est(data$Y, s_Y, k_jic)
    #eb_time <- proc.time() - ptm
    eb_k_jic <- rbind(eb_k_jic, c(compute_metrics(eb_est, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr), 
                                  eb_time[3], k_jic))
    # k_hat jic + 5
    #ptm <- proc.time() 
    eb_est <- eigenbayes_point_est(data$Y, s_Y, k_jic+10)
    #eb_time <- proc.time() - ptm
    eb_k_jic_over <- rbind(eb_k_jic_over, c(compute_metrics(eb_est, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr),
                                            eb_time[3], k_jic +10))
    # k sqrt p
    #ptm <- proc.time() 
    eb_est <- eigenbayes_point_est(data$Y, s_Y, k_sqrt_p)
    #eb_time <- proc.time() - ptm
    eb_k_sqrt_p <- rbind(eb_k_sqrt_p, c(compute_metrics(eb_est, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr),
                                        eb_time[3], k_sqrt_p))
    
  }
  
  if(test_rotate){
    # true k
    ptm <- proc.time() 
    rot_est <- rotate_est(data$Y, k)
    rotate_time <- proc.time() - ptm
    rotate_true_k <- rbind(rotate_true_k, c(compute_metrics(rot_est, idx_cvg=idx_cvg, idx_fr=idx_fr), rotate_time[3], k))
    # k_hat jic
    ptm <- proc.time() 
    rot_est <- rotate_est(data$Y, k_jic)
    rot_time <- proc.time() - ptm
    rotate_k_jic <- rbind(rotate_k_jic, c(compute_metrics(rot_est, idx_cvg=idx_cvg, idx_fr=idx_fr), rot_time[3], k_jic))
    # k_hat jic + 10
    ptm <- proc.time() 
    rot_est <- rotate_est(data$Y, k_jic + 10)
    rot_time <- proc.time() - ptm
    rotate_k_jic_over <- rbind(rotate_k_jic_over, c(compute_metrics(rot_est, idx_cvg=idx_cvg, idx_fr=idx_fr), rot_time[3], k_jic + 10))
    # k sqrt p
    ptm <- proc.time() 
    rot_est <- rotate_est(data$Y, k_sqrt_p)
    rotate_time <- proc.time() - ptm
    rotate_k_sqrt_p <- rbind(rotate_k_sqrt_p, c(compute_metrics(rot_est,idx_cvg=idx_cvg, idx_fr=idx_fr), rotate_time[3], k_sqrt_p))
  }
  
  if(test_pca){
    # true k
    ptm <- proc.time() 
    pca_est <- spectral_est(data$Y, s_Y, k)
    pca_time <- proc.time() - ptm
    pca_true_k <- rbind(pca_true_k, c(compute_metrics(pca_est, idx_cvg=idx_cvg, idx_fr=idx_fr), pca_time[3], k))
    # k_hat jic
    ptm <- proc.time() 
    pca_est <- spectral_est(data$Y, s_Y, k_jic)
    pca_time <- proc.time() - ptm
    pca_k_jic <- rbind(pca_k_jic, c(compute_metrics(pca_est, idx_cvg=idx_cvg, idx_fr=idx_fr), pca_time[3], k_jic))
    # k_hat jic + 10
    ptm <- proc.time() 
    pca_est <- spectral_est(data$Y, s_Y, k_jic + 10)
    pca_time <- proc.time() - ptm
    pca_k_jic_over <- rbind(pca_k_jic_over, c(compute_metrics(pca_est, idx_cvg=idx_cvg, idx_fr=idx_fr), pca_time[3], k_jic + 10))
     # k sqrt p
    ptm <- proc.time() 
    pca_est <- spectral_est(data$Y, s_Y, k_sqrt_p)
    pca_time <- proc.time() - ptm
    pca_k_sqrt_p <- rbind(pca_k_sqrt_p, c(compute_metrics(pca_est, idx_cvg=idx_cvg, idx_fr=idx_fr), pca_time[3], k_sqrt_p))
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
      flash_k_def <- rbind(flash_k_def, c(rep(NA_real_, 10), flash_time[3], NA_real_))
    } else {
      flash_k_def <- rbind(flash_k_def, c(compute_metrics_flash(flash_fit, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr),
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
    ebcd_true_k <- rbind(ebcd_true_k, run_ebcd(k))
    ebcd_k_jic <- rbind(ebcd_k_jic, run_ebcd(k_jic))
    ebcd_k_jic_over <- rbind(ebcd_k_jic_over, run_ebcd(k_jic + 10))
    ebcd_k_sqrt_p <- rbind(ebcd_k_sqrt_p, run_ebcd(k_sqrt_p))
    gc()
  }

  if(test_glt){
    # Hmax = k, k_jic, k_jic + 10, sqrt(p); MCMC length as in the authors' simulations (10,000 iterations, 6,000 burn-in).
    # Returns the result row; failed fits (e.g. summary() stops when no draw
    # passes the admissibility filter) give NA metrics.
    # k column: posterior mean number of factors.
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
    glt_true_k <- rbind(glt_true_k, run_glt(k))
    # k_hat jic
    glt_k_jic <- rbind(glt_k_jic, run_glt(k_jic))
    # k_hat jic + 10
    glt_k_jic_over <- rbind(glt_k_jic_over, run_glt(k_jic + 10))
    # k sqrt p
    glt_k_sqrt_p <- rbind(glt_k_sqrt_p, run_glt(k_sqrt_p))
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
      unalce_k_def <- rbind(unalce_k_def, c(rep(NA_real_, 10), unalce_time[3], NA_real_))
    } else {
      print(unalce_fit_res$grid)
      unalce_k_def <- rbind(unalce_k_def, c(compute_metrics_unalce(unalce_fit_res, idx_fr=idx_fr),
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
    mgsp_k_def <- rbind(mgsp_k_def, c(res_msgp, msgp_time[3], mean(out_msgp$numFacts)))
    rm(out_msgp); gc()
  }

  if(test_poet){
    # C = 0.5 (paper), K as for the other methods; out-of-memory fits give NA metrics
    # true k
    ptm <- proc.time()
    poet_fit <- poet_est(data$Y, k)
    poet_time <- proc.time() - ptm
    poet_true_k <- rbind(poet_true_k, c(compute_metrics_poet(poet_fit, idx_fr=idx_fr), poet_time[3], k))
    rm(poet_fit); gc()
    # k_hat jic
    ptm <- proc.time()
    poet_fit <- poet_est(data$Y, k_jic)
    poet_time <- proc.time() - ptm
    poet_k_jic <- rbind(poet_k_jic, c(compute_metrics_poet(poet_fit, idx_fr=idx_fr), poet_time[3], k_jic))
    rm(poet_fit); gc()
    # k_hat jic + 10
    ptm <- proc.time()
    poet_fit <- poet_est(data$Y, k_jic + 10)
    poet_time <- proc.time() - ptm
    poet_k_jic_over <- rbind(poet_k_jic_over, c(compute_metrics_poet(poet_fit, idx_fr=idx_fr), poet_time[3], k_jic + 10))
    rm(poet_fit); gc()
    # k sqrt p
    ptm <- proc.time()
    poet_fit <- poet_est(data$Y, k_sqrt_p)
    poet_time <- proc.time() - ptm
    poet_k_sqrt_p <- rbind(poet_k_sqrt_p, c(compute_metrics_poet(poet_fit, idx_fr=idx_fr), poet_time[3], k_sqrt_p))
    rm(poet_fit); gc()
  }
}




names <- c('L_fr', 'L_fr_sub',  'C_fr', 'C_fr_sub', 'X_fr', 'X_fr_sub', 'ci_cov', 'ci_len', 'cr_cov', 'cr_len', 'time', 'k')


names(bc_true_k) <- names
names(bc_k_jic)<- names
names(bc_k_jic_over)<- names

names(eb_true_k) <- names
names(eb_k_jic)<- names
names(eb_k_jic_over)<- names

names(rotate_true_k) <- names
names(rotate_k_jic)<- names
names(rotate_k_jic_over)<- names

names(pca_true_k) <- names
names(pca_k_jic)<- names
names(pca_k_jic_over)<- names

names(bc_k_sqrt_p)<- names
names(eb_k_sqrt_p)<- names
names(rotate_k_sqrt_p)<- names
names(pca_k_sqrt_p)<- names

names(mgsp_k_def) <- names

names(glt_true_k) <- names
names(glt_k_jic) <- names
names(glt_k_jic_over) <- names
names(glt_k_sqrt_p) <- names

names(unalce_k_def) <- names

names(flash_k_def) <- names

names(ebcd_true_k) <- names
names(ebcd_k_jic) <- names
names(ebcd_k_jic_over) <- names
names(ebcd_k_sqrt_p) <- names

names(poet_true_k) <- names
names(poet_k_jic) <- names
names(poet_k_jic_over) <- names
names(poet_k_sqrt_p) <- names

names(fable_k_hat) <- names



dir.create(file.path("simulations", scenario), recursive = TRUE, showWarnings = FALSE)

write.csv(bc_true_k, file.path("simulations", scenario, "bc_true_k.csv"))
write.csv(bc_k_jic, file.path("simulations", scenario, "bc_k_jic.csv"))
write.csv(bc_k_jic_over, file.path("simulations", scenario, "bc_k_jic_over.csv"))

write.csv(eb_true_k, file.path("simulations", scenario, "eb_true_k.csv"))
write.csv(eb_k_jic, file.path("simulations", scenario, "eb_k_jic.csv"))
write.csv(eb_k_jic_over, file.path("simulations", scenario, "eb_k_jic_over.csv"))

write.csv(rotate_true_k, file.path("simulations", scenario, "rotate_true_k.csv"))
write.csv(rotate_k_jic, file.path("simulations", scenario, "rotate_k_jic.csv"))
write.csv(rotate_k_jic_over, file.path("simulations", scenario, "rotate_k_jic_over.csv"))

write.csv(pca_true_k, file.path("simulations", scenario, "pca_true_k.csv"))
write.csv(pca_k_jic, file.path("simulations", scenario, "pca_k_jic.csv"))
write.csv(pca_k_jic_over, file.path("simulations", scenario, "pca_k_jic_over.csv"))

write.csv(bc_k_sqrt_p, file.path("simulations", scenario, "bc_k_sqrt_p.csv"))
write.csv(eb_k_sqrt_p, file.path("simulations", scenario, "eb_k_sqrt_p.csv"))
write.csv(rotate_k_sqrt_p, file.path("simulations", scenario, "rotate_k_sqrt_p.csv"))
write.csv(pca_k_sqrt_p, file.path("simulations", scenario, "pca_k_sqrt_p.csv"))

write.csv(fable_k_hat, file.path("simulations", scenario, "fable_k_hat.csv"))

write.csv(mgsp_k_def, file.path("simulations", scenario, "mgsp_k_def.csv"))

write.csv(glt_true_k, file.path("simulations", scenario, "glt_true_k.csv"))
write.csv(glt_k_jic, file.path("simulations", scenario, "glt_k_jic.csv"))
write.csv(glt_k_jic_over, file.path("simulations", scenario, "glt_k_jic_over.csv"))
write.csv(glt_k_sqrt_p, file.path("simulations", scenario, "glt_k_sqrt_p.csv"))

write.csv(unalce_k_def, file.path("simulations", scenario, "unalce_k_def.csv"))

write.csv(flash_k_def, file.path("simulations", scenario, "flash_k_def.csv"))

write.csv(ebcd_true_k, file.path("simulations", scenario, "ebcd_true_k.csv"))
write.csv(ebcd_k_jic, file.path("simulations", scenario, "ebcd_k_jic.csv"))
write.csv(ebcd_k_jic_over, file.path("simulations", scenario, "ebcd_k_jic_over.csv"))
write.csv(ebcd_k_sqrt_p, file.path("simulations", scenario, "ebcd_k_sqrt_p.csv"))

write.csv(poet_true_k, file.path("simulations", scenario, "poet_true_k.csv"))
write.csv(poet_k_jic, file.path("simulations", scenario, "poet_k_jic.csv"))
write.csv(poet_k_jic_over, file.path("simulations", scenario, "poet_k_jic_over.csv"))
write.csv(poet_k_sqrt_p, file.path("simulations", scenario, "poet_k_sqrt_p.csv"))



# plot mse
sc_dir <- file.path("simulations", scenario)
label_keep <- c(
  "EB (k)", "EB (JIC)", "EB (JIC+10)", "EB (sqrt(p))",
  "BC (k)", "BC (JIC)",  "BC (JIC+10)", "BC (sqrt(p))",
  "PCA (k)","PCA (JIC)", "PCA (JIC+10)", "PCA (sqrt(p))",
  "ROTATE (k)","ROTATE (JIC)", "ROTATE (JIC+10)", "ROTATE (sqrt(p))",
  "POET (k)","POET (JIC)", "POET (JIC+10)", "POET (sqrt(p))",
  "GLT (k)","GLT (JIC)", "GLT (JIC+10)", "GLT (sqrt(p))",
  "EBCD (k)","EBCD (JIC)", "EBCD (JIC+10)", "EBCD (sqrt(p))",
  "UNALCE", "FLASH", "FABLE", "MGSP"
)


csv_files <- list.files(sc_dir, pattern = "\\.csv$", full.names = TRUE)
plot_dat <- do.call(rbind, lapply(csv_files, read_one_res))
plot_dat <- subset(plot_dat, label %in% label_keep)
unique(plot_dat$Method)
plot_dat$Method <- factor(plot_dat$Method, levels = c("EB", "BC", "PCA", "ROTATE", "POET", "UNALCE", "FLASH", "EBCD", "FABLE", "MGSP", "GLT"))
plot_dat$label  <- factor(plot_dat$label, levels = label_keep[label_keep %in% unique(plot_dat$label)])
unique(plot_dat$Method)

p1 <- ggplot(plot_dat, aes(x = label, y = value, fill = Method)) +
  geom_boxplot(outlier.size = 1.2, linewidth = 1.1) +
  theme_bw(base_size = 26) +
  labs(x = "Method", y = "Loss") +
  scale_x_discrete(labels = c(
    "BC (k)" = "BC (k)",
    "BC (JIC)" = "BC (JIC)",
    "BC (JIC+10)" = "BC (JIC+10)",
    "BC (sqrt(p))" = expression(BC~"("~sqrt(p)~")"),
    
    "EB (k)" = "EB (k)",
    "EB (JIC)" = "EB (JIC)",
    "EB (JIC+10)" = "EB (JIC+10)",
    "EB (sqrt(p))" = expression(EB~"("~sqrt(p)~")"),
    
    "ROTATE (k)" = "ROTATE (k)",
    "ROTATE (JIC)" = "ROTATE (JIC)",
    "ROTATE (JIC+10)" = "ROTATE (JIC+10)",
    "ROTATE (sqrt(p))" = expression(ROTATE~"("~sqrt(p)~")"),
    
    "PCA (k)" = "PCA (k)",
    "PCA (JIC)" = "PCA (JIC)",
    "PCA (JIC+10)" = "PCA (JIC+10)",
    "PCA (sqrt(p))" = expression(PCA~"("~sqrt(p)~")"),

    "POET (k)" = "POET (k)",
    "POET (JIC)" = "POET (JIC)",
    "POET (JIC+10)" = "POET (JIC+10)",
    "POET (sqrt(p))" = expression(POET~"("~sqrt(p)~")"),

    "GLT (k)" = "GLT (k)",
    "GLT (JIC)" = "GLT (JIC)",
    "GLT (JIC+10)" = "GLT (JIC+10)",
    "GLT (sqrt(p))" = expression(GLT~"("~sqrt(p)~")"),

    "EBCD (k)" = "EBCD (k)",
    "EBCD (JIC)" = "EBCD (JIC)",
    "EBCD (JIC+10)" = "EBCD (JIC+10)",
    "EBCD (sqrt(p))" = expression(EBCD~"("~sqrt(p)~")"),

    "UNALCE" = "UNALCE",
    "FLASH" = "FLASH",
    "FABLE" = "FABLE",
    "MGSP"  = "MGSP"
  )) +
  theme(
    axis.title.x = element_text(size = 34, margin = margin(t = 18)),
    axis.title.y = element_text(size = 34, margin = margin(r = 18)),
    axis.text.x  = element_text(size = 27, angle = 45, hjust = 1, vjust = 1),
    axis.text.y  = element_text(size = 27),
    legend.title = element_text(size = 30),
    legend.text  = element_text(size = 27),
    legend.key.size = unit(1.2, "cm"),
    strip.text = element_text(size = 30),
    plot.margin = margin(15, 20, 15, 20)
  )

p1

ggsave(
  file.path("simulations/fig/", paste0("scenario_", scenario, "_c.png")),
  plot = p1,
  width = 16,
  height = 8,
  dpi = 300
)


# coverage
print(scenario)
fable_k_hat <- read.csv(file.path("simulations", scenario, "fable_k_hat.csv"))
eb_k_sqrt_p <- read.csv(file.path("simulations", scenario, "eb_k_sqrt_p.csv"))
#mgsp_k_def <- read.csv(file.path("simulations", scenario, "mgsp_k_def.csv"))

print('fable')
print(colMeans(fable_k_hat[, c("ci_cov", "ci_len", "cr_cov", "cr_len")], na.rm = TRUE))
print('eb')
print(colMeans(eb_k_sqrt_p[, c("ci_cov", "ci_len", "cr_cov", "cr_len")], na.rm = TRUE))
print('eb')
print(colMeans(mgsp_k_def[, c("ci_cov", "ci_len", "cr_cov", "cr_len")], na.rm = TRUE))
for(glt_res in c("glt_true_k", "glt_k_jic", "glt_k_jic_over", "glt_k_sqrt_p")){
  print(glt_res)
  print(colMeans(read.csv(file.path("simulations", scenario, paste0(glt_res, ".csv")))[, c("ci_cov", "ci_len", "cr_cov", "cr_len")], na.rm = TRUE))
}

