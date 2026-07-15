source('simulations/helpers_simulations.R')

n_sim <- 50
scenario <- 1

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
adapt_to_outcome <- F; sparse <- F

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

test_barigozzi_cho <- T; test_eigenbayes <- T; test_fable <- T; test_pca <- T;
test_rotate <- T; test_mgsp <- T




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
  
  if(test_mgsp){
    ptm <- proc.time() 
    out_msgp = linearMGSP(X = data$Y, nrun = 10000, burn = 2000, output=c('covMean', 'covSamples', 'numFactors'), verbose=T)
    msgp_time <- proc.time() - ptm
    res_msgp<-compute_metrics_mgsp(out_msgp,compute_coverage_=TRUE,idx_cvg=idx_cvg,idx_fr=idx_fr)
    mgsp_k_def <- rbind(mgsp_k_def, res_msgp)
  }
  
}




names <- c('L_fr', 'L_fr_sub',  'C_fr', 'C_fr_sub', 'X_fr', 'X_fr_sub', 'ci_cov', 'ci_len', 'cr_cov', 'cr_len', 'time', 'k')


names(bc_true_k) <- names
names(bc_k_bn)<- names
names(bc_k_ah)<- names
names(bc_k_jic)<- names
names(bc_k_jic_over)<- names
names(bc_k_over) <- names

names(eb_true_k) <- names
names(eb_k_bn) <- names
names(eb_k_ah) <- names
names(eb_k_jic)<- names
names(eb_k_jic_over)<- names
names(eb_k_over)<- names

names(rotate_true_k) <- names
names(rotate_k_bn) <- names
names(rotate_k_ah) <- names
names(rotate_k_jic)<- names
names(rotate_k_jic_over)<- names
names(rotate_k_over) <- names

names(pca_true_k) <- names
names(pca_k_bn) <- names
names(pca_k_ah) <- names
names(pca_k_jic)<- names
names(pca_k_jic_over)<- names
names(pca_k_over) <- names

names(bc_k_sqrt_p)<- names
names(eb_k_sqrt_p)<- names
names(rotate_k_sqrt_p)<- names
names(pca_k_sqrt_p)<- names

names(mgsp_k_def) <- names

names(fable_k_hat) <- names
names(fable_true_k) <- names
names(fable_k_jic_over) <- names
names(fable_k_sqrt_p) <- names



dir.create(file.path("simulations", scenario), recursive = TRUE, showWarnings = FALSE)

write.csv(bc_true_k, file.path("simulations", scenario, "bc_true_k.csv"))
write.csv(bc_k_jic, file.path("simulations", scenario, "bc_k_jic.csv"))
write.csv(bc_k_jic_over, file.path("simulations", scenario, "bc_k_jic_over.csv"))
write.csv(bc_k_over, file.path("simulations", scenario, "bc_k_over.csv"))

write.csv(eb_true_k, file.path("simulations", scenario, "eb_true_k.csv"))
write.csv(eb_k_jic, file.path("simulations", scenario, "eb_k_jic.csv"))
write.csv(eb_k_jic_over, file.path("simulations", scenario, "eb_k_jic_over.csv"))
write.csv(eb_k_over, file.path("simulations", scenario, "eb_k_over.csv"))

write.csv(rotate_true_k, file.path("simulations", scenario, "rotate_true_k.csv"))
write.csv(rotate_k_jic, file.path("simulations", scenario, "rotate_k_jic.csv"))
write.csv(rotate_k_jic_over, file.path("simulations", scenario, "rotate_k_jic_over.csv"))
write.csv(rotate_k_over, file.path("simulations", scenario, "rotate_k_over.csv"))

write.csv(pca_true_k, file.path("simulations", scenario, "pca_true_k.csv"))
write.csv(pca_k_jic, file.path("simulations", scenario, "pca_k_jic.csv"))
write.csv(pca_k_jic_over, file.path("simulations", scenario, "pca_k_jic_over.csv"))
write.csv(pca_k_over, file.path("simulations", scenario, "pca_k_over.csv"))

write.csv(bc_k_sqrt_p, file.path("simulations", scenario, "bc_k_sqrt_p.csv"))
write.csv(eb_k_sqrt_p, file.path("simulations", scenario, "eb_k_sqrt_p.csv"))
write.csv(rotate_k_sqrt_p, file.path("simulations", scenario, "rotate_k_sqrt_p.csv"))
write.csv(pca_k_sqrt_p, file.path("simulations", scenario, "pca_k_sqrt_p.csv"))

write.csv(fable_k_hat, file.path("simulations", scenario, "fable_k_hat.csv"))



# plot mse
sc_dir <- file.path("simulations", scenario)
label_keep <- c(
  "EB (k)", "EB (JIC)", "EB (JIC+10)", "EB (sqrt(p))",
  "BC (k)", "BC (JIC)",  "BC (JIC+10)", "BC (sqrt(p))",
  "PCA (k)","PCA (JIC)", "PCA (JIC+10)", "PCA (sqrt(p))",
  "ROTATE (k)","ROTATE (JIC)", "ROTATE (JIC+10)", "ROTATE (sqrt(p))",
  "FABLE", "MGSP"
)


csv_files <- list.files(sc_dir, pattern = "\\.csv$", full.names = TRUE)
plot_dat <- do.call(rbind, lapply(csv_files, read_one_res))
plot_dat <- subset(plot_dat, label %in% label_keep)
unique(plot_dat$Method)
plot_dat$Method <- factor(plot_dat$Method, levels = c("EB", "BC", "PCA", "ROTATE", "FABLE", "MGSP"))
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

