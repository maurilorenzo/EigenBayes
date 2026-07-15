source('helpers_simulations.R')

n_sim <- 50
scenario <- 1
high_sparsity <- F
very_high_sparsity <- T

pi_sparsity <- 0.5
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
if(high_sparsity & (!very_high_sparsity)){
  pi_sparsity <- 0.8
  scenario <- scenario + 4
}

if(very_high_sparsity){
  pi_sparsity <- 0.9
  scenario <- scenario + 8
}




subsample_index<- 1:100 

eb_k_jic_over <- data.frame()
eb_k_sqrt_p <- data.frame()

rotate_k_jic_over <- data.frame()
rotate_k_sqrt_p <- data.frame()


fable_k_hat <- data.frame()


test_eigenbayes <- T; test_fable <- T;  test_rotate <- T


k_sqrt_p <- floor(sqrt(p))


n_sim <- 50
for(sim in 1:n_sim){
  set.seed(sim)
  print(sim)
  data <- gen_factor_data_supp(
    n=n, p=p, psi_min=1, psi_max=5, r=k, 
    loading_scales=rep(0.25, k),
    pi_sparsity = pi_sparsity, u_lim=0.2
  )
  

  #compute_coverage=T, idx_cvg=idx_cvg, idx_fr=idx_fr
  
  
  Lambda_outer_0 <- tcrossprod(data$Lambda)
  Theta_0 <- Lambda_outer_0 + diag(data$Sigma)
  X <- data$F_mat %*% t(data$Lambda)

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
  
 
  if(test_eigenbayes){
    ptm <- proc.time() 
    s_Y <- svd(data$Y)
    # k_hat jic + 10
    #ptm <- proc.time() 
    eb_est <- eigenbayes_point_est(data$Y, s_Y, k_jic+10)
    eb_time <- proc.time() - ptm
    eb_k_jic_over <- rbind(eb_k_jic_over, c(compute_metrics(eb_est, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr),
                                            eb_time[3], k_jic +10))
    rm(eb_est)
    # k sqrt p
    #ptm <- proc.time() 
    eb_est <- eigenbayes_point_est(data$Y, s_Y, k_sqrt_p)
    #eb_time <- proc.time() - ptm
    eb_k_sqrt_p <- rbind(eb_k_sqrt_p, c(compute_metrics(eb_est, compute_coverage_=T, idx_cvg=idx_cvg, idx_fr=idx_fr),
                                        eb_time[3], k_sqrt_p))
    names(eb_k_sqrt_p)<- names
    
    
  }
  
  
  if(test_rotate){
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
    names(rotate_k_sqrt_p)<- names
    print(colMeans(eb_k_sqrt_p))
    
    print(colMeans(rotate_k_sqrt_p))
    
     }
}






names <- c('L_fr', 'L_fr_sub',  'C_fr', 'C_fr_sub', 'X_fr', 'X_fr_sub', 'ci_cov', 'ci_len', 'cr_cov', 'cr_len', 'time', 'k')

names(eb_k_jic_over)<- names
names(eb_k_sqrt_p)<- names

names(rotate_k_jic_over)<- names
names(rotate_k_sqrt_p)<- names

names(fable_k_hat) <- names

scenario

colMeans(eb_k_jic_over)
colMeans(rotate_k_jic_over)

colMeans(eb_k_sqrt_p)
colMeans(rotate_k_sqrt_p)

colMeans(fable_k_hat)


dir.create(file.path("simulations/supp/", scenario), recursive = TRUE, showWarnings = FALSE)

write.csv(eb_k_jic_over, file.path("simulations/supp/", scenario, "eb_k_jic_over.csv"))
write.csv(eb_k_sqrt_p, file.path("simulations/supp/", scenario, "eb_k_sqrt_p.csv"))

write.csv(rotate_k_jic_over, file.path("simulations/supp/", scenario, "rotate_k_jic_over.csv"))
write.csv(rotate_k_sqrt_p, file.path("simulations/supp/", scenario, "rotate_k_sqrt_p.csv"))

write.csv(fable_k_hat, file.path("simulations/supp/", scenario, "fable_k_hat.csv"))







library(ggplot2)

scenario <- 9
sc_dir <- file.path("simulations", scenario)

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
  } else if(grepl("^mgsp_", file)) {
    "MGSP"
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
  
  label <- if(method %in% c("FABLE","MGSP")) method else paste0(method," (",variant_lab,")")  
  data.frame(
    value = vals,
    Method = method,
    label = label
  )
}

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


library(ggplot2)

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
  } else if(grepl("^mgsp_", file)) {
    "MGSP"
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
  
  label <- if(method == "FABLE") "FABLE" else paste0(method, " (", variant_lab, ")")
  
  data.frame(
    value = vals,
    Method = method,
    label = label
  )
}

label_keep <- c(
  "EB (k)", "EB (JIC)", "EB (JIC+10)", "EB (sqrt(p))",
  "BC (k)", "BC (JIC)",  "BC (JIC+10)", "BC (sqrt(p))",
  "PCA (k)","PCA (JIC)", "PCA (JIC+10)", "PCA (sqrt(p))",
  "ROTATE (k)","ROTATE (JIC)", "ROTATE (JIC+10)", "ROTATE (sqrt(p))",
  "FABLE", "MGSP"
)

dir.create("simulations/fig", recursive = TRUE, showWarnings = FALSE)

for(scenario in c(1:12)){
  
  print(scenario)
  
  sc_dir <- file.path("simulations", scenario)
  
  csv_files <- list.files(sc_dir, pattern = "\\.csv$", full.names = TRUE)
  plot_dat <- do.call(rbind, lapply(csv_files, read_one_res))
  
  plot_dat <- subset(plot_dat, label %in% label_keep)
  
  plot_dat$Method <- factor(plot_dat$Method, levels = c("EB", "BC", "PCA", "ROTATE", "FABLE", "MGSP"))
  plot_dat$label  <- factor(plot_dat$label, levels = label_keep[label_keep %in% unique(plot_dat$label)])
  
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
    file.path("simulations/new_fig/", paste0("scenario_", scenario, "_c.png")),
    plot = p1,
    width = 16,
    height = 10,
    dpi = 300
  )
}



scenario <- 3


for(scenario in 1:12){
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
}





rbind(colMeans(fama_results[ , grepl("len", names(fama_results))]),
      rep(colMeans(fable_results[ , grepl("len", names(fable_results))]),2))

colMeans(fama_results)
colMeans(fable_results)


coverage_fama <- fama_results[ , grepl("cov", names(fama_results))]
coverage_fama_clt <- coverage_fama[ , grepl("clt", names(coverage_fama))]
coverage_fama_bvm <- coverage_fama[ , grepl("posterior", names(coverage_fama))]

coverage_fable <- fable_results[ , grepl("cov", names(fable_results))]

coverage_fama_clt[] <- lapply(coverage_fama_clt, as.double)
coverage_fama_bvm[] <- lapply(coverage_fama_bvm, as.double)
coverage_fable[] <- lapply(coverage_fable, as.double)

# intra 
coverage_fama_clt_intra <- coverage_fama_clt[ , grepl("intra", names(coverage_fama_clt))]
coverage_fama_bvm_intra <- coverage_fama_bvm[ , grepl("intra", names(coverage_fama_bvm))]
coverage_fable_intra <- coverage_fable[ , grepl("intra", names(coverage_fable))]

mean(colMeans(coverage_fama_clt_intra));
mean(colMeans(coverage_fama_bvm_intra));
mean(colMeans(coverage_fable_intra));


# inter 
coverage_fama_clt_inter <- coverage_fama_clt[ , grepl("inter", names(coverage_fama_clt))]
coverage_fama_bvm_inter <- coverage_fama_bvm[ , grepl("inter", names(coverage_fama_bvm))]
coverage_fable_inter <- coverage_fable[ , grepl("inter", names(coverage_fable))]

mean(colMeans(coverage_fama_clt_inter));
mean(colMeans(coverage_fama_bvm_inter));
mean(colMeans(coverage_fable_inter))
