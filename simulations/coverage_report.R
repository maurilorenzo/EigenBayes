library(ggplot2)

# Coverage of the 95% intervals for the covariance entries, all simulation settings:
# EB (posterior and CLT intervals) with K = k, JIC + 10, sqrt(p); FABLE; FLASH; MGSP (3,000 / 1,000).
# Plots: simulations/fig/coverage_<config>.png (coverage) and coverage_length_<config>.png (length).
# Report for another LLM: simulations/coverage_report/coverage_report.md, with
# coverage_summary.csv (one row per setting, scenario, method) and coverage_per_seed.csv.

sim_folder <- function(s, adapt = FALSE, sparse = FALSE, serial = "none", resid = "diag"){
  if(resid == "block") return(40 + s + 4 * adapt + 8 * sparse)
  if(serial == "none") return(s + 4 * adapt + 8 * sparse)
  s + switch(serial,
             factors = if(adapt) 24 else if(sparse) 28 else 16,
             errors  = if(adapt) 32 else if(sparse) 36 else 20)
}
config_name <- function(adapt, sparse, serial, resid = "diag"){
  paste0("adapt", if(adapt) "T" else "F", "_sparse", if(sparse) "T" else "F",
         "_serialcor", c(none = "NO", errors = "Errors", factors = "Factors")[[serial]],
         if(resid == "block") "_residcorBlock" else "")
}
config_desc <- function(adapt, sparse, serial, resid){
  loadings <- if(adapt) "heterogeneous loadings (rows in thirds scaled by sqrt(3), 1, 1/sqrt(3))" else
    if(sparse) "sparse loadings (dense loadings with a random third of the rows set to zero)" else
      "dense loadings"
  dep <- if(serial == "factors") "AR(1) factors across rows (a = 0.5), independent errors" else
    if(serial == "errors") "AR(1) errors across rows (b = 0.5), independent factors" else
      if(resid == "block") "independent rows, cross-sectionally correlated errors (blocks of 5 consecutive variables, correlation 0.4^|j-l| within a block)" else
        "independent rows, independent errors"
  paste0(loadings, "; ", dep)
}

configs <- rbind(
  data.frame(adapt = c(FALSE, TRUE, FALSE, TRUE), sparse = c(FALSE, FALSE, TRUE, TRUE), serial = "none", resid = "diag"),
  data.frame(adapt = c(FALSE, TRUE, FALSE), sparse = c(FALSE, FALSE, TRUE), serial = "factors", resid = "diag"),
  data.frame(adapt = c(FALSE, TRUE, FALSE), sparse = c(FALSE, FALSE, TRUE), serial = "errors", resid = "diag"),
  data.frame(adapt = c(FALSE, TRUE, FALSE), sparse = c(FALSE, FALSE, TRUE), serial = "none", resid = "block")
)
settings <- c("(a) n = 500, p = 1000", "(b) n = 1000, p = 1000", "(c) n = 500, p = 5000", "(d) n = 1000, p = 5000")

# result file, coverage / length columns, label
rows <- list()
eb_k <- c(true_k = "k", k_jic_over = "JIC+10", k_sqrt_p = "sqrt(p)")
for(vk in names(eb_k)){
  v <- eb_k[[vk]]; res_name <- paste0("eb_", vk)
  rows[[length(rows) + 1]] <- list(res_name, c("cr_cov", "cr_len"), paste0("EB posterior (", v, ")"))
  rows[[length(rows) + 1]] <- list(res_name, c("ci_cov", "ci_len"), paste0("EB CLT (", v, ")"))
}
rows[[length(rows) + 1]] <- list("fable_k_hat", c("cr_cov", "cr_len"), "FABLE")
rows[[length(rows) + 1]] <- list("flash_k_def", c("cr_cov", "cr_len"), "FLASH")
rows[[length(rows) + 1]] <- list("mgsp3000_k_def", c("cr_cov", "cr_len"), "MGSP")
method_levels <- sapply(rows, `[[`, 3)
method_group <- function(m) ifelse(grepl("^EB posterior", m), "EB posterior", ifelse(grepl("^EB CLT", m), "EB CLT", m))

# ---- per-seed results ----
per_seed <- list()
for(ci in seq_len(nrow(configs))){
  cf <- configs[ci, ]
  name <- config_name(cf$adapt, cf$sparse, cf$serial, cf$resid)
  for(s in 1:4){
    folder <- sim_folder(s, cf$adapt, cf$sparse, cf$serial, cf$resid)
    for(r in rows){
      files <- list.files(file.path("simulations", folder, "seeds"),
                          pattern = paste0("^", r[[1]], "_seed[0-9]+[.]csv$"), full.names = TRUE)
      for(f in files){
        x <- read.csv(f)
        if(is.na(x[[r[[2]][1]]])) next
        per_seed[[length(per_seed) + 1]] <- data.frame(
          config = name, folder = folder, scenario = settings[s], method = r[[3]],
          seed = as.integer(sub("^.*_seed([0-9]+)[.]csv$", "\\1", f)),
          coverage = x[[r[[2]][1]]], length = x[[r[[2]][2]]])
      }
    }
  }
}
if(length(per_seed) == 0) stop("no coverage results found")
per_seed <- do.call(rbind, per_seed)
per_seed <- per_seed[order(per_seed$folder, match(per_seed$method, method_levels), per_seed$seed), ]

# ---- summary ----
key <- unique(per_seed[, c("config", "folder", "scenario", "method")])
summ <- do.call(rbind, lapply(seq_len(nrow(key)), function(i){
  d <- per_seed[per_seed$folder == key$folder[i] & per_seed$method == key$method[i], ]
  data.frame(key[i, ], n_seeds = nrow(d),
             coverage_mean = mean(d$coverage), coverage_sd = if(nrow(d) > 1) sd(d$coverage) else NA,
             coverage_min = min(d$coverage), coverage_max = max(d$coverage),
             length_mean = mean(d$length), length_sd = if(nrow(d) > 1) sd(d$length) else NA)
}))
rownames(summ) <- NULL

# ---- plots ----
dir.create("simulations/fig", recursive = TRUE, showWarnings = FALSE)
fig_files <- character(0)
for(name in unique(per_seed$config)){
  d <- per_seed[per_seed$config == name, ]
  d$method <- factor(d$method, levels = method_levels[method_levels %in% d$method])
  d$group <- factor(method_group(as.character(d$method)), levels = c("EB posterior", "EB CLT", "FABLE", "FLASH", "MGSP"))
  d$scenario <- factor(d$scenario, levels = settings)
  base <- function(y, ylab) ggplot(d, aes(x = method, y = .data[[y]], fill = group)) +
    geom_boxplot(outlier.size = 1) +
    facet_wrap(~ scenario, ncol = 2, scales = "free_y") +
    labs(x = "Method", y = ylab, fill = "Method", title = name) +
    theme_bw(base_size = 16) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  p_cov <- base("coverage", "Coverage of 95% intervals") + geom_hline(yintercept = 0.95, linetype = "dashed")
  p_len <- base("length", "Average interval length")
  f_cov <- file.path("simulations/fig", paste0("coverage_", name, ".png"))
  f_len <- file.path("simulations/fig", paste0("coverage_length_", name, ".png"))
  print(p_cov); ggsave(f_cov, p_cov, width = 14, height = 10, dpi = 200)
  print(p_len); ggsave(f_len, p_len, width = 14, height = 10, dpi = 200)
  fig_files <- c(fig_files, f_cov, f_len)
  cat("saved", f_cov, "and", f_len, "\n")
}

# ---- report ----
out_dir <- "simulations/coverage_report"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(per_seed, file.path(out_dir, "coverage_per_seed.csv"), row.names = FALSE)
write.csv(summ, file.path(out_dir, "coverage_summary.csv"), row.names = FALSE)

fmt <- function(x, d = 3) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d))
md <- c(
  "# EigenBayes simulations: coverage of 95% intervals for covariance entries",
  "",
  paste0("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"), " from simulations/<folder>/seeds/*.csv. ",
         "Settings still running use only the seeds finished so far (see `seeds`)."),
  "",
  "## Data-generating process",
  "",
  "- Factor model y_i = Lambda f_i + e_i with k = 10 factors, f_i ~ N(0, I_k), residual variances sigma_j^2 ~ Unif(1, 5).",
  "- Dense loadings: Lambda = Z diag(0.15, ..., 0.25), Z with iid N(0, 1) entries (column scales equally spaced from 0.15 to 0.25).",
  "- Four (n, p) scenarios: (a) n = 500, p = 1000; (b) n = 1000, p = 1000; (c) n = 500, p = 5000; (d) n = 1000, p = 5000.",
  "- 50 replications (seeds) per setting and scenario. In the serial and block settings, loadings and residual variances are the same as in the corresponding independent setting with the same seed; only factors and errors are redrawn.",
  "- Serial settings: AR(1) factors or AR(1) errors across rows, standardized so that every row has the same covariance as in the independent setting.",
  "- Block setting: errors N_p(0, Sigma_e), Sigma_e = D R D with D = diag(sigma_j) and R block diagonal over consecutive blocks of 5 variables, R_jl = 0.4^|j-l| within a block; the true covariance is Lambda Lambda' + Sigma_e. All methods below assume diagonal residual covariance, so they are misspecified here.",
  "",
  "## What is measured",
  "",
  "- Target: entries of the true covariance Theta_0 = Lambda Lambda' + Sigma (Sigma diagonal, or Sigma_e in the block setting).",
  "- In each replication, 100 variables are drawn at random; the 5,050 entries of the upper triangle (with diagonal) of the 100 x 100 submatrix of Theta_0 are scored.",
  "- coverage: fraction of those entries whose 95% interval contains the true value (one number per replication). Nominal value 0.95.",
  "- length: average width of those intervals (one number per replication). Shorter is better only at comparable coverage.",
  "- In the block setting, on average only about 20 (p = 1000) or 4 (p = 5000) of the 5,050 scored entries are within-block residual covariances, so the coverage mostly reflects the other entries.",
  "",
  "## Methods and intervals",
  "",
  "- EB posterior (K): EigenBayes with K factors, approximate (Bernstein-von Mises) posterior credible intervals, centered at the EigenBayes point estimate.",
  "- EB CLT (K): EigenBayes with K factors, frequentist CLT-based confidence intervals, same center.",
  "- K = k (true number of factors, 10), JIC+10 (rank selected by the JIC criterion of FABLE, plus 10: overfitted), sqrt(p) (floor(sqrt(p)) = 31 for p = 1000, 70 for p = 5000: heavily overfitted).",
  "- FABLE: 95% credible intervals from 1,000 draws of FABLE's coverage-corrected posterior (variance inflation from the package's correction), computed by the package's post-processing; rank selected by FABLE.",
  "- FLASH: equal-tailed 95% intervals from draws of flashier's posterior sampler (number of factors selected by flashier).",
  "- MGSP: multiplicative gamma process shrinkage prior, MCMC with 3,000 iterations of which 1,000 burn-in, equal-tailed 95% posterior intervals.",
  "",
  "## Results",
  "",
  "Each table: rows are methods, columns are scenarios; `cov` = mean coverage across replications (sd in parentheses), `len` = mean interval length, `seeds` = number of replications used.",
  "Per-seed values: coverage_per_seed.csv; one row per setting, scenario and method: coverage_summary.csv (also min and max coverage).",
  ""
)
for(name in unique(summ$config)){
  cf <- configs[sapply(seq_len(nrow(configs)), function(i)
    config_name(configs$adapt[i], configs$sparse[i], configs$serial[i], configs$resid[i])) == name, ]
  d <- summ[summ$config == name, ]
  sc <- settings[settings %in% d$scenario]
  md <- c(md, paste0("### ", name), "",
          paste0("Setting: ", config_desc(cf$adapt, cf$sparse, cf$serial, cf$resid),
                 ". Folders ", paste(unique(d$folder), collapse = ", "), "."), "")
  header <- paste0("| Method | ", paste(paste0(sc, " cov | len | seeds"), collapse = " | "), " |")
  sep <- paste0("|---|", paste(rep("---:|---:|---:", length(sc)), collapse = "|"), "|")
  md <- c(md, header, sep)
  for(m in method_levels[method_levels %in% d$method]){
    cells <- sapply(sc, function(s){
      x <- d[d$method == m & d$scenario == s, ]
      if(nrow(x) == 0) return("- | - | 0")
      paste0(fmt(x$coverage_mean), " (", fmt(x$coverage_sd), ") | ", fmt(x$length_mean), " | ", x$n_seeds)
    })
    md <- c(md, paste0("| ", m, " | ", paste(cells, collapse = " | "), " |"))
  }
  md <- c(md, "")
}
md <- c(md, "## Figures", "", paste0("- ", fig_files), "")
writeLines(md, file.path(out_dir, "coverage_report.md"))
cat("\nreport:", file.path(out_dir, "coverage_report.md"), "\n")
cat("tables:", file.path(out_dir, "coverage_summary.csv"), "and", file.path(out_dir, "coverage_per_seed.csv"), "\n")
