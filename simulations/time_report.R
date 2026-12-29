library(ggplot2)

# Fitting time, all simulation settings: EB with K = k, JIC + 10, sqrt(p); FABLE; FLASH; MGSP (3,000 / 1,000).
# Plots: simulations/fig/time_<config>.png (per-seed time, log scale).
# Report for another LLM: simulations/time_report/time_report.md, with
# time_summary.csv (one row per setting, scenario, method) and time_per_seed.csv.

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

# result file, label
rows <- list(c("eb_true_k", "EB (k)"), c("eb_k_jic_over", "EB (JIC+10)"), c("eb_k_sqrt_p", "EB (sqrt(p))"),
             c("fable_k_hat", "FABLE"), c("flash_k_def", "FLASH"), c("mgsp3000_k_def", "MGSP"))
method_levels <- sapply(rows, `[[`, 2)
method_group <- function(m) ifelse(grepl("^EB", m), "EB", m)

# ---- per-seed results (time in seconds) ----
per_seed <- list()
for(ci in seq_len(nrow(configs))){
  cf <- configs[ci, ]
  name <- config_name(cf$adapt, cf$sparse, cf$serial, cf$resid)
  for(s in 1:4){
    folder <- sim_folder(s, cf$adapt, cf$sparse, cf$serial, cf$resid)
    for(r in rows){
      files <- list.files(file.path("simulations", folder, "seeds"),
                          pattern = paste0("^", r[1], "_seed[0-9]+[.]csv$"), full.names = TRUE)
      for(f in files){
        x <- read.csv(f)
        if(is.na(x$time)) next
        per_seed[[length(per_seed) + 1]] <- data.frame(
          config = name, folder = folder, scenario = settings[s], method = r[2],
          seed = as.integer(sub("^.*_seed([0-9]+)[.]csv$", "\\1", f)),
          time_sec = x$time, k = x$k)
      }
    }
  }
}
if(length(per_seed) == 0) stop("no time results found")
per_seed <- do.call(rbind, per_seed)
per_seed <- per_seed[order(per_seed$folder, match(per_seed$method, method_levels), per_seed$seed), ]

# ---- summary ----
key <- unique(per_seed[, c("config", "folder", "scenario", "method")])
summ <- do.call(rbind, lapply(seq_len(nrow(key)), function(i){
  d <- per_seed[per_seed$folder == key$folder[i] & per_seed$method == key$method[i], ]
  data.frame(key[i, ], n_seeds = nrow(d),
             time_sec_mean = mean(d$time_sec), time_sec_sd = if(nrow(d) > 1) sd(d$time_sec) else NA,
             time_sec_median = median(d$time_sec), time_sec_min = min(d$time_sec), time_sec_max = max(d$time_sec),
             k_mean = mean(d$k))
}))
rownames(summ) <- NULL

# ---- plots ----
dir.create("simulations/fig", recursive = TRUE, showWarnings = FALSE)
fig_files <- character(0)
for(name in unique(per_seed$config)){
  d <- per_seed[per_seed$config == name, ]
  d$method <- factor(d$method, levels = method_levels[method_levels %in% d$method])
  d$group <- factor(method_group(as.character(d$method)), levels = c("EB", "FABLE", "FLASH", "MGSP"))
  d$scenario <- factor(d$scenario, levels = settings)
  p_time <- ggplot(d, aes(x = method, y = time_sec, fill = group)) +
    geom_boxplot(outlier.size = 1) +
    facet_wrap(~ scenario, ncol = 2) +
    scale_y_log10() +
    labs(x = "Method", y = "Fitting time (seconds, log scale)", fill = "Method", title = name) +
    theme_bw(base_size = 16) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  f_time <- file.path("simulations/fig", paste0("time_", name, ".png"))
  print(p_time); ggsave(f_time, p_time, width = 14, height = 10, dpi = 200)
  fig_files <- c(fig_files, f_time)
  cat("saved", f_time, "\n")
}

# ---- report ----
out_dir <- "simulations/time_report"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(per_seed, file.path(out_dir, "time_per_seed.csv"), row.names = FALSE)
write.csv(summ, file.path(out_dir, "time_summary.csv"), row.names = FALSE)

fmt <- function(x, d = 1) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d, big.mark = ","))
md <- c(
  "# EigenBayes simulations: fitting time",
  "",
  paste0("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"), " from simulations/<folder>/seeds/*.csv. ",
         "Settings still running use only the seeds finished so far (see `seeds`)."),
  "",
  "## Data-generating process",
  "",
  "- Factor model y_i = Lambda f_i + e_i with k = 10 factors, f_i ~ N(0, I_k), residual variances sigma_j^2 ~ Unif(1, 5).",
  "- Dense loadings: Lambda = Z diag(0.15, ..., 0.25), Z with iid N(0, 1) entries (column scales equally spaced from 0.15 to 0.25).",
  "- Four (n, p) scenarios: (a) n = 500, p = 1000; (b) n = 1000, p = 1000; (c) n = 500, p = 5000; (d) n = 1000, p = 5000.",
  "- 50 replications (seeds) per setting and scenario. Serial settings: AR(1) factors (a = 0.5) or AR(1) errors (b = 0.5) across rows. Block setting: cross-sectionally correlated errors, blocks of 5 consecutive variables, correlation 0.4^|j-l| within a block.",
  "",
  "## What is measured",
  "",
  "- time: elapsed (wall-clock) seconds of one fit, from R's proc.time(), one number per replication.",
  "- Each replication ran as its own Slurm job with 1 CPU on Duke's DCC cluster (partitions dunsonlab, common, scavenger), so jobs ran on different nodes and hardware; part of the spread across replications comes from that.",
  "- What each time includes:",
  "  - EB: the SVD of the data matrix and the EigenBayes point estimate with K = k (true number of factors). The rows EB (JIC+10) and EB (sqrt(p)) record that same time (the SVD is shared and dominates), so the three EB rows are identical. The interval computation for coverage is not included.",
  "  - FABLE: FABLE's point estimate (posterior mean), including its rank selection. The 1,000 posterior draws used for FABLE's intervals are not included.",
  "  - FLASH: the flashier fit (var_type = 2, backfit = TRUE, number of factors selected by flashier). The 4,000 posterior sampler draws used for its intervals are not included.",
  "  - MGSP: the full MCMC, 3,000 iterations of which 1,000 burn-in.",
  "- k: number of factors used by the fit (EB: the K of the row; FABLE: selected rank; FLASH: factors in the fit; MGSP: average number of active factors over the draws). k_mean in the tables is its average across replications.",
  "",
  "## Results",
  "",
  "Each table: rows are methods, columns are scenarios; `mean (sd)` = mean and sd of the time in seconds across replications, `median` in seconds, `seeds` = number of replications used.",
  "Per-seed values: time_per_seed.csv; one row per setting, scenario and method: time_summary.csv (also min, max and k_mean).",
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
  header <- paste0("| Method | ", paste(paste0(sc, " mean (sd) | median | seeds"), collapse = " | "), " |")
  sep <- paste0("|---|", paste(rep("---:|---:|---:", length(sc)), collapse = "|"), "|")
  md <- c(md, header, sep)
  for(m in method_levels[method_levels %in% d$method]){
    cells <- sapply(sc, function(s){
      x <- d[d$method == m & d$scenario == s, ]
      if(nrow(x) == 0) return("- | - | 0")
      paste0(fmt(x$time_sec_mean), " (", fmt(x$time_sec_sd), ") | ", fmt(x$time_sec_median), " | ", x$n_seeds)
    })
    md <- c(md, paste0("| ", m, " | ", paste(cells, collapse = " | "), " |"))
  }
  md <- c(md, "")
}
md <- c(md, "## Figures", "", paste0("- ", fig_files), "")
writeLines(md, file.path(out_dir, "time_report.md"))
cat("\nreport:", file.path(out_dir, "time_report.md"), "\n")
cat("tables:", file.path(out_dir, "time_summary.csv"), "and", file.path(out_dir, "time_per_seed.csv"), "\n")
