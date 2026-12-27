# Boxplots of the simulation results, as in the paper (Figures 2-4): one panel
# per scenario folder, relative Frobenius error by method. The plot code and
# labels are those of simulations.R.
#
# Run from the project root:
#   Rscript simulations/plot_results.R                 # all scenario folders, C_fr
#   Rscript simulations/plot_results.R C_fr 1 2 3 4    # chosen metric and folders
# or, from R: metric <- "C_fr"; scenarios <- 1:12; source("simulations/plot_results.R")
#
# Reads the per-seed results simulations/<folder>/seeds/<name>_seed<s>.csv
# (written by simulation_one_seed.R; uses whatever seeds have finished) and
# saves simulations/fig/scenario_<folder>_c.png (metric C_fr) or
# simulations/fig/scenario_<folder>_<metric>.png (any other metric).
#
# Scenario folders: 1-4 = scenarios 1-4 (n, p) = (500, 1000), (1000, 1000),
# (500, 5000), (1000, 5000); +4 = adapt_to_outcome; +8 = sparse. Serial dependence,
# AR(1) factors (a = 0.5): 17-20 (iid-setting loadings), 25-28 (adapt), 29-32 (sparse);
# AR(1) errors (b = 0.5): 21-24, 33-36 (adapt), 37-40 (sparse).

library(ggplot2)

# Set `metric` and `scenarios` before source() to choose them; otherwise:
if(!exists("metric")) metric <- "C_fr"       # C_fr (covariance), L_fr (Lambda Lambda'), ...
if(!exists("scenarios")) scenarios <- NULL   # NULL = every scenario folder with results

args <- commandArgs(trailingOnly = TRUE)
if(length(args) >= 1) metric <- args[1]
if(length(args) >= 2) scenarios <- args[-1]

if(is.null(scenarios)){
  scenarios <- list.dirs("simulations", recursive = FALSE, full.names = FALSE)
  scenarios <- scenarios[grepl("^[0-9]+$", scenarios)]
  scenarios <- scenarios[dir.exists(file.path("simulations", scenarios, "seeds"))]
  scenarios <- scenarios[order(as.integer(scenarios))]
}
if(length(scenarios) == 0) stop("No results found in simulations/<folder>/seeds")

# method and label of a result name, as read_one_res() in helpers_simulations.R
method_label <- function(res_name){
  method <- if(grepl("^bc_", res_name)) {
    "BC"
  } else if(grepl("^eb_", res_name)) {
    "EB"
  } else if(grepl("^rotate_", res_name)) {
    "ROTATE"
  } else if(grepl("^pca_", res_name)) {
    "PCA"
  } else if(grepl("^fable_", res_name)) {
    "FABLE"
  } else if(grepl("^mgsp3000_", res_name)) {
    "MGSP-3000"
  } else if(grepl("^mgsp_", res_name)) {
    "MGSP"
  } else if(grepl("^glt_", res_name)) {
    "GLT"
  } else if(grepl("^poetdd_", res_name)) {
    "POET-DD"
  } else if(grepl("^poet_", res_name)) {
    "POET"
  } else if(grepl("^unalce_", res_name)) {
    "UNALCE"
  } else if(grepl("^flash_", res_name)) {
    "FLASH"
  } else if(grepl("^ebcd_", res_name)) {
    "EBCD"
  } else {
    NA_character_
  }
  variant <- sub("^[^_]+_", "", res_name)
  variant_lab <- switch(
    variant,
    "true_k"     = "k",
    "k_jic_over" = "JIC+10",
    "k_sqrt_p"   = "sqrt(p)",
    "k_hat"      = "JIC",
    "k_jic"      = "JIC",
    'k_def'      = 'adaptive',
    variant
  )
  label <- if(method %in% c("FABLE","MGSP","MGSP-3000","UNALCE","FLASH")) method else paste0(method," (",variant_lab,")")
  c(method = method, label = label)
}

label_keep <- c(
  "EB (k)", "EB (JIC)", "EB (JIC+10)", "EB (sqrt(p))",
  "BC (k)", "BC (JIC)",  "BC (JIC+10)", "BC (sqrt(p))",
  "PCA (k)","PCA (JIC)", "PCA (JIC+10)", "PCA (sqrt(p))",
  "ROTATE (k)","ROTATE (JIC)", "ROTATE (JIC+10)", "ROTATE (sqrt(p))",
  "POET (k)","POET (JIC)", "POET (JIC+10)", "POET (sqrt(p))",
  "POET-DD (k)","POET-DD (JIC)", "POET-DD (JIC+10)", "POET-DD (sqrt(p))",
  "GLT (k)","GLT (JIC)", "GLT (JIC+10)", "GLT (sqrt(p))",
  "EBCD (k)","EBCD (JIC)", "EBCD (JIC+10)", "EBCD (sqrt(p))",
  "UNALCE", "FLASH", "FABLE", "MGSP", "MGSP-3000"
)

dir.create("simulations/fig", recursive = TRUE, showWarnings = FALSE)

for(scenario in scenarios){
  seed_dir <- file.path("simulations", scenario, "seeds")
  files <- list.files(seed_dir, pattern = "_seed[0-9]+[.]csv$", full.names = TRUE)
  if(length(files) == 0){
    print(paste0('scenario folder ', scenario, ': no results, skipped'))
    next
  }
  plot_dat <- do.call(rbind, lapply(files, function(path){
    res_name <- sub("_seed[0-9]+[.]csv$", "", basename(path))
    ml <- method_label(res_name)
    vals <- read.csv(path, check.names = FALSE)[[metric]]
    vals <- vals[!is.na(vals)]
    if(length(vals) == 0) return(NULL)
    data.frame(value = vals, Method = ml[["method"]], label = ml[["label"]])
  }))
  if(is.null(plot_dat)){
    print(paste0('scenario folder ', scenario, ': no non-missing ', metric, ', skipped'))
    next
  }
  plot_dat <- subset(plot_dat, label %in% label_keep)
  plot_dat$Method <- factor(plot_dat$Method, levels = c("EB", "BC", "PCA", "ROTATE", "POET", "POET-DD", "GLT", "UNALCE", "FLASH", "EBCD", "FABLE", "MGSP", "MGSP-3000"))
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

      "POET (k)" = "POET (k)",
      "POET (JIC)" = "POET (JIC)",
      "POET (JIC+10)" = "POET (JIC+10)",
      "POET (sqrt(p))" = expression(POET~"("~sqrt(p)~")"),

      "POET-DD (k)" = "POET-DD (k)",
      "POET-DD (JIC)" = "POET-DD (JIC)",
      "POET-DD (JIC+10)" = "POET-DD (JIC+10)",
      "POET-DD (sqrt(p))" = expression("POET-DD"~"("~sqrt(p)~")"),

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
      "MGSP"  = "MGSP",
      "MGSP-3000" = "MGSP-3000"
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

  out_file <- file.path("simulations/fig",
                        paste0("scenario_", scenario, if(metric == "C_fr") "_c" else paste0("_", metric), ".png"))
  ggsave(out_file, plot = p1, width = 16, height = 8, dpi = 300)
  print(paste0('scenario folder ', scenario, ': ', nrow(plot_dat), ' values -> ', out_file))
}
