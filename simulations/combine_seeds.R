# Merge the per-seed results of simulation_one_seed.R,
#   simulations/<scenario folder>/seeds/<result name>_seed<seed>.csv
# into one file per result, simulations/<scenario folder>/<result name>.csv,
# in the same format simulations.R writes (one row per seed, row names = seed).
#
#   Rscript simulations/combine_seeds.R --scenario=3 --adapt_to_outcome=T --sparse=F --n_sim=50
#
# Any argument not given (e.g. when run locally) takes its default below.
# Seeds whose file is missing are reported and left out.

sim_defaults <- list(scenario = "1", adapt_to_outcome = "F", sparse = "F", n_sim = "50", serial = "none", resid = "diag")
sim_args <- sim_defaults
for(a in commandArgs(trailingOnly = TRUE)){
  kv <- regmatches(a, regexec("^--([^=]+)=(.*)$", a))[[1]]
  if(length(kv) != 3 || !(kv[2] %in% names(sim_defaults))){
    stop("Unknown argument '", a, "'. Use --scenario=, --adapt_to_outcome=, --sparse=, --n_sim=, --serial=, --resid=")
  }
  sim_args[[kv[2]]] <- kv[3]
}
scenario <- as.integer(sim_args$scenario)
adapt_to_outcome <- as.logical(sim_args$adapt_to_outcome)
sparse <- as.logical(sim_args$sparse)
n_sim <- as.integer(sim_args$n_sim)
if(is.na(scenario) || !(scenario %in% 1:4)) stop("--scenario must be 1, 2, 3 or 4")
if(is.na(adapt_to_outcome)) stop("--adapt_to_outcome must be T or F")
if(is.na(sparse)) stop("--sparse must be T or F")
if(is.na(n_sim) || n_sim < 1) stop("--n_sim must be a positive integer")

if(adapt_to_outcome){
  scenario <- scenario + 4
}
if(sparse){
  scenario <- scenario + 8
}
serial <- sim_args$serial
if(!(serial %in% c("none", "factors", "errors"))) stop("--serial must be none, factors or errors")
# serial dependence folders, for scenarios s = 1-4 (scenario here is s + 4 adapt + 8 sparse):
#   factors: 16 + s (iid-setting loadings), 24 + s (adapt), 28 + s (sparse)
#   errors:  20 + s (iid-setting loadings), 32 + s (adapt), 36 + s (sparse)
if(serial != "none"){
  s_base <- scenario - 4 * adapt_to_outcome - 8 * sparse
  offset <- if(adapt_to_outcome) c(factors = 24, errors = 32) else
    if(sparse) c(factors = 28, errors = 36) else c(factors = 16, errors = 20)
  scenario <- s_base + offset[[serial]]
}
# block-correlated errors (--resid=block): folders 40 + s (iid loadings), 44 + s (adapt), 48 + s (sparse)
resid <- sim_args$resid
if(!(resid %in% c("diag", "block"))) stop("--resid must be diag or block")
if(resid == "block" && ((adapt_to_outcome && sparse) || serial != "none")) stop("--resid=block: only with --serial=none, and not with both --adapt_to_outcome=T and --sparse=T")
if(resid == "block"){
  scenario <- scenario + 40
}

sc_dir <- file.path("simulations", scenario)
seed_dir <- file.path(sc_dir, "seeds")
if(!dir.exists(seed_dir)) stop("No per-seed results in ", seed_dir)

seed_files <- list.files(seed_dir, pattern = "_seed[0-9]+\\.csv$")
res_names <- sort(unique(sub("_seed[0-9]+\\.csv$", "", seed_files)))

for(res_name in res_names){
  rows <- list()
  missing <- c()
  for(seed in 1:n_sim){
    f <- file.path(seed_dir, paste0(res_name, "_seed", seed, ".csv"))
    if(file.exists(f)){
      rows[[as.character(seed)]] <- read.csv(f, check.names = FALSE)
    } else {
      missing <- c(missing, seed)
    }
  }
  if(length(rows) == 0) next
  res <- do.call(rbind, rows)
  rownames(res) <- names(rows)
  write.csv(res, file.path(sc_dir, paste0(res_name, ".csv")))
  print(paste0(res_name, ': ', nrow(res), ' of ', n_sim, ' seeds',
               if(length(missing) > 0) paste0(' (missing: ', paste(missing, collapse = ', '), ')') else ''))
}
