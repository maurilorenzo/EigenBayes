# Fitting time of every method, mean (sd) [seeds], one table per data-generating mechanism:
# iid, AR(1) serial factors, AR(1) serial errors, block-correlated errors (rho = 0.4).
# Rows: methods; columns: (n, p) scenarios. GLT, MGSP 10,000 / 5,000 and POET-DD are left out;
# MGSP = the 3,000 / 1,000 chain.
#   loadings: loadings mechanism, 1 = dense, 2 = adapt (heterogeneous, default), 3 = sparse,
#             4 = adapt and sparse (iid only); or by name: "dense", "adapt", "sparse", "adapt_sparse"
#   units: "sec" (default), "min", "hour"
time_all_methods <- function(loadings = 2, units = c("sec", "min", "hour"),
                             digits = 1, root = "simulations"){
  units <- match.arg(units)
  div <- c(sec = 1, min = 60, hour = 3600)[[units]]
  load_names <- c("dense", "adapt", "sparse", "adapt_sparse")
  if(is.character(loadings)) loadings <- match(match.arg(loadings, load_names), load_names)
  if(!(loadings %in% 1:4)) stop("loadings must be 1, 2, 3, 4 or one of ", paste(load_names, collapse = ", "))
  adapt <- loadings %in% c(2, 4); sparse <- loadings %in% c(3, 4)
  np <- c("n=500, p=1000", "n=1000, p=1000", "n=500, p=5000", "n=1000, p=5000")
  dgms <- list(
    iid             = function(s) s + 4 * adapt + 8 * sparse,
    serial_factors  = function(s) s + if(adapt) 24 else if(sparse) 28 else 16,
    serial_errors   = function(s) s + if(adapt) 32 else if(sparse) 36 else 20,
    block_errors    = function(s) 40 + s + 4 * adapt + 8 * sparse
  )
  if(adapt && sparse) dgms <- dgms["iid"]   # serial and block settings exist only for adapt or sparse, not both
  method_label <- function(res){
    m <- sub("_.*$", "", res)
    v <- sub("^[^_]+_", "", res)
    name <- c(eb = "EB", bc = "BC", pca = "PCA", rotate = "ROTATE", poet = "POET", ebcd = "EBCD",
              fable = "FABLE", flash = "FLASH", mgsp3000 = "MGSP", unalce = "UNALCE")[m]
    if(is.na(name)) return(NA_character_)
    if(name %in% c("FABLE", "FLASH", "MGSP", "UNALCE")) return(unname(name))
    vl <- c(true_k = "k", k_jic = "JIC", k_jic_over = "JIC+10", k_sqrt_p = "sqrt(p)", k_hat = "JIC")[v]
    paste0(name, " (", if(is.na(vl)) v else vl, ")")
  }
  order_lab <- c(t(outer(c("EB", "BC", "PCA", "ROTATE", "POET", "EBCD"),
                         c("(k)", "(JIC)", "(JIC+10)", "(sqrt(p))"), paste)),
                 "UNALCE", "FLASH", "FABLE", "MGSP")

  out_all <- list()
  for(dg in names(dgms)){
    folders <- sapply(1:4, dgms[[dg]])
    d <- do.call(rbind, lapply(1:4, function(s){
      f <- Sys.glob(file.path(root, folders[s], "seeds", "*_seed*.csv"))
      if(length(f) == 0) return(NULL)
      data.frame(scenario = s, res = sub("_seed[0-9]+[.]csv$", "", basename(f)),
                 time = vapply(f, function(x) read.csv(x)$time[1], numeric(1)))
    }))
    cat("\n=== Fitting time in", units, "- mean (sd) [seeds] -", dg,
        "-", load_names[loadings], "loadings",
        "- folders", paste(folders, collapse = ", "), "\n")
    if(is.null(d)){ cat("no results\n"); next }
    d$method <- vapply(d$res, method_label, "")
    d <- d[!is.na(d$method) & !is.na(d$time), ]
    if(nrow(d) == 0){ cat("no results\n"); next }
    ms <- c(order_lab[order_lab %in% d$method], sort(setdiff(unique(d$method), order_lab)))
    tab <- vapply(1:4, function(s) vapply(ms, function(m){
      t <- d$time[d$scenario == s & d$method == m] / div
      if(length(t) == 0) return("-")
      sprintf("%.*f (%.*f) [%d]", digits, mean(t), digits, if(length(t) > 1) sd(t) else NA, length(t))
    }, ""), character(length(ms)))
    tab <- matrix(tab, nrow = length(ms), dimnames = list(ms, paste0("S", 1:4, " (", np, ")")))
    old <- options(width = max(getOption("width"), 200)); on.exit(options(old), add = TRUE)
    print(noquote(tab), right = TRUE)
    out_all[[dg]] <- d
  }
  invisible(out_all)
}
