# Coverage of the 95% intervals for the covariance entries, every method that has intervals,
# one table per data-generating mechanism: iid, AR(1) serial factors, AR(1) serial errors,
# block-correlated errors (rho = 0.4).
# Cell: coverage (average interval length) [seeds], averaged over the replications.
# Rows: EB posterior (BvM) and EB CLT intervals for each K, then FLASH, FABLE, MGSP (posterior draws).
# GLT, MGSP 10,000 / 5,000 and POET-DD are left out; MGSP = the 3,000 / 1,000 chain.
# Prints only; returns the per-seed values invisibly (one data frame per DGM).
#   loadings: loadings mechanism, 1 = dense, 2 = adapt (heterogeneous, default), 3 = sparse,
#             4 = adapt and sparse (iid only); or by name: "dense", "adapt", "sparse", "adapt_sparse"
coverage_all_methods <- function(loadings = 2, digits = 3, root = "simulations"){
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

  # result name -> label, for the credible (cr) and confidence (ci) intervals
  method_label <- function(res, type){
    m <- sub("_.*$", "", res)
    v <- sub("^[^_]+_", "", res)
    name <- c(eb = "EB", fable = "FABLE", flash = "FLASH", mgsp3000 = "MGSP")[m]
    if(is.na(name)) return(NA_character_)
    if(name != "EB") return(if(type == "cr") unname(name) else paste(name, "CLT"))
    vl <- c(true_k = "k", k_jic = "JIC", k_jic_over = "JIC+10", k_sqrt_p = "sqrt(p)")[v]
    paste0("EB ", if(type == "cr") "posterior" else "CLT", " (", if(is.na(vl)) v else vl, ")")
  }
  order_lab <- c(t(outer(c("EB posterior", "EB CLT"), c("(k)", "(JIC)", "(JIC+10)", "(sqrt(p))"), paste)),
                 "FLASH", "FABLE", "MGSP")

  out_all <- list()
  for(dg in names(dgms)){
    folders <- sapply(1:4, dgms[[dg]])
    d <- do.call(rbind, lapply(1:4, function(s){
      f <- Sys.glob(file.path(root, folders[s], "seeds", "*_seed*.csv"))
      if(length(f) == 0) return(NULL)
      do.call(rbind, lapply(f, function(x){
        r <- read.csv(x)
        res <- sub("_seed[0-9]+[.]csv$", "", basename(x))
        data.frame(scenario = s, res = res, seed = as.integer(sub("^.*_seed([0-9]+)[.]csv$", "\\1", x)),
                   type = c("cr", "ci"), cov = c(r$cr_cov[1], r$ci_cov[1]), len = c(r$cr_len[1], r$ci_len[1]))
      }))
    }))
    cat("\n=== Coverage (average length) [seeds] of 95% intervals -", dg, "-", load_names[loadings], "loadings",
        "- folders", paste(folders, collapse = ", "), "\n")
    if(is.null(d)){ cat("no results\n"); next }
    d$method <- mapply(method_label, d$res, d$type)
    d <- d[!is.na(d$method) & !is.na(d$cov), ]
    if(nrow(d) == 0){ cat("no results\n"); next }
    ms <- c(order_lab[order_lab %in% d$method], sort(setdiff(unique(d$method), order_lab)))
    tab <- vapply(1:4, function(s) vapply(ms, function(m){
      x <- d[d$scenario == s & d$method == m, ]
      if(nrow(x) == 0) return("-")
      sprintf("%.*f (%.*f) [%d]", digits, mean(x$cov), digits, mean(x$len), nrow(x))
    }, ""), character(length(ms)))
    tab <- matrix(tab, nrow = length(ms), dimnames = list(ms, paste0("S", 1:4, " (", np, ")")))
    old <- options(width = max(getOption("width"), 200)); on.exit(options(old), add = TRUE)
    print(noquote(tab), right = TRUE)
    rownames(d) <- NULL
    out_all[[dg]] <- d[, c("scenario", "method", "res", "seed", "cov", "len")]
  }
  invisible(out_all)
}
