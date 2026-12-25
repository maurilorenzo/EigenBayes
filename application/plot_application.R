library(ggplot2)

# Figure 5 of the paper from the per-split results written by application_one_job.R
# (application/results/split<s>/<method>_<k label>.csv). Uses whatever splits
# have finished; a comparison at a given K uses the splits where both methods
# are available there.
#
#   source("application/plot_application.R")
#   res <- plot_application()                    # both panels, shown and saved in application/fig
#   res <- plot_application(drop = "GLT")        # without some competitors
#   res <- plot_application(drop = "POET")       # POET (C = 0.5) is not positive definite: log-lik -Inf;
#                                                # POET-DD = data-driven C (POETCmin + 0.1)
#   res <- plot_application(drop = c("MGSP-3000", "MGSP-5000"))
#     MGSP = 10,000 / 6,000 chain, MGSP-3000 = 3,000 / 1,000, MGSP-5000 = 5,000 / 2,500
#   res <- plot_application(band = "ci")         # band = mean +/- t_{0.975} sd / sqrt(splits)
#
# Left panel: mean over splits of the difference in out-of-sample log-likelihood
# (sum over the test samples) between EigenBayes and each competitor, as K varies,
# with pointwise 95% bands: band = "quantile" (2.5% and 97.5% quantiles across
# splits, default) or band = "ci" (95% t-interval for the mean).
# For FABLE, MGSP, MGSP-3000, MGSP-5000 and FLASH (no K) EigenBayes at each K is compared with their single fit.
# Right panel: p-values across splits of the one-sided paired t-test (over the
# test samples) of EigenBayes > competitor, for K = k_jic + 10 and K = floor(sqrt(p)).
plot_application <- function(drop = NULL, band = c("quantile", "ci")){
  band <- match.arg(band)
  files <- list.files("application/results", pattern = "[.]csv$", recursive = TRUE, full.names = TRUE)
  if(length(files) == 0) stop("no results in application/results")
  ll <- do.call(rbind, lapply(files, read.csv))
  labels <- c(eb = "EB", bc = "BC", pca = "PCA", rotate = "ROTATE", glt = "GLT", ebcd = "EBCD", poet = "POET", poetdd = "POET-DD",
              fable = "FABLE", mgsp = "MGSP", mgsp3000 = "MGSP-3000", mgsp5000 = "MGSP-5000", flash = "FLASH")
  ll$Method <- unname(labels[ll$method])
  no_k <- c("FABLE", "MGSP", "MGSP-3000", "MGSP-5000", "FLASH")
  competitors <- setdiff(c("BC", "PCA", "ROTATE", "GLT", "EBCD", "POET", "POET-DD", "FABLE", "MGSP", "MGSP-3000", "MGSP-5000", "FLASH"), drop)

  # total test log-likelihood per split, method, K label
  tot <- aggregate(loglik ~ split + Method + k_label + k, data = ll, FUN = sum)
  key <- function(s, m, kl) paste(s, m, kl)
  tot_ll <- setNames(tot$loglik, key(tot$split, tot$Method, tot$k_label))
  eb <- subset(tot, Method == "EB")

  # left panel
  grid_labels <- paste0("k", seq(40, 160, by = 10))
  diff_rows <- list()
  for(m in competitors){
    for(kl in grid_labels){
      e <- subset(eb, k_label == kl)
      other <- tot_ll[key(e$split, m, if(m %in% no_k) "default" else kl)]
      d <- e$loglik - other
      d <- d[!is.na(d)]
      if(length(d) == 0) next
      lo_hi <- if(band == "quantile") quantile(d, c(0.025, 0.975), names = FALSE) else
        if(length(d) > 1) mean(d) + c(-1, 1) * qt(0.975, length(d) - 1) * sd(d) / sqrt(length(d)) else c(NA, NA)
      diff_rows[[length(diff_rows) + 1]] <- data.frame(
        Comparison = paste0("EB-", m), H = as.integer(sub("^k", "", kl)), mean = mean(d),
        lower = lo_hi[1], upper = lo_hi[2], n_splits = length(d))
    }
  }
  if(length(diff_rows) == 0) stop("no EigenBayes / competitor pairs on the K grid yet")
  diffs <- do.call(rbind, diff_rows)
  diffs$Comparison <- factor(diffs$Comparison, levels = paste0("EB-", competitors))
  p_left <- ggplot(diffs, aes(x = H, y = mean, colour = Comparison, fill = Comparison,
                              linetype = Comparison, shape = Comparison)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.25, colour = NA) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_line(linewidth = 0.8) + geom_point(size = 2.5) +
    scale_x_continuous(breaks = seq(40, 160, by = 40)) +
    labs(x = "H", y = "Difference in OOS log-likelihood") +
    theme_bw(base_size = 16)

  # right panel
  default_labels <- c(jic10 = "JIC + 10", sqrtp = "sqrt(p)")
  pv_rows <- list()
  for(kl in names(default_labels)){
    eb_kl <- subset(ll, Method == "EB" & k_label == kl)
    for(s in unique(eb_kl$split)){
      e <- subset(eb_kl, split == s)
      for(m in competitors){
        o <- subset(ll, split == s & Method == m & k_label == (if(m %in% no_k) "default" else kl))
        if(nrow(o) == 0) next
        x <- merge(e[, c("test_row", "loglik")], o[, c("test_row", "loglik")], by = "test_row")
        stopifnot(nrow(x) == nrow(e), nrow(x) == nrow(o))
        pv <- t.test(x$loglik.x, x$loglik.y, paired = TRUE, alternative = "greater")$p.value
        pv_rows[[length(pv_rows) + 1]] <- data.frame(choice = default_labels[[kl]], split = s,
                                                     Comparison = paste0("EB > ", m), p_value = pv)
      }
    }
  }
  pvals <- if(length(pv_rows) > 0) do.call(rbind, pv_rows) else NULL
  p_right <- NULL
  if(!is.null(pvals)){
    pvals$Comparison <- factor(pvals$Comparison, levels = paste0("EB > ", competitors))
    pvals$choice <- factor(pvals$choice, levels = unname(default_labels))
    p_right <- ggplot(pvals, aes(x = Comparison, y = p_value, colour = Comparison)) +
      geom_boxplot(outlier.size = 1) +
      facet_wrap(~ choice, labeller = label_parsed) +
      labs(x = "Comparison", y = "p-value") +
      theme_bw(base_size = 16) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
  }

  dir.create("application/fig", recursive = TRUE, showWarnings = FALSE)
  suffix <- paste0(if(band == "ci") "_ci" else "", if(length(drop) > 0) paste0("_no", paste(drop, collapse = "_")) else "")
  print(p_left)
  ggsave(paste0("application/fig/oos_loglik_diff", suffix, ".png"), p_left, width = 9, height = 6, dpi = 300)
  if(!is.null(p_right)){
    print(p_right)
    ggsave(paste0("application/fig/oos_pvalues", suffix, ".png"), p_right, width = 10, height = 6, dpi = 300)
  }
  cat("Splits per comparison on the K grid (min-max over K):\n")
  print(aggregate(n_splits ~ Comparison, data = diffs, FUN = function(x) paste0(min(x), "-", max(x))), row.names = FALSE)
  invisible(list(diffs = diffs, pvals = pvals, p_left = p_left, p_right = p_right))
}
