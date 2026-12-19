# Run from this directory: Rscript example_unalce.R
source("unalce.R")

set.seed(20261203)
n <- 400L
p <- 40L
k <- 3L
Lambda_true <- matrix(rnorm(p * k, sd = 0.65), p, k)
S_true <- diag(p)
for (j in seq.int(1L, p - 1L, by = 2L)) {
  S_true[j, j + 1L] <- S_true[j + 1L, j] <- 0.2
}
factors <- matrix(rnorm(n * k), n, k)
noise <- matrix(rnorm(n * p), n, p) %*% chol(S_true)
Y <- factors %*% t(Lambda_true) + noise
Y <- scale(Y, center = TRUE, scale = FALSE)
C <- crossprod(Y) / n

# Illustrative grid only: threshold ranges depend on the covariance scale.
# Reuse a common grid across simulated replications when evaluating a method.
largest_eigenvalue <- max(eigen(C, symmetric = TRUE, only.values = TRUE)$values)
variance_scale <- median(diag(C))
psi_grid <- largest_eigenvalue * c(0.005, 0.015, 0.04, 0.10)
rho_grid <- variance_scale * c(0.01, 0.04, 0.12, 0.30)

fit <- unalce_grid(C, psi = psi_grid, rho = rho_grid, verbose = TRUE)
print(fit)
print(fit$grid)

Sigma_true <- tcrossprod(Lambda_true) + S_true
relative_frobenius <- norm(fit$Sigma - Sigma_true, "F") / norm(Sigma_true, "F")
cat("True rank:", k, " estimated rank:", fit$rank, "\n")
cat("Relative covariance Frobenius error:", relative_frobenius, "\n")

# Individual fits at specified thresholds:
fit_alce <- unalce(C, psi = fit$psi, rho = fit$rho, unshrink = FALSE)
fit_unalce <- unalce(C, psi = fit$psi, rho = fit$rho, unshrink = TRUE)

# Optional convention: also penalize the residual diagonal.
# This is a distinct variant, not a claim to reproduce the 2024 supplement.
fit_all_entries <- unalce(C, psi = fit$psi, rho = fit$rho,
                         penalize_diagonal = TRUE, warn = FALSE)

# To inspect a grid with no admissible candidate:
# failure <- tryCatch(unalce_grid(C, psi_grid, rho_grid),
#                     unalce_no_admissible_fit = identity)
# if (inherits(failure, "unalce_no_admissible_fit")) print(failure$grid)
