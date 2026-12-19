# Meaningful numerical checks. Run: Rscript test_unalce.R
# These tests use base R only. Their execution status is in VALIDATION.md.
source("unalce.R")
close_matrix <- function(x, y, tolerance = 2e-5) {
  stopifnot(identical(dim(x), dim(y)), max(abs(x - y)) < tolerance)
}

# Construct an exact nontrivial optimizer, independently of the algorithm.
# With lambda_L=2*psi, t=lambda_L/(p-1), C=(a+t)J+(s-t)I,
# L*=aJ and S*=sI satisfy the convex KKT conditions whenever 2*rho > t.
p <- 6L
a <- 0.7
s <- 1.2
psi <- 0.15
rho <- 0.08
t0 <- 2 * psi / (p - 1)
J <- matrix(1, p, p)
C <- (a + t0) * J + (s - t0) * diag(p)
L_exact <- a * J
S_exact <- s * diag(p)

plain <- unalce(C, psi, rho, unshrink = FALSE, tol = 1e-9,
                 maxit = 10000L, keep_history = TRUE)
stopifnot(plain$converged, plain$rank == 1L)
close_matrix(plain$L, L_exact)
close_matrix(plain$S, S_exact)

# Independent dual-certificate checks; not a reimplementation of the iteration.
R <- plain$L + plain$S - C
dual_L <- R + 2 * psi * diag(p)
stopifnot(min(eigen(dual_L, symmetric = TRUE, only.values = TRUE)$values) > -1e-6)
stopifnot(norm(dual_L %*% plain$L, "F") < 1e-5)
stopifnot(max(abs(diag(R))) < 1e-6)
stopifnot(max(abs(R[row(R) != col(R)])) <= 2 * rho + 1e-6)
stopifnot(max(diff(plain$history$alce_objective)) < 1e-9)

# UNALCE retains rank/support and the fitted total diagonal, with LL'=L.
restored <- unalce(C, psi, rho, tol = 1e-9, maxit = 10000L)
stopifnot(restored$rank == 1L, restored$pd_S, restored$pd_Sigma)
close_matrix(restored$L - plain$L, psi * J / p)
stopifnot(max(abs(diag(restored$Sigma) - diag(plain$Sigma))) < 1e-12)
stopifnot(identical(restored$S != 0, plain$S != 0))
close_matrix(tcrossprod(restored$Lambda), restored$L, 1e-12)

# The two threshold conventions describe the same numerical fit after rescaling.
penalty <- unalce(C, 2 * psi, 2 * rho, parameterization = "penalty",
                   tol = 1e-9, maxit = 10000L)
close_matrix(penalty$Sigma, restored$Sigma, 1e-12)

# Unaccelerated optimizer and equivariance provide additional numerical checks.
slow <- unalce(C, psi, rho, unshrink = FALSE, acceleration = FALSE,
                tol = 1e-9, maxit = 10000L)
stopifnot(slow$converged)
close_matrix(slow$L, plain$L)
permutation <- c(6L, 1L, 4L, 2L, 5L, 3L)
Cp <- C[permutation, permutation]
permuted <- unalce(Cp, psi, rho, tol = 1e-9, maxit = 10000L)
close_matrix(permuted$Sigma, restored$Sigma[permutation, permutation])
scaled <- unalce(3 * C, 3 * psi, 3 * rho, tol = 1e-9, maxit = 10000L)
close_matrix(scaled$Sigma, 3 * restored$Sigma)

# Boundary cases: diagonal/no-factor covariance and a known all-entry solution.
no_factor <- unalce(diag(c(3, 2, 1)), 0.1, 0.1, unshrink = FALSE,
                     tol = 1e-9, maxit = 10000L)
stopifnot(no_factor$converged, no_factor$rank == 0L,
          identical(dim(no_factor$Lambda), c(3L, 0L)), is.infinite(no_factor$mc))
close_matrix(no_factor$Sigma, diag(c(3, 2, 1)))
zero <- unalce(matrix(0, 3, 3), 0.1, 0.1, warn = FALSE)
stopifnot(zero$converged, zero$rank == 0L, !zero$pd_Sigma)
all_entries <- unalce(diag(c(3, 2, 1)), 0.1, 0.5,
                       penalize_diagonal = TRUE, unshrink = FALSE,
                       tol = 1e-9, maxit = 10000L, warn = FALSE)
stopifnot(all_entries$converged, !all_entries$pd_S)
close_matrix(all_entries$L, diag(c(2.8, 1.8, 0.8)))
close_matrix(all_entries$S, matrix(0, 3, 3))

# Grid selection must agree with explicit evaluation of the candidate scores.
grid <- unalce_grid(C, c(0.08, 0.15, 0.25), c(0.05, 0.08, 0.15),
                     keep_fits = TRUE, tol = 1e-8, maxit = 10000L)
stopifnot(grid$best_index == which.min(grid$grid$mc), grid$eligible)
scores <- vapply(grid$fits, function(f) f$mc, numeric(1))
stopifnot(identical(scores, grid$grid$mc))
q <- restored$variance_share
manual_mc <- max(restored$rank * norm(restored$L, "2") / q,
                  max(rowSums(abs(restored$S))) / ((rho / psi) * (1 - q)))
stopifnot(abs(manual_mc - restored$mc) < 1e-10)

# Failures remain visible; there is no hidden ridge or fallback estimator.
unfinished <- unalce(C, psi, rho, maxit = 1L, tol = 1e-12, warn = FALSE)
stopifnot(!unfinished$converged, !unfinished$eligible, is.infinite(unfinished$mc))
failure <- tryCatch(unalce_grid(diag(3), 0.1, 0.1, tol = 1e-9),
                     unalce_no_admissible_fit = identity)
stopifnot(inherits(failure, "unalce_no_admissible_fit"), nrow(failure$grid) == 1L)
stopifnot(inherits(try(unalce(matrix(1, 3, 2), psi, rho), silent = TRUE), "try-error"))
stopifnot(inherits(try(unalce(diag(c(1, -1)), psi, rho), silent = TRUE), "try-error"))
cat("All ALCE/UNALCE R tests passed.\n")
