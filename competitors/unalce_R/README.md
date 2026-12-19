# ALCE / UNALCE in R

Independent implementation in base R for estimating a covariance as a low-rank
component plus a sparse residual covariance. No R packages are required.

## Quick start

Place `unalce.R` in your working directory and run:

```r
source("unalce.R")

# Y has observations in rows, variables in columns.
Y_centered <- scale(Y, center = TRUE, scale = FALSE)
C <- crossprod(Y_centered) / nrow(Y_centered)

# One specified pair of numerical thresholds. These values are illustrative.
fit <- unalce(C, psi = 0.2, rho = 0.05)
fit$Sigma   # total covariance estimate
fit$L       # low-rank covariance component
fit$S       # sparse residual covariance
fit$Lambda  # loadings satisfying tcrossprod(Lambda) = L
fit$rank
```

For MC tuning over user-specified positive thresholds:

```r
fit <- unalce_grid(C,
                  psi = c(0.1, 0.2, 0.4),
                  rho = c(0.02, 0.05, 0.1))
print(fit)
fit$grid
```

Threshold ranges depend on the data scale. These examples are not universal
defaults or a reconstruction of the 2024 simulation grid. `example_unalce.R`
includes a complete simulated factor-model example and a scale-based grid.
Run it from this directory with `Rscript example_unalce.R`.

## Conventions

- `unshrink = TRUE` adds the UNALCE restoration to retained eigenvalues and
  subtracts the corresponding diagonal increment from the residual covariance.
  `FALSE` returns ALCE.
- `penalize_diagonal = FALSE` follows the older public MATLAB routine by
  thresholding only off-diagonal entries of S. `TRUE` also penalizes its diagonal.
- `parameterization = "threshold"` is the default: psi and rho are the actual
  numerical thresholds after a gradient step of size 1/2. This follows the
  reported algorithm and public routine's convention.
- `parameterization = "penalty"` instead treats psi and rho as coefficients of
  `0.5 * ||C-L-S||_F^2 + psi * tr(L) + rho * sum(abs(S[penalized entries]))`.
  The sparse sum here includes both symmetric triangles. Numerical thresholds
  are then psi/2 and rho/2. Restoration follows the numerical eigenvalue
  threshold (psi/2 in this mode).

Equivalently, the default numerical thresholds solve the above convex objective
with coefficients 2*psi and 2*rho. This makes explicit the step-size and norm
normalization factors that are easy to miss in translating pseudocode.

The low-rank updates project onto the positive semidefinite cone using symmetric
eigendecompositions. The S updates enforce symmetry, but do not impose positive
definiteness during the optimization. The code therefore follows the threshold
algorithm and subsequent admissibility screening; it is not a general solver
for a positive-definite-S constrained optimization problem.

The 2024 printed objective penalizes all residual entries, whereas the older
routine leaves the diagonal unpenalized. Both variants are exposed here, but
neither is presented as a verified reproduction of the unavailable 2024
supplement or its exact simulation settings.

## Tuning and diagnostics

`unalce_grid()` minimizes the earlier paper's Maximum Criterion over converged
fits having positive-definite residual and total covariances. MC uses the induced
matrix 1-norm of S, not its largest absolute entry. Both PD checks use a floor of
`pd_tol * max(abs(diag(C)))`. No ridge repair is applied.

MC is undefined for rank-zero fits, zero thresholds, or a low-rank variance share
outside (0,1). Such fits may be inspected using `unalce()`, but are excluded from
grid selection. If no pair is admissible, the error condition contains a `$grid`
diagnostic table:

```r
result <- tryCatch(unalce_grid(C, psi_grid, rho_grid),
                   unalce_no_admissible_fit = identity)
if (inherits(result, "unalce_no_admissible_fit")) print(result$grid)
```

Each fit reports convergence, iterations, a normalized proximal stationarity
residual, positive-definiteness flags, and the MC score. Objective and convergence
diagnostics refer to the ALCE solution before restoration. The normalized
stationarity residual and relative iterate change must both be at most `tol`.
Optional `keep_history = TRUE` records the ALCE objective. A monotone restart is
enabled by default; set `restart = FALSE` to retain the unmodified acceleration
trajectory. These choices change numerical trajectories and stopping relative
to the public MATLAB script, not the target convex objective.

Only the current fit and grid winner are retained by default. `keep_fits = TRUE`
retains all candidates and can consume substantial memory. This implementation
uses a full eigendecomposition each iteration; large grids at p=1000-5000 have
not been benchmarked and can be expensive. It should not be described as an
optimized implementation for runtime comparisons against EigenBayes.

## Validation

Run `Rscript test_unalce.R` from this directory. See `VALIDATION.md` for the actual
verification performed in the development environment and its limitations.

## Sources

- Farne and Montanari (2020), *A large covariance matrix estimator under
  intermediate spikiness regimes*, JMVA 176, 104577.
  https://doi.org/10.1016/j.jmva.2019.104577
- Authors' MATLAB routine:
  https://github.com/MatFar88/A-large-covariance-matrix-estimator-under-intermediate-spikiness-regimes/blob/master/UNALCE.m
- Farne and Montanari (2024), *Large factor model estimation by nuclear norm
  plus l1 norm penalization*, JMVA 199, 105244.
  https://doi.org/10.1016/j.jmva.2023.105244

The implementation was written independently from the mathematical algorithm;
it is not an official R package from the authors. It does not construct Bayesian
posterior samples or uncertainty intervals.
