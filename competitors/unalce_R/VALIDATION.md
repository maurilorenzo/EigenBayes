# Validation status

Native execution of the R source was **not possible** in the development environment: R was not installed, and dependency downloads were blocked. The included R test suite has therefore **not been executed**. Balanced delimiters and strings were checked in all three R files; this is not an R parser or an execution check.

The numerical scheme was independently implemented and executed in Python with NumPy/SciPy. This checks the mathematics and intended numerical updates, not the delivered R program itself. Results:

- exact rank-one optimizer and independent KKT certificate: max_error=1.6391459300990618e-09, iterations=34, stationarity=4.638421034164549e-10
- rank, residual support, and covariance diagonal preserved by restoration: passed=True
- analytic diagonal solutions with and without diagonal penalization: passed=True
- unaccelerated solution and scale equivariance: passed=True
- MC grid has admissible candidates: eligible=9, total=9
- simulated correlated-residual example (independent Python draw): eligible=13, total=16, selected_rank=3, iterations=39, relative_covariance_error=0.1260565737632358

The exact optimizer has L*=0.7 J and S*=1.2 I in dimension 6. With psi=0.15 and rho=0.08 in numerical-threshold mode, set t=2*psi/(6-1) and C=(0.7+t)J+(1.2-t)I. Independent KKT conditions certify this solution. This provides an analytic reference rather than a comparison between two identical implementations.

The Python simulation used a different random-number stream from R. Its rank and error are not a claim about execution of example_unalce.R.

To execute the native R checks after downloading and extracting the bundle:

```sh
Rscript test_unalce.R
Rscript example_unalce.R
```

The R tests additionally cover threshold-convention equivalence, permutation equivariance, loading reconstruction, grid-winner consistency, invalid inputs, and explicit handling of nonconvergence and grids without admissible candidates. These native checks remain pending.
