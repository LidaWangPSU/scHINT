# scHINT 0.2.0

* `schint_cell()` gains non-linear G×Cell-State kernels: `nonlinear = "rbf"` (Gaussian kernel,
  Nyström approximation) or `"poly"` (orthogonal polynomials), with `n_features`, `degree` and
  `bandwidth`. G×Cell-State variance is split into `GxC_linear` and `GxC_nonlinear`
  (jackknife SEs, `fit$nonlinear$share`).
* `simulate_schint()` can generate non-linear G×state shapes (`shape`).

# scHINT 0.1.0

* Initial release: `schint_cell()`, `schint_sample()`, `schint_pert()`, GRM helpers, simulated example data.
