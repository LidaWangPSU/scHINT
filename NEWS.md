# scHINT 0.1.1

* Non-linear G×Cell-State heritability (under development; the interface and defaults may change):
  `schint_cell()` gains `nonlinear = "auto"` (the best of eight candidate kernels by HE loss),
  `"rbf"` (Gaussian kernel, Nyström approximation), `"poly"` (orthogonal polynomials) or `"sp"`
  (saturating-pathways arcsin kernel), with `n_features`, `degree` and `bandwidth`.
  G×Cell-State variance is split into `GxC_linear` and `GxC_nonlinear` (jackknife SEs,
  `fit$nonlinear$share`); every fit reports its HE loss (`fit$he_loss`).
* `simulate_schint()` can generate non-linear G×state shapes (`shape`: `"quadratic"`, `"sine"`, `"bump"`).
* New tutorial: non-linear G×Cell-State heritability (under development).

# scHINT 0.1.0

* Initial release: `schint_cell()`, `schint_sample()`, `schint_pert()`, GRM helpers, simulated example data.
