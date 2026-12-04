# Tutorial: non-linear G×Cell-State heritability (under development)

**Under development.** The non-linear model is new and still being
evaluated. Its interface, defaults and output may change in future
versions.

The default G×Cell-State term lets the genetic effect change
**linearly** along the cell state. Real regulation is often non-linear:
an effect that peaks in the middle of a trajectory, or turns on at one
end. `schint_cell(nonlinear = "auto")` (or a fixed kernel: `"rbf"`,
`"poly"`, `"sp"`) adds a non-linear interaction kernel that is
orthogonal to the linear one, and splits the G×Cell-State variance into
a **linear** and a **non-linear** part
([details](https://LidaWangPSU.github.io/scHINT/articles/model.md),
section 8).

## Data with known shapes

We simulate three genes with the same total G×Cell-State variance but
different dependence on the cell state: linear, quadratic (a U-shape,
purely non-linear) and a sine (partly linear).

``` r

geno <- simulate_geno(400, 250, seed = 11)
v <- list(g = .2, gxc = .15, i = .1, cov = .05)   # variance components
spec <- list(
  expr_linear    = c(v, shape = "linear"),
  expr_quadratic = c(v, shape = "quadratic"),
  expr_sine      = c(v, shape = "sine"))
sim <- simulate_schint(geno, genes = spec, cells = c(20, 40), seed = 7)
```

`sim$cell` has one row per cell. The columns are the expression of each
simulated gene (`expr_linear`, `expr_quadratic`, `expr_sine`), the donor
ID (`donor`, matching the row names of `geno`), the cell state (`state`)
and covariates.

``` r

cols <- c("donor", "state", "expr_linear", "expr_quadratic", "expr_sine")
head(sim$cell[, cols], 3)
#>   donor      state expr_linear expr_quadratic  expr_sine
#> 1  D001 -0.7921907   1.8892671      0.4211781 -0.9000517
#> 2  D001 -1.2430882  -0.5279349      0.4818374 -1.7801149
#> 3  D001 -2.0823712   1.1967828      0.4814475 -1.6085887
```

## Fit

``` r

covs <- c("pc1", "pc2", "age", "sex", "batch")
fit <- schint_cell(data = sim$cell, y = "expr_quadratic", id = "donor",
                   geno = geno, context = "state", covariates = covs,
                   nonlinear = "auto", jackknife = TRUE, n_blocks = 40)
fit
#> scHINT model: 12137 observations, 400 donors, 1 GRM
#> 
#> Variance components (variance on the standardized-expression scale):
#>             term variance       h2      se   se_h2
#>                G 0.224000 0.507000 0.04070 0.08700
#>       GxC_linear 0.000267 0.000604 0.00621 0.01400
#>    GxC_nonlinear 0.087600 0.198000 0.03260 0.06000
#>              GxC 0.087900 0.199000 0.03500 0.06470
#>          G_total 0.312000 0.705000 0.04970 0.06980
#>                I 0.075900 0.171000 0.02790 0.06790
#>          context 0.002590 0.005850 0.00460 0.00982
#>        covariate 0.052000 0.117000 0.01590 0.03410
#>  total_explained 0.442000       NA 0.04370      NA
#> 
#> Non-linear kernel: poly5 (auto: smallest HE loss)
#> Non-linear share of G×Cell-State: 0.997 (SE 0.0698)
#> 
#> Standard errors: jackknife over 40 donor blocks
```

`GxC_linear` is the variance explained by a linear dependence on
`state`, `GxC_nonlinear` by the remaining non-linear dependence, `GxC`
their sum. The last lines report the kernel that was used and the
non-linear share with a jackknife standard error.

With `nonlinear = "auto"`, scHINT fits eight candidate kernels and keeps
the one with the smallest Haseman-Elston loss (the residual sum of
squares of the pair regression, as a fraction of
\\\sum\_{a\<b}(y_ay_b)^2\\). All candidates are listed in the fit:

``` r

fit$nonlinear$candidates
#>   kernel   he_loss chosen
#> 1  poly3 0.9989023  FALSE
#> 2  poly5 0.9988975   TRUE
#> 3    rbf 0.9989788  FALSE
#> 4 rbf0.3 0.9990234  FALSE
#> 5 rbf0.5 0.9990118  FALSE
#> 6 rbf0.8 0.9989900  FALSE
#> 7  sp0.1 0.9989935  FALSE
#> 8    sp1 0.9989807  FALSE
```

The jackknife is run for the chosen kernel only, so its standard errors
are conditional on that choice.

## Three shapes

``` r

res <- do.call(rbind, lapply(names(spec), function(g) {
  f <- schint_cell(data = sim$cell, y = g, id = "donor",
                   geno = geno, context = "state", covariates = covs,
                   nonlinear = "auto", jackknife = TRUE, n_blocks = 40)
  s <- f$summary
  lin <- s[s$term == "GxC_linear", ]
  nl <- s[s$term == "GxC_nonlinear", ]
  data.frame(gene = g, kernel = f$nonlinear$kernel,
             linear = lin$variance, se_linear = lin$se,
             nonlinear = nl$variance, se_nonlinear = nl$se,
             share = f$nonlinear$share[["estimate"]])
}))
format(res, digits = 2)
#>             gene kernel  linear se_linear nonlinear se_nonlinear  share
#> 1    expr_linear  poly5 0.16111    0.0276   -0.0086        0.006 -0.056
#> 2 expr_quadratic  poly5 0.00027    0.0062    0.0876        0.033  0.997
#> 3      expr_sine  poly5 0.05884    0.0103    0.0704        0.019  0.545
```

![](tutorial-nonlinear_files/figure-html/plot-1.png)

The linear gene has all its G×Cell-State variance in the linear part,
the quadratic gene in the non-linear part, and the sine (an odd
function, correlated with the linear term) is split. Without the
non-linear kernel the quadratic gene would show **no** G×Cell-State
heritability at all:

``` r

fit_lin <- schint_cell(data = sim$cell, y = "expr_quadratic", id = "donor",
                       geno = geno, context = "state", covariates = covs,
                       jackknife = TRUE, n_blocks = 40)
subset(fit_lin$summary,
       term %in% c("G", "GxC"), select = c(term, variance, se))
#>   term    variance          se
#> 1    G 0.224170523 0.040680141
#> 2  GxC 0.006996868 0.006343166
```

## Choosing the kernel

| option | model | when to use |
|----|----|----|
| `nonlinear = "auto"` | the best of the eight kernels below by HE loss | default choice; shape unknown |
| `nonlinear = "rbf"` | Gaussian kernel on the joint context (low-rank Nyström), median-distance bandwidth | smooth, unknown shape; several state axes at once |
| `nonlinear = "poly"` | additive polynomial orders 2..`degree` per variable | quick, interpretable (quadratic/cubic modulation) |
| `nonlinear = "sp"` | saturating-pathways (arcsin) kernel, Weissbrod et al. 2016 | effects that switch on and plateau |

The eight `auto` candidates can also be requested directly: `"poly3"`,
`"poly5"` (polynomial orders 2-3 or 2-5), `"rbf"`, `"rbf0.3"`,
`"rbf0.5"`, `"rbf0.8"` (median or fixed bandwidth) and `"sp0.1"`,
`"sp1"` (arcsin kernel with \\\theta\\ = 0.1 or 1).

``` r

fit_poly <- schint_cell(data = sim$cell, y = "expr_quadratic", id = "donor",
                        geno = geno, context = "state", covariates = covs,
                        nonlinear = "poly", degree = 3)
fit_poly$summary[, c("term", "variance")]
#>              term     variance
#> 1               G 0.2241698442
#> 2      GxC_linear 0.0002803417
#> 3   GxC_nonlinear 0.1146335806
#> 4             GxC 0.1149139224
#> 5         G_total 0.3390837666
#> 6               I 0.0759170244
#> 7         context 0.0045763218
#> 8       covariate 0.0519720858
#> 9 total_explained 0.4715491986
```

- `bandwidth` (RBF length scale, in standard deviations of the
  standardized context): smaller values capture sharper variation. The
  default (median pairwise distance) is a good start.
- `n_features` (Nyström rank of the RBF and SP kernels, default 8) and
  `degree` (polynomial, default 3) set the flexibility.
- Only continuous context variables enter the non-linear kernel;
  categorical contexts already allow arbitrary differences between
  levels.
- The non-linear term costs power: use it as a refinement of a
  significant G×Cell-State signal, and read the non-linear share only
  when `GxC` is clearly positive (it is `NA` otherwise).
