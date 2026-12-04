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

We simulate four genes with the same total G×Cell-State variance (0.15)
but different dependence on the cell state:

| gene | how the genetic effect changes along the state | true linear | true non-linear |
|----|----|----|----|
| `expr_linear` | linearly | 0.15 | 0 |
| `expr_quadratic` | U-shape, \\c^2\\ | 0 | 0.15 |
| `expr_sine` | wave, \\\sin(1.5c)\\ | 0.07 | 0.08 |
| `expr_bump` | peak at \\c = 0.5\\, \\\exp(-(c-0.5)^2/0.5)\\ | 0.03 | 0.12 |

``` r

geno <- simulate_geno(400, 250, seed = 11)
v <- list(g = .2, gxc = .15, i = .1, cov = .05)   # variance components
spec <- list(
  expr_linear    = c(v, shape = "linear"),
  expr_quadratic = c(v, shape = "quadratic"),
  expr_sine      = c(v, shape = "sine"),
  expr_bump      = c(v, shape = "bump"))
sim <- simulate_schint(geno, genes = spec, cells = c(20, 40), seed = 34)
```

`sim$cell` has one row per cell. The columns are the expression of each
simulated gene (`expr_linear`, `expr_quadratic`, `expr_sine`,
`expr_bump`), the donor ID (`donor`, matching the row names of `geno`),
the cell state (`state`) and covariates.

``` r

cols <- c("donor", "state", names(spec))
head(sim$cell[, cols], 3)
#>   donor      state expr_linear expr_quadratic expr_sine expr_bump
#> 1  D001  1.2776418    2.254439      0.4486335 0.3976001 0.7789614
#> 2  D001  0.7901535   -0.378477      1.6195336 1.8443665 0.5808204
#> 3  D001 -0.3863228    1.032642      0.2144446 0.3814444 0.5049110
```

## Fit

``` r

covs <- c("pc1", "pc2", "age", "sex", "batch")
fit <- schint_cell(data = sim$cell, y = "expr_quadratic", id = "donor",
                   geno = geno, context = "state", covariates = covs,
                   nonlinear = "auto", jackknife = TRUE, n_blocks = 40)
fit
#> scHINT model: 11825 observations, 400 donors, 1 GRM
#> 
#> Variance components (variance on the standardized-expression scale):
#>             term variance      h2      se   se_h2
#>                G  0.21100 0.41300 0.05330 0.10400
#>       GxC_linear  0.00119 0.00233 0.00637 0.01250
#>    GxC_nonlinear  0.15400 0.30200 0.02900 0.04560
#>              GxC  0.15500 0.30400 0.02910 0.04470
#>          G_total  0.36600 0.71700 0.05150 0.08480
#>                I  0.08410 0.16500 0.04030 0.07780
#>          context  0.00800 0.01560 0.00310 0.00628
#>        covariate  0.05260 0.10300 0.01480 0.02960
#>  total_explained  0.51100      NA 0.03630      NA
#> 
#> Non-linear kernel: poly5 (auto: smallest HE loss)
#> Non-linear share of G×Cell-State: 0.992 (SE 0.0407)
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
#> 1  poly3 0.9988536  FALSE
#> 2  poly5 0.9988531   TRUE
#> 3    rbf 0.9989625  FALSE
#> 4 rbf0.3 0.9990347  FALSE
#> 5 rbf0.5 0.9990166  FALSE
#> 6 rbf0.8 0.9989821  FALSE
#> 7  sp0.1 0.9989875  FALSE
#> 8    sp1 0.9989647  FALSE
```

The jackknife is run for the chosen kernel only, so its standard errors
are conditional on that choice.

## Four shapes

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
#>             gene kernel linear se_linear nonlinear se_nonlinear share
#> 1    expr_linear  sp0.1 0.1493    0.0312    0.0053       0.0055 0.034
#> 2 expr_quadratic  poly5 0.0012    0.0064    0.1541       0.0290 0.992
#> 3      expr_sine  poly5 0.0722    0.0135    0.0779       0.0148 0.519
#> 4      expr_bump  sp0.1 0.0282    0.0074    0.1190       0.0224 0.808
```

![](tutorial-nonlinear_files/figure-html/plot-1.png)

Each estimate is close to the truth in the table above (whiskers: ±2
jackknife SE). The linear gene has all its G×Cell-State variance in the
linear part and the quadratic gene in the non-linear part. The sine and
the bump are partly correlated with the linear term, so they are split,
the bump mostly non-linear. Without the non-linear kernel the quadratic
gene would show **no** G×Cell-State heritability at all:

``` r

fit_lin <- schint_cell(data = sim$cell, y = "expr_quadratic", id = "donor",
                       geno = geno, context = "state", covariates = covs,
                       jackknife = TRUE, n_blocks = 40)
subset(fit_lin$summary,
       term %in% c("G", "GxC"), select = c(term, variance, se))
#>   term    variance          se
#> 1    G 0.211012587 0.053251799
#> 2  GxC 0.009993449 0.006318464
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
#>              term    variance
#> 1               G 0.210979809
#> 2      GxC_linear 0.001156464
#> 3   GxC_nonlinear 0.153994568
#> 4             GxC 0.155151032
#> 5         G_total 0.366130840
#> 6               I 0.084087725
#> 7         context 0.008577055
#> 8       covariate 0.052637527
#> 9 total_explained 0.511433147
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
