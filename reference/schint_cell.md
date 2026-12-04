# Cell-level G×Cell-State heritability model

Haseman-Elston regression on pairs of cells that partitions the variance
of one gene's expression into a main genetic component (\`G\`, one per
GRM), genetic effects that change along a cell-state/context variable
(\`G×context\`), a shared-donor component (\`I\`), context main effects
and other covariates.

## Usage

``` r
schint_cell(
  data,
  y,
  id,
  geno = NULL,
  grm = NULL,
  context = NULL,
  covariates = NULL,
  cat_mode = c("pooled", "per_level"),
  ind_effect = TRUE,
  context_main = TRUE,
  nonlinear = "none",
  n_features = 8L,
  degree = 3L,
  bandwidth = NULL,
  jackknife = FALSE,
  n_blocks = NULL,
  scale_x = TRUE,
  seed = 1
)
```

## Arguments

- data:

  Data frame with one row per cell.

- y:

  Name of the (numeric) expression column.

- id:

  Name of the donor ID column. IDs must match the row names of
  \`geno\`/\`grm\`.

- geno:

  Donors x SNPs dosage matrix of the cis SNPs, with donor IDs as row
  names; a single GRM is built from all SNPs. Give either \`geno\` or
  \`grm\`.

- grm:

  A pre-computed donor x donor GRM with donor IDs as dimnames, or a
  (named) list of GRMs for a multi-GRM model (one main genetic and one
  genotype-by-context component per GRM).

- context:

  Character vector of column names used as the cell context that
  interacts with genetics. Numeric columns are continuous contexts (e.g.
  a pseudotime or PC); factor/character columns are categorical.
  \`NULL\` fits a model without genotype-by-context terms.

- covariates:

  Character vector of other covariates (main effects only). Variables
  also listed in \`context\` are not duplicated.

- cat_mode:

  For categorical variables in \`context\`: \`"pooled"\` fits one shared
  component (pairs from the same level) and \`"per_level"\` fits one per
  level.

- ind_effect:

  Include the shared-donor component \`I\` (default \`TRUE\`).

- context_main:

  Include main-effect components for each context variable (default
  \`TRUE\`).

- nonlinear:

  Non-linear cell-state kernel added to the linear G×Cell-State term
  (under development): \`"none"\` (default, linear only); \`"rbf"\`
  (Gaussian kernel on the joint continuous context, low-rank Nyström
  approximation, bandwidth \`bandwidth\`); \`"poly"\` (additive
  orthogonal polynomials of order 2 to \`degree\` per continuous context
  variable); \`"sp"\` (saturating-pathways arcsin kernel, Weissbrod et
  al. 2016, theta = 1); or \`"auto"\`, which fits the eight kernels
  \`"poly3"\`, \`"poly5"\`, \`"rbf"\`, \`"rbf0.3"\`, \`"rbf0.5"\`,
  \`"rbf0.8"\`, \`"sp0.1"\`, \`"sp1"\` and keeps the one with the
  smallest HE loss (\`fit\$nonlinear\$kernel\`, all losses in
  \`fit\$nonlinear\$candidates\`; jackknife SEs are conditional on the
  chosen kernel). Each of the eight can also be given directly
  (\`"poly5"\`: orders 2-5, \`"rbf0.5"\`: bandwidth 0.5, \`"sp0.1"\`:
  theta 0.1). The non-linear features are orthogonal to the linear term,
  so \`GxC_linear\` and \`GxC_nonlinear\` partition the G×Cell-State
  variance; \`fit\$nonlinear\$share\` is the non-linear share
  (undefined, \`NA\`, when the total is not positive).

- n_features:

  Rank of the Nyström feature expansion for the RBF and SP kernels
  (default 8).

- degree:

  Highest polynomial order for \`nonlinear = "poly"\` (default 3).

- bandwidth:

  RBF length scale in standard-deviation units of the standardized
  context (default: median pairwise distance).

- jackknife:

  If \`TRUE\`, delete-donor-block jackknife standard errors.

- n_blocks:

  Number of jackknife blocks over donors (default: one per donor).

- scale_x:

  Standardize continuous context and covariates (default \`TRUE\`).
  Expression \`y\` is always standardized to mean 0 and variance 1, so
  variance components are on the scale of standardized expression.

- seed:

  Seed for assigning donors to jackknife blocks.

## Value

An object of class \`"schint"\` with \`coefficients\`, \`summary\`
(grouped variance components), the jackknife replicates and the
sufficient statistics \`XtX\`, \`Xty\`.

## Details

For a pair of cells \`a\`, \`b\` from donors \`i\`, \`j\` the model
regresses \`y_a \* y_b\` on \`1\`, \`GRM\[i,j\]\`, \`1(i == j)\`, \`u_a
\* u_b\` (context and covariate main effects) and \`GRM\[i,j\] \* u_a \*
u_b\` (genotype-by-context). The estimate for each component is its
variance contribution when \`y\` and the covariates are standardized.

## Examples

``` r
data(schint_example)
d <- schint_example$cell
fit <- schint_cell(d, y = "GENE_A", id = "donor",
                   geno = schint_example$geno,
                   context = "state", covariates = c("pc1", "pc2", "age", "sex", "batch"))
fit
#> scHINT model: 12000 observations, 400 donors, 1 GRM
#> 
#> Variance components (variance on the standardized-expression scale):
#>             term variance     h2
#>                G  0.20500 0.4140
#>              GxC  0.16300 0.3290
#>          G_total  0.36900 0.7430
#>                I  0.07670 0.1550
#>          context  0.00704 0.0142
#>        covariate  0.04360 0.0879
#>  total_explained  0.49600     NA
```
