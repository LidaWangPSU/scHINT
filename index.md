# scHINT

Gusev Lab · Dana-Farber Cancer Institute

Single-cell gene expression **H**eritability with gene-by-cell-context
**INT**eractions

Estimate how much of a gene’s expression is genetic, and how much of
that genetic effect changes with cell state, cell type or perturbation,
directly from single-cell data.

[Get started](https://LidaWangPSU.github.io/scHINT/articles/scHINT.md)
[The model](https://LidaWangPSU.github.io/scHINT/articles/model.md)
[GitHub](https://github.com/LidaWangPSU/scHINT)

[![scHINT overview: cis-SNP genotypes and cell-state embedding give an
individual GRM and a cell-state relationship matrix; the single-cell
expression model decomposes variance into genetic, G×cell-state,
cell-state, individual and residual components; sufficient statistics
are accumulated instead of all cell
pairs.](schint-overview.png)](https://LidaWangPSU.github.io/scHINT/schint-overview.png)

[schint_cell()](https://LidaWangPSU.github.io/scHINT/articles/tutorial-cell-state.md)

### G×Cell-State

Main genetic and genotype × cell-state heritability from single-cell
expression of one cell type.

[schint_sample()](https://LidaWangPSU.github.io/scHINT/articles/tutorial-cell-type.md)

### G×Cell-Type

Cell-type-shared and cell-type-specific genetic variance from donor ×
cell-type pseudobulk.

[schint_pert()](https://LidaWangPSU.github.io/scHINT/articles/tutorial-perturbation.md)

### Perturbation × context

Perturbation and perturbation × cell-state / cell-type variance in
perturb-seq screens.

## 1. Introduction

**scHINT** (single-cell gene expression **H**eritability with
gene-by-cell-context **INT**eractions) quantifies how much of the
variation in a gene’s expression is explained by genetics, and how much
of that genetic effect **depends on the cellular context**. Most
expression-QTL and heritability analyses use pseudobulk profiles, which
average over cells and so cannot see genetic effects that change along a
continuous cell state. scHINT works directly on single-cell data.

**The main model is the cell-level G×Cell-State heritability model**
([`schint_cell()`](https://LidaWangPSU.github.io/scHINT/reference/schint_cell.md)):
for each gene, the variance of single-cell expression is partitioned
into

- a **main genetic** component (G), shared by all cells,
- a **G×Cell-State** component: genetic effects that vary continuously
  along cell-state axes such as principal components or pseudotime,
- a donor (individual) component, cell-state and covariate components,
  and cell-level noise.

Estimation is a Haseman-Elston (HE) regression on pairs of cells that is
assembled from donor-level sufficient statistics, so it scales to
millions of cells, and standard errors come from a donor-block jackknife
at almost no extra cost.

The same framework extends to other contexts:

| model | function | what it estimates |
|----|----|----|
| **G×Cell-State** (cell level) | [`schint_cell()`](https://LidaWangPSU.github.io/scHINT/reference/schint_cell.md) | main genetic and genotype × cell-state heritability from single-cell data |
| **G×Cell-Type** (pseudobulk) | [`schint_sample()`](https://LidaWangPSU.github.io/scHINT/reference/schint_sample.md) | cell-type-shared and cell-type-specific genetic variance from donor × cell-type expression |
| **Perturbation × context** | [`schint_pert()`](https://LidaWangPSU.github.io/scHINT/reference/schint_pert.md) | perturbation and perturbation × cell-state (or cell-type) variance in perturb-seq screens |

## 2. Models

Full derivations, including the sufficient-statistics algorithm and the
jackknife, are on the [Model
page](https://LidaWangPSU.github.io/scHINT/articles/model.html).

### 2.1 G×Cell-State heritability (cell level)

For a gene, let \\y\_{im}\\ be the normalized expression in cell \\m\\
(\\m=1,\dots,M_i\\) of individual \\i\\ (\\i=1,\dots,n\\),
\\g_i\in\mathbb{R}^p\\ the standardized cis-genotypes (variants within
±500 kb of the gene), \\c\_{im}\in\mathbb{R}^K\\ the cell-state features
(e.g. the leading within-cell-type principal components) and \\o\_{im}\\
further covariates:

\\ y\_{im}=g_i^\top\beta+(g_i\otimes
c\_{im})^\top\gamma+c\_{im}^\top\alpha+o\_{im}^\top\eta+e_i+\varepsilon\_{im},
\\

\\ \beta\sim N\\\left(0,\sigma_G^2p^{-1}I_p\right),\quad \gamma_k\sim
N\\\left(0,\sigma\_{G\times C,k}^2p^{-1}I_p\right),\quad e_i\sim
N(0,\sigma_I^2),\quad \varepsilon\_{im}\sim N(0,\sigma\_\varepsilon^2).
\\

\\\sigma_G^2\\ is the contribution of main cis-genetic effects and
\\\sigma\_{G\times C,k}^2\\ that of genetic effects varying along
cell-state axis \\k\\. With \\K^G\_{ij}=g_i^\top g_j/p\\ the cis-GRM,
the expected product of two different cells is

\\ \mathbb{E}(y\_{im}y\_{jn})=\sigma_G^2K^G\_{ij}+\sum\_{k=1}^{K\_{\rm
int}}\sigma\_{G\times C,k}^2K^G\_{ij}c\_{imk}c\_{jnk} +\sigma_I^2\mathbf
1(i=j)+\sum\_{k=1}^{K}\sigma\_{C,k}^2c\_{imk}c\_{jnk}+\sum\_{l=1}^{L}\sigma\_{O,l}^2o\_{iml}o\_{jnl}.
\\

scHINT regresses \\y\_{im}y\_{jn}\\ on these kernels. The baseline model

\\ y\_{im}y\_{jn}\sim 1+K^G\_{ij}+\mathbf
1(i=j)+\sum\_{k=1}^{K}c\_{imk}c\_{jnk}+\sum\_{l=1}^{L}o\_{iml}o\_{jnl}
\\

estimates the main genetic component, and the interaction model adds
\\\sum\_{k=1}^{K\_{\rm int}}K^G\_{ij}c\_{imk}c\_{jnk}\\; the
coefficients of \\K^G\_{ij}\\ and \\K^G\_{ij}c\_{imk}c\_{jnk}\\ are
\\\hat\sigma_G^2\\ and \\\hat\sigma\_{G\times C,k}^2\\, and
\\\hat\sigma\_{G\times C}^2=\sum_k\hat\sigma\_{G\times C,k}^2\\. To make
the estimates comparable to population-level heritability, which is not
diluted by cell-level noise, heritability can be defined with the
cell-level residual removed from the denominator:

\\ h_G^2=\frac{\sigma_G^2}{\sigma_G^2+\sigma\_{G\times
C}^2+\sigma_C^2+\sigma_o^2+\sigma_I^2},\qquad h\_{G\times
C}^2=\frac{\sigma\_{G\times C}^2}{\sigma_G^2+\sigma\_{G\times
C}^2+\sigma_C^2+\sigma_o^2+\sigma_I^2}. \\

A list of GRMs (e.g. MAF bins) gives one \\\sigma_G^2\\ and one
\\\sigma\_{G\times C}^2\\ per GRM.

### 2.2 G×Cell-Type heritability (pseudobulk)

For the pseudobulk expression \\y\_{it}\\ of individual \\i\\ in cell
type \\t=1,\dots,T\\:

\\
y\_{it}=g_i^\top\beta+g_i^\top\gamma_t+\alpha_t+o\_{it}^\top\eta+e_i+\varepsilon\_{it},
\\

\\ \beta\sim N\\\left(0,\sigma_G^2p^{-1}I_p\right),\quad \gamma_t\sim
N\\\left(0,\sigma\_{G\times CT}^2p^{-1}I_p\right),\quad \alpha_t\sim
N(0,\sigma_T^2),\quad e_i\sim N(0,\sigma_I^2), \\

where \\\beta\\ is the genetic effect shared across cell types,
\\\gamma_t\\ the cell-type-specific deviation, \\\alpha_t\\ the
cell-type mean and \\e_i\\ a donor effect shared across cell types. For
two observations \\(i,s)\neq(j,t)\\

\\ \mathbb{E}(y\_{is}y\_{jt})=\sigma_G^2K^G\_{ij}+\sigma\_{G\times
CT}^2K^G\_{ij}\mathbf 1(s=t) +\sigma\_{CT}^2\mathbf
1(s=t)+\sigma_I^2\mathbf 1(i=j), \\

and the HE regression uses the kernels \\K^G\_{ij}\\, \\K^G\_{ij}\mathbf
1(s=t)\\, \\\mathbf 1(s=t)\\ and \\\mathbf 1(i=j)\\ (plus covariate
kernels). \\\sigma_G^2\\ is genetic variance shared across cell types
and \\\sigma\_{G\times CT}^2\\ is cell-type-specific genetic variance.

### 2.3 Perturbation × context heritability

For a gene, let \\p_m\\ be the perturbation of cell \\m\\ and
\\c_m\in\mathbb{R}^K\\ its standardized cell-state features:

\\
y_m=b\_{p_m}+\sum\_{k=1}^{K}c\_{mk}\alpha_k+\sum\_{k=1}^{K}c\_{mk}u\_{p_mk}+\varepsilon_m,
\\

\\ b\_{p}\sim N(0,\sigma_P^2),\quad \alpha_k\sim N(0,\sigma\_{{\rm
PC},k}^2),\quad u\_{pk}\sim N(0,\sigma\_{P\times{\rm PC},k}^2),\quad
\varepsilon_m\sim N(0,\sigma\_\varepsilon^2). \\

\\\sigma_P^2\\ is perturbation-associated variation shared across cell
states and \\\sigma\_{P\times{\rm PC},k}^2\\ the variance of the
perturbation response along axis \\k\\. For two cells \\m\neq n\\ the HE
regression is

\\ y_my_n\sim 1+\mathbf 1(p_m=p_n)+\sum\_{k=1}^{K}c\_{mk}c\_{nk}+\mathbf
1(p_m=p_n)\sum\_{k=1}^{K}c\_{mk}c\_{nk}. \\

With a categorical context (cell type) \\c\_{mk}c\_{nk}\\ is replaced by
\\\mathbf 1(t_m=t_n)\\. Because genes measured in the same cells share
their pair predictors, the design cross-products are computed once for
all genes.

## 3. Install

``` r

install.packages("remotes")
remotes::install_github("LidaWangPSU/scHINT")
```

scHINT needs only base R. (`BEDMatrix` is optional, to read PLINK files
with
[`read_plink()`](https://LidaWangPSU.github.io/scHINT/reference/read_plink.md).)
The examples below use the simulated data shipped with the package:

``` r

data(schint_example)        # genotypes + cell-level and sample-level expression
ex <- schint_example
```

## 4. Usage

### 4.1 G×Cell-State heritability: `schint_cell()`

**Input**

- `data` – one row per cell (of one cell type) with expression, donor
  ID, cell-state variables and covariates.
- `y`, `id` – names of the expression and donor-ID columns.
- `geno` – donors × cis-SNPs dosage matrix (row names = donor IDs); one
  GRM is built from all SNPs. **Or** `grm` – a pre-computed GRM, or a
  list of GRMs for a multi-GRM model.
- `context` – cell-state column(s) that interact with genetics (numeric
  = continuous, factor = categorical).
- `covariates` – other covariates (main effects only).
  `jackknife = TRUE` for standard errors.

``` r

head(ex$cell[, c("donor", "state", "pc1", "pc2", "age", "sex", "batch", "GENE_A")], 3)
#>   donor       state        pc1        pc2 age sex batch     GENE_A
#> 1  D001 -0.34413687 -0.6334822 0.02127604  63   F    B1 -1.1423329
#> 2  D001  0.04947898 -0.7615181 0.84821092  63   F    B1 -0.3653666
#> 3  D001 -0.84762422  1.2939331 0.24429519  63   F    B1  0.7018750
dim(ex$geno)
#> [1] 400 250
```

**Example**

``` r

fit <- schint_cell(ex$cell, y = "GENE_A", id = "donor", geno = ex$geno,
                   context = "state",
                   covariates = c("pc1", "pc2", "age", "sex", "batch"),
                   jackknife = TRUE, n_blocks = 50)
fit
#> scHINT model: 12000 observations, 400 donors, 1 GRM
#> 
#> Variance components (variance on the standardized-expression scale):
#>             term variance     h2      se   se_h2
#>                G  0.20500 0.4140 0.04700 0.08190
#>              GxC  0.16300 0.3290 0.03890 0.04980
#>          G_total  0.36900 0.7430 0.06680 0.07080
#>                I  0.07670 0.1550 0.03580 0.07430
#>          context  0.00704 0.0142 0.00331 0.00617
#>        covariate  0.04360 0.0879 0.01130 0.02600
#>  total_explained  0.49600     NA 0.06100      NA
#> 
#> Standard errors: jackknife over 50 donor blocks
```

**Output** – `fit$summary` (grouped components) and `fit$coefficients`
(one row per regression term): `G` main genetic variance, `GxC`
G×Cell-State variance, `G_total = G + GxC`, `I` donor, `context` and
`covariate` components; `h2` population-level heritability (residual
removed from the denominator); jackknife `se*` columns. Several GRMs and
several context variables add per-GRM and per-variable rows.

``` r

# several GRMs: e.g. cis SNPs split into three MAF bins, and two cell-state axes
grms <- lapply(split_snps(ex$geno, 3, by = "maf"), make_grm)
schint_cell(ex$cell, "GENE_A", "donor", grm = grms,
            context = c("state", "subtype"), covariates = c("pc1", "pc2"))$summary[, 1:3]
#>               term    variance          h2
#> 1                G  0.21304077  0.42379040
#> 2                1  0.06190295  0.12314016
#> 3                2  0.05429398  0.10800405
#> 4                3  0.09684385  0.19264619
#> 5              GxC  0.15004511  0.29847656
#> 6              1:C  0.05324709  0.10592154
#> 7              2:C  0.04827433  0.09602949
#> 8              3:C  0.04852369  0.09652553
#> 9          G_total  0.36308588  0.72226696
#> 10       GxC:state  0.16876151  0.33570806
#> 11     GxC:subtype -0.01871639 -0.03723150
#> 12               I  0.09303695  0.18507333
#> 13         context  0.02630493  0.05232697
#> 14       covariate  0.02027540  0.04033274
#> 15 total_explained  0.50270316          NA
```

### 4.2 G×Cell-Type heritability (pseudobulk): `schint_sample()`

**Input** – `data` with one row per donor × cell type (expression, donor
ID, cell-type column, optional covariates); the same genetic input as
above; `celltype` names the cell-type column.

``` r

head(ex$sample[, c("donor", "celltype", "age", "sex", "GENE_A")], 3)
#>   donor celltype age sex     GENE_A
#> 1  D001      CT1  63   F -1.2743896
#> 2  D001      CT2  63   F -0.4401739
#> 3  D001      CT3  63   F -2.2811747
```

**Example**

``` r

fs <- schint_sample(ex$sample, y = "GENE_A", id = "donor", celltype = "celltype",
                    geno = ex$geno, covariates = c("age", "sex"), jackknife = TRUE)
fs
#> scHINT model: 2000 observations, 400 donors, 1 GRM
#> 
#> Variance components (variance on the standardized-expression scale):
#>             term variance     se
#>                G   0.1020 0.0237
#>              GxC   0.0566 0.0206
#>          G_total   0.1580 0.0295
#>                I   0.0228 0.0199
#>          context   0.7320 0.0216
#>        covariate   0.0278 0.0103
#>  total_explained   0.9410 0.0362
#> 
#> Standard errors: jackknife over 400 donor blocks
```

**Output** – same structure as above: `G` is genetic variance shared
across cell types, `GxC` the cell-type-specific genetic variance, `I`
the donor component shared across cell types, `context` the cell-type
mean variance. Pseudobulk variances are already at the population level,
so there is no `h2` column. `gxc = FALSE` fits shared genetics only;
`cat_mode = "per_level"` estimates a genetic variance for each cell
type.

### 4.3 Perturbation × context heritability: `schint_pert()`

**Input** – `data` with one row per cell, one or several expression
columns (`y`), the `perturb` column, `context` (one cell-state or
cell-type column), `covariates`, `control` labels to drop (e.g. `"NT"`).

``` r

data(schint_pert_example)
head(schint_pert_example[, c("perturb", "celltype", "state", "GENE_A")], 3)
#>   perturb celltype     state     GENE_A
#> 1  PERT01      CT2 1.1188078 0.07107567
#> 2  PERT01      CT3 1.1119961 0.14960499
#> 3  PERT01      CT1 0.4430754 0.38410583
```

**Example**

``` r

# perturbation x cell state (P x CS)
fp_cs <- schint_pert(schint_pert_example, y = c("GENE_A", "GENE_B"), perturb = "perturb",
                     context = "state", covariates = c("pc1", "pc2"),
                     control = "NT", jackknife = TRUE)
fp_cs
#> scHINT perturbation model: 3470 cells, 60 perturbations, 2 genes
#> 
#>    gene            term  variance       se
#>  GENE_A               P  0.031500 0.008370
#>  GENE_A             PxC  0.051100 0.014700
#>  GENE_A         P_total  0.082600 0.018600
#>  GENE_A         context -0.000834 0.001570
#>  GENE_A       covariate  0.040500 0.006170
#>  GENE_A total_explained  0.122000 0.018400
#>  GENE_B               P  0.053900 0.015700
#>  GENE_B             PxC -0.001590 0.002810
#>  GENE_B         P_total  0.052300 0.015400
#>  GENE_B         context  0.000292 0.000765
#>  GENE_B       covariate  0.056100 0.008320
#>  GENE_B total_explained  0.109000 0.018300
#> 
#> Standard errors: jackknife over 60 perturbation blocks

# perturbation x cell type (P x CT)
fp_ct <- schint_pert(schint_pert_example, y = c("GENE_A", "GENE_B"), perturb = "perturb",
                     context = "celltype", covariates = c("pc1", "pc2"),
                     control = "NT", jackknife = TRUE)
fp_ct
#> scHINT perturbation model: 3470 cells, 60 perturbations, 2 genes
#> 
#>    gene            term variance      se
#>  GENE_A               P   0.0235 0.00856
#>  GENE_A             PxC   0.0210 0.01210
#>  GENE_A         P_total   0.0445 0.01250
#>  GENE_A         context   0.1030 0.01320
#>  GENE_A       covariate   0.0405 0.00617
#>  GENE_A total_explained   0.1880 0.01860
#>  GENE_B               P   0.0437 0.01510
#>  GENE_B             PxC   0.0267 0.01240
#>  GENE_B         P_total   0.0705 0.01940
#>  GENE_B         context   0.0689 0.01300
#>  GENE_B       covariate   0.0561 0.00832
#>  GENE_B total_explained   0.1950 0.02560
#> 
#> Standard errors: jackknife over 60 perturbation blocks
```

**Output** – long-format `summary` / `coefficients` tables with one
block per gene: `P` perturbation variance shared across contexts, `PxC`
perturbation × context variance (cell state or cell type, one at a time)
and `P_total = P + PxC`.

### More

[Users
manual](https://LidaWangPSU.github.io/scHINT/articles/users-manual.html)
· [Input formats and
outputs](https://LidaWangPSU.github.io/scHINT/articles/inputs-outputs.html)
·
[Tutorials](https://LidaWangPSU.github.io/scHINT/articles/tutorial-cell-state.html)
·
[Troubleshooting](https://LidaWangPSU.github.io/scHINT/articles/troubleshooting.html)

**Citation.** Wang L, Fadil C, Wang L, Van Dyke K, Gusev A. *Single-cell
gene expression heritability informed by gene × cell-context
interactions.* *medRxiv* (2026).
[doi:10.64898/2026.11.23.26368758](https://www.medrxiv.org/content/10.64898/2026.11.23.26368758v1)
