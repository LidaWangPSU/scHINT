# Non-linear cell-state kernels --------------------------------------------------
#
# A kernel k(c_a, c_b) on cell state is represented by a low-rank feature map
# Phi (N x r) with k(a, b) ~ sum_q Phi[a, q] Phi[b, q]. The engine then handles
# G x k(c_a, c_b) exactly like any other component (see engine.R). The features are
#   * centred (no constant part, which would be confounded with the main genetic term),
#   * made orthogonal to the linear span of the cell-state variables, so the component
#     measures only the NON-linear part of the cell-state dependence, and
#   * scaled so that the mean diagonal of the kernel is 1 (variance components are then
#     on the same scale as the linear G x C terms).
#
# Kernels (`nonlinear` / internal kernel codes):
#   "poly"  orthonormal polynomials, orders 2..degree     ("poly3", "poly5": fixed degree)
#   "rbf"   Gaussian kernel, median-distance bandwidth     ("rbf0.3" etc.: fixed bandwidth)
#   "sp"    saturating-pathways (arcsin) kernel, theta 1   ("sp0.1", "sp1": fixed theta)
#           (Weissbrod et al. 2016)
#   "auto"  every kernel in .AUTO_KERNELS; keeps the one with the smallest HE loss

.AUTO_KERNELS <- c("poly3", "poly5", "rbf", "rbf0.3", "rbf0.5", "rbf0.8", "sp0.1", "sp1")

# Orthogonalize Phi against the (centred) linear cell-state variables C and rescale.
.make_nonlinear <- function(Phi, C) {
  Phi <- scale(Phi, center = TRUE, scale = FALSE)
  C0 <- scale(C, center = TRUE, scale = FALSE)
  Phi <- Phi - C0 %*% solve(crossprod(C0), crossprod(C0, Phi))
  s <- mean(rowSums(Phi^2))
  if (!is.finite(s) || s <= 1e-12) stop("The non-linear kernel has no variation beyond the linear term.", call. = FALSE)
  Phi / sqrt(s)
}

.sqdist <- function(A, B) {
  pmax(outer(rowSums(A^2), rowSums(B^2), "+") - 2 * tcrossprod(A, B), 0)
}

# Kernel functions on the standardized joint context (A, B: cells x variables).
.k_rbf <- function(l) function(A, B) exp(-.sqdist(A, B) / (2 * l^2))
.k_sp <- function(theta, b = 1) function(A, B) {
  u <- b^2 + tcrossprod(A, B)
  na <- theta + b^2 + rowSums(A^2)
  nb <- theta + b^2 + rowSums(B^2)
  (2 / pi) * asin(pmin(pmax(u / sqrt(outer(na, nb)), -1), 1))
}

# Median distance between random pairs of cells (default RBF bandwidth).
.median_bw <- function(C, seed) {
  N <- nrow(C)
  if (!is.null(seed)) set.seed(seed)
  ii <- sample.int(N, min(N, 2000L))
  jj <- sample.int(N, min(N, 2000L))
  d <- sqrt(rowSums((C[ii, , drop = FALSE] - C[jj, , drop = FALSE])^2))
  stats::median(d[d > 0])
}

# Nystrom features of any kernel on k-means landmarks, truncated to `rank` eigen-directions.
.kfeat <- function(C, kfun, rank, seed) {
  N <- nrow(C)
  if (!is.null(seed)) set.seed(seed)
  m <- min(max(2L * rank, 20L), N)
  sub <- if (N > 20000L) sample.int(N, 20000L) else seq_len(N)
  centers <- tryCatch(suppressWarnings(stats::kmeans(C[sub, , drop = FALSE], m, iter.max = 30L, algorithm = "Lloyd")$centers),
                      error = function(e) C[sample.int(N, m), , drop = FALSE])
  eg <- eigen(kfun(centers, centers), symmetric = TRUE)
  r <- min(rank, sum(eg$values > 1e-8 * eg$values[1]))
  kfun(C, centers) %*% eg$vectors[, seq_len(r), drop = FALSE] %*% diag(1 / sqrt(eg$values[seq_len(r)]), r)
}

# Map a user option to a kernel code: "poly" -> "poly<degree>", "sp" -> "sp1".
.kernel_code <- function(type, degree) {
  switch(type, poly = paste0("poly", degree), sp = "sp1", type)
}

# Build the non-linear terms of one kernel code for the continuous variables in `context`.
# Returns a list of terms (name, U, var) and the bandwidth used (RBF kernels).
.nonlinear_terms <- function(data, context, type, n_features, degree, bandwidth, seed) {
  cvars <- context[vapply(context, function(v) is.numeric(data[[v]]), TRUE)]
  if (!length(cvars)) {
    stop("`nonlinear` needs at least one continuous (numeric) variable in `context`.", call. = FALSE)
  }
  C <- scale(as.matrix(data[, cvars, drop = FALSE]))
  N <- nrow(C)
  code <- .kernel_code(type, degree)
  out <- list()
  bw <- NULL
  if (grepl("^poly[0-9]+$", code)) {
    deg <- as.integer(sub("poly", "", code))
    if (deg < 2L) stop("`degree` must be at least 2.", call. = FALSE)
    for (v in cvars) {
      P <- stats::poly(as.numeric(C[, v]), degree = deg)        # orthonormal, orthogonal to 1
      for (k in 2:deg) {                                         # order 1 is the linear term
        ## orthogonal to every continuous context variable, not only to v
        U <- if (length(cvars) > 1L) .make_nonlinear(matrix(P[, k]), C) else matrix(P[, k] * sqrt(N), ncol = 1L)
        out[[paste0(v, "^", k)]] <- list(name = paste0(v, "^", k), U = U, var = v)
      }
    }
  } else {
    if (grepl("^rbf", code)) {
      bw <- if (code == "rbf") (if (is.null(bandwidth)) .median_bw(C, seed) else bandwidth)
            else as.numeric(sub("rbf", "", code))
      kfun <- .k_rbf(bw)
    } else if (grepl("^sp[0-9.]+$", code)) {
      kfun <- .k_sp(as.numeric(sub("sp", "", code)))
    } else {
      stop("Unknown non-linear kernel: ", code, call. = FALSE)
    }
    if (!is.finite(kfun(C[1, , drop = FALSE], C[1, , drop = FALSE]))) stop("Invalid kernel parameter: ", code, call. = FALSE)
    out[[code]] <- list(name = code, U = .make_nonlinear(.kfeat(C, kfun, n_features, seed), C),
                        var = paste(cvars, collapse = "+"))
  }
  list(terms = out, bandwidth = bw, kernel = code)
}
