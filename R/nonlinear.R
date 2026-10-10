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

# Gaussian (RBF) kernel on the joint, standardized continuous context, via a Nystrom
# expansion on k-means landmarks truncated to `rank` eigen-directions.
.rbf_features <- function(C, rank, bandwidth, seed) {
  N <- nrow(C)
  if (!is.null(seed)) set.seed(seed)
  m <- min(max(2L * rank, 20L), N)
  sub <- if (N > 20000L) sample.int(N, 20000L) else seq_len(N)
  centers <- tryCatch(suppressWarnings(stats::kmeans(C[sub, , drop = FALSE], m, iter.max = 30L, algorithm = "Lloyd")$centers),
                      error = function(e) C[sample.int(N, m), , drop = FALSE])
  if (is.null(bandwidth)) {                          # median heuristic on random pairs
    ii <- sample.int(N, min(N, 2000L))
    jj <- sample.int(N, min(N, 2000L))
    d <- sqrt(rowSums((C[ii, , drop = FALSE] - C[jj, , drop = FALSE])^2))
    bandwidth <- stats::median(d[d > 0])
  }
  Kmm <- exp(-.sqdist(centers, centers) / (2 * bandwidth^2))
  eg <- eigen(Kmm, symmetric = TRUE)
  r <- min(rank, sum(eg$values > 1e-8 * eg$values[1]))
  Knm <- exp(-.sqdist(C, centers) / (2 * bandwidth^2))
  Phi <- Knm %*% eg$vectors[, seq_len(r), drop = FALSE] %*% diag(1 / sqrt(eg$values[seq_len(r)]), r)
  list(Phi = Phi, bandwidth = bandwidth)
}

# Build the non-linear terms for the continuous variables in `context`.
# Returns a list of terms (name, U, var) and the bandwidth used (RBF).
.nonlinear_terms <- function(data, context, type, n_features, degree, bandwidth, seed) {
  cvars <- context[vapply(context, function(v) is.numeric(data[[v]]), TRUE)]
  if (!length(cvars)) {
    stop("`nonlinear` needs at least one continuous (numeric) variable in `context`.", call. = FALSE)
  }
  C <- scale(as.matrix(data[, cvars, drop = FALSE]))
  N <- nrow(C)
  out <- list()
  bw <- NULL
  if (type == "poly") {
    if (degree < 2L) stop("`degree` must be at least 2.", call. = FALSE)
    for (v in cvars) {
      P <- stats::poly(as.numeric(C[, v]), degree = degree)      # orthonormal, orthogonal to 1
      for (k in 2:degree) {                                      # order 1 is the linear term
        out[[paste0(v, "^", k)]] <- list(name = paste0(v, "^", k),
                                         U = matrix(P[, k] * sqrt(N), ncol = 1L), var = v)
      }
    }
  } else {
    rb <- .rbf_features(C, n_features, bandwidth, seed)
    bw <- rb$bandwidth
    out[["rbf"]] <- list(name = "rbf", U = .make_nonlinear(rb$Phi, C),
                         var = paste(cvars, collapse = "+"))
  }
  list(terms = out, bandwidth = bw)
}
