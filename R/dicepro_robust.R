# DICEPro Robust: B_gi = b_g (W p_i)_g + c_g p'_i + e_gi, with (p_i, p'_i) on the simplex. The platform factors b_g are
# shrunk toward their median beta, c_g is the positive part of the mean residual of the known types, and the relative
# residuals e_gi / Bbar_g get Huber weights.

#' Prepare bulk and reference matrices for DICEPro Robust
#'
#' Keeps the genes present in both matrices (the first row of a duplicated gene name), drops the genes with a zero mean
#' in `B` or a zero sum in `W`, and keeps the `n_genes` genes whose expression varies most across the cell types of
#' `W` (largest standard deviation of `log2(W + 1)`).
#'
#' @param B bulk expression (genes x samples), on the linear scale, with gene names as row names.
#' @param W reference profiles (genes x cell types), on the linear scale, with gene names as row names.
#' @param n_genes number of genes to keep. Default is `1000`.
#'
#' @return A list with `B` and `W`, restricted to the same genes in the same order.
#'
#' @seealso [dicepro_robust()]
#'
#' @examples
#' set.seed(1)
#' W <- matrix(exp(stats::rnorm(300 * 4, 3, 1.2)), 300, 4,
#'             dimnames = list(paste0("gene", 1:300), paste0("type", 1:4)))
#' B <- W[51:300, ] %*% matrix(stats::runif(4 * 6), 4, 6)
#' d <- dicepro_robust_prepare(B, W, n_genes = 200)
#' dim(d$B)
#'
#' @export
dicepro_robust_prepare <- function(B, W, n_genes = 1000) {
  B <- as.matrix(B)
  W <- as.matrix(W)
  if (is.null(rownames(B)) || is.null(rownames(W))) {
    stop("'B' and 'W' need gene names as row names")
  }
  B <- B[!duplicated(rownames(B)), , drop = FALSE]
  W <- W[!duplicated(rownames(W)), , drop = FALSE]
  g <- intersect(rownames(W), rownames(B))
  B <- B[g, , drop = FALSE]
  W <- W[g, , drop = FALSE]
  ok <- rowMeans(B) > 0 & rowSums(W) > 0
  B <- B[ok, , drop = FALSE]
  W <- W[ok, , drop = FALSE]
  if (nrow(W) > n_genes) {
    top <- order(apply(log2(W + 1), 1, stats::sd), decreasing = TRUE)[seq_len(n_genes)]
    B <- B[top, , drop = FALSE]
    W <- W[top, , drop = FALSE]
  }
  return(list(B = B, W = W))
}

#' DICEPro Robust deconvolution
#'
#' Estimates the proportions of the cell types of a reference in bulk samples. Each gene has a platform factor
#' \eqn{b_g}, shrunk toward their median \eqn{\beta}; a residual column holds the average expression that the known
#' types do not explain; and a Huber loss on the relative residuals limits the influence of badly fitted entries.
#'
#' @details
#' The model is \eqn{B_{gi} = b_g W_g p_i + c_g p'_i + \varepsilon_{gi}}, with \eqn{p_i \ge 0}, \eqn{p'_i \ge 0} and
#' \eqn{1^\top p_i + p'_i = 1}, where \eqn{c_g} is the positive part of the mean residual of the known types. The
#' penalty \eqn{(\sigma^2/\tau^2) \sum_g (b_g/\beta - 1)^2} shrinks the platform factors toward their median, with
#' \eqn{\sigma^2} taken from a first fit with free \eqn{b_g}, no column and squared residuals. The main fit starts from
#' this first fit and iterates block updates until the known-type ratios change by less than `tol` over one sweep.
#' The result does not depend on the units of `W`.
#'
#' Only `composition`, the ratios between known types, is meant to be used: the residual share \eqn{p'_i} is not a
#' proportion of missing cells.
#'
#' @param B bulk expression (genes x samples), on the linear scale, every gene with a positive mean.
#' @param W reference profiles (genes x cell types), on the linear scale, with the same genes in the same order as
#'   `B` (see [dicepro_robust_prepare()]).
#' @param tau spread of the platform factors around their median. Default is `1`. `"plugin"` estimates it from the
#'   first fit; `Inf` leaves the platform factors free.
#' @param huber_k Huber constant, in units of the robust scale of the relative residuals. Default is `1.345`; `Inf`
#'   uses squared residuals.
#' @param column logical: should the residual column be fitted? Default is `TRUE`.
#' @param tol stopping tolerance on the largest change of the known-type ratios over one sweep. Default is `1e-6`.
#' @param maxit maximum number of sweeps of each fit. Default is `3000`.
#' @param accel `"none"` (default) or `"squarem"`, to extrapolate the proportions with SQUAREM (Varadhan and Roland,
#'   2008, \doi{10.1111/j.1467-9469.2007.00585.x}).
#'
#' @return A list with:
#' \describe{
#'   \item{`composition`}{the known-type ratios (cell types x samples), each column summing to 1: the output to use.}
#'   \item{`P`}{the fitted \eqn{(p_i, p'_i)} (cell types, then `Unknown` if `column = TRUE`, x samples); the `Unknown`
#'     row is the residual share \eqn{p'_i}, not a proportion of missing cells.}
#'   \item{`b`, `beta`}{the platform factors and their median.}
#'   \item{`column`}{the residual column profile \eqn{c_g}.}
#'   \item{`huber_weights`}{the Huber weights of the last sweep (genes x samples).}
#'   \item{`sigma2`, `tau`}{the noise variance from the first fit, and the spread used.}
#'   \item{`iter`, `converged`}{the number of sweeps of the main fit, and whether it met `tol` within `maxit`.}
#'   \item{`free_converged`}{whether the first fit met `tol` within `maxit`.}
#' }
#'
#' @seealso [dicepro_robust_prepare()]
#'
#' @examples
#' set.seed(1)
#' W <- matrix(exp(stats::rnorm(200 * 4, 3, 1.2)), 200, 4,
#'             dimnames = list(paste0("gene", 1:200), paste0("type", 1:4)))
#' p <- matrix(stats::rgamma(4 * 10, shape = 3), 4, 10)
#' p <- sweep(p, 2, colSums(p), "/")
#' B <- exp(stats::rnorm(200, 0, 0.5)) * (W %*% p) * exp(matrix(stats::rnorm(200 * 10, 0, 0.1), 200, 10))
#' colnames(B) <- paste0("sample", 1:10)
#' fit <- dicepro_robust(B, W)
#' fit$converged
#' round(fit$composition[, 1:3], 3)
#'
#' @export
dicepro_robust <- function(B, W, tau = 1, huber_k = 1.345, column = TRUE, tol = 1e-6, maxit = 3000,
                           accel = c("none", "squarem")) {
  accel <- match.arg(accel)
  B <- as.matrix(B)
  W <- as.matrix(W)
  if (!identical(rownames(B), rownames(W))) {
    stop("'B' and 'W' need the same genes in the same order (see dicepro_robust_prepare())")
  }
  if (anyNA(B) || anyNA(W) || any(B < 0) || any(W < 0)) {
    stop("'B' and 'W' must be non-negative, without missing values")
  }
  if (any(rowMeans(B) <= 0)) {
    stop("every gene needs a positive mean in 'B' (see dicepro_robust_prepare())")
  }
  if (!identical(tau, "plugin") && !(is.numeric(tau) && length(tau) == 1 && tau > 0)) {
    stop("'tau' must be a positive number, Inf or \"plugin\"")
  }
  if (!(is.numeric(huber_k) && length(huber_k) == 1 && huber_k > 0)) {
    stop("'huber_k' must be a positive number or Inf")
  }
  if (is.null(colnames(W))) {
    colnames(W) <- paste0("type", seq_len(ncol(W)))
  }
  if (is.null(colnames(B))) {
    colnames(B) <- paste0("sample", seq_len(ncol(B)))
  }
  # normalized NNLS proportions: the start of both fits
  P0 <- matrix(vapply(seq_len(ncol(B)), FUN = function(i) {
    x <- nnls::nnls(W, B[, i])$x
    if (sum(x) <= 0) {
      return(rep(1 / ncol(W), ncol(W)))
    }
    return(x / sum(x))
  }, numeric(ncol(W))), ncol(W), dimnames = list(colnames(W), colnames(B)))
  free <- dicepro_robust_fit(B, W, P0, column = FALSE, tau = Inf, huber_k = Inf, maxit = maxit, tol = tol,
                             accel = accel)
  sigma2 <- sum((B - free$b * (W %*% free$P))^2 / rowMeans(B)^2) / length(B)
  if (identical(tau, "plugin")) {
    A <- W %*% free$P
    beta0 <- stats::median(free$b)
    v <- sigma2 / (beta0^2 * pmax(rowSums(A^2 / rowMeans(B)^2), 1e-300))
    tau <- sqrt(max(stats::mad(free$b / beta0)^2 - stats::median(v), 1e-4))
  }
  fit <- dicepro_robust_fit(B, W, P0, column = column, tau = tau, sigma2 = sigma2, huber_k = huber_k, maxit = maxit,
                            tol = tol, accel = accel, b0 = free$b)
  fit$sigma2 <- sigma2
  fit$tau <- tau
  fit$free_converged <- free$converged
  return(fit)
}

# Weighted least squares of y on the columns of X, on the simplex (rescaled to a unit mean diagonal, with a small
# ridge, for numerical stability).
#' @noRd
dicepro_robust_qp <- function(X, y, w) {
  q <- ncol(X)
  Dm <- crossprod(X, w * X)
  sc <- mean(diag(Dm))
  sol <- quadprog::solve.QP(Dm / sc + diag(1e-10, q), crossprod(X, w * y) / sc, cbind(1, diag(q)), c(1, rep(0, q)),
                            meq = 1)$solution
  return(pmax(sol, 0))
}

# One fit from the starting proportions P0 (cell types x samples). Each sweep updates the platform factors (closed
# form, shrunk toward beta), beta (their median), the column profile, the proportions (one quadratic program per
# sample) and the Huber weights. b0: platform factors used for the first column and for the starting beta (their
# median); NULL: all 1. tau = Inf: free b_g; huber_k = Inf: squared residuals.
#' @noRd
dicepro_robust_fit <- function(B, W, P0, column = TRUE, tau = 1, sigma2 = NULL, huber_k = 1.345, maxit = 3000,
                               tol = 1e-6, accel = "none", b0 = NULL) {
  K <- ncol(W)
  G <- nrow(B)
  N <- ncol(B)
  bbar <- rowMeans(B)
  w <- 1 / bbar^2
  lam <- if (is.finite(tau)) sigma2 / tau^2 else 0

  sweep_once <- function(st, first = FALSE) {
    U <- st$U
    beta <- st$beta
    col_prof <- st$col_prof
    pu <- if (column) st$P[K + 1, ] else rep(0, N)
    A <- W %*% st$P[seq_len(K), , drop = FALSE]
    Wt <- w * U
    if (first && column) {
      col_prof <- pmax(bbar - rowMeans(if (is.null(b0)) A else b0 * A), 0)
    }
    # a gene that no fitted type expresses (A_g = 0) carries no information on b_g: it keeps beta
    lam_b <- lam / beta^2
    den <- rowSums(Wt * A^2) + lam_b
    b <- pmax(ifelse(den > 0, (rowSums(Wt * A * (B - outer(col_prof, pu))) + lam_b * beta) / pmax(den, 1e-300),
                     beta), 0)
    beta <- stats::median(b)
    if (column) {
      col_prof <- pmax(bbar - rowMeans(b * A), 0)
    }
    X <- if (column) cbind(b * W, col_prof) else b * W
    P <- matrix(vapply(seq_len(N), FUN = function(i) {
      return(dicepro_robust_qp(X, B[, i], Wt[, i]))
    }, numeric(ncol(X))), ncol(X))
    if (is.finite(huber_k)) {
      R <- (B - X %*% P) / bbar
      s <- 1.4826 * stats::median(abs(R))
      if (s > 0) {
        U[] <- pmin(huber_k * s / pmax(abs(R), 1e-12), 1)
      }
    }
    return(list(P = P, U = U, beta = beta, col_prof = col_prof, b = b))
  }
  comp_of <- function(P) {
    Pk <- P[seq_len(K), , drop = FALSE]
    return(sweep(Pk, 2, pmax(colSums(Pk), 1e-300), "/"))
  }

  st <- list(P = if (column) rbind(0.95 * P0, 0.05) else P0, U = matrix(1, G, N),
             beta = if (is.null(b0)) 1 else stats::median(b0), col_prof = rep(0, G))
  converged <- FALSE
  if (accel == "none") {
    comp_old <- P0
    for (it in seq_len(maxit)) {
      st <- sweep_once(st, first = it == 1)
      comp <- comp_of(st$P)
      if (it > 5 && max(abs(comp - comp_old)) < tol) {
        converged <- TRUE
        break
      }
      comp_old <- comp
    }
  } else {
    # SQUAREM, scheme S3: extrapolation over two sweeps, projected back onto the simplex and followed by one sweep;
    # the step length is capped, and the cap grows when reached
    st <- sweep_once(st, first = TRUE)
    it <- 1
    step_max <- 1
    while (it + 3 <= maxit) {
      s1 <- sweep_once(st)
      s2 <- sweep_once(s1)
      it <- it + 2
      r <- s1$P - st$P
      v <- s2$P - s1$P - r
      alpha <- max(-step_max, min(-1, -sqrt(sum(r^2) / max(sum(v^2), 1e-300))))
      if (alpha == -step_max) {
        step_max <- 4 * step_max
      }
      P_jump <- matrix(pmax(st$P - 2 * alpha * r + alpha^2 * v, 0), nrow(st$P))
      st <- s2
      change <- max(abs(comp_of(s2$P) - comp_of(s1$P)))
      if (alpha < -1) {
        se <- s2
        se$P <- sweep(P_jump, 2, pmax(colSums(P_jump), 1e-300), "/")
        s3 <- sweep_once(se)
        it <- it + 1
        # a jump that gives non-finite values is dropped: the two plain sweeps are kept
        if (all(is.finite(s3$P)) && all(is.finite(s3$b))) {
          change <- max(abs(comp_of(s3$P) - comp_of(se$P)))
          st <- s3
        }
      }
      if (it > 5 && change < tol) {
        converged <- TRUE
        break
      }
    }
  }
  P <- st$P
  rownames(P) <- c(colnames(W), if (column) "Unknown")
  colnames(P) <- colnames(B)
  U <- st$U
  dimnames(U) <- dimnames(B)
  return(list(composition = comp_of(P), P = P, b = st$b, beta = st$beta, column = st$col_prof, huber_weights = U,
              iter = it, converged = converged))
}
