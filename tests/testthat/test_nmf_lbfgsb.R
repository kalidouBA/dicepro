make_small_problem <- function() {
  set.seed(1)
  n_gene <- 20
  n_sample <- 10
  n_known <- 3
  W <- matrix(rgamma(n_gene * (n_known + 1), shape = 2), n_gene)
  H <- matrix(runif(n_sample * (n_known + 1)), n_sample)
  B <- W %*% t(H) + matrix(rnorm(n_gene * n_sample, sd = 0.5), n_gene)
  return(list(W = W, H = H, B = B))
}

test_that("analytical gradient matches finite differences", {
  pb <- make_small_problem()
  n_gene <- nrow(pb$W)
  n_sample <- nrow(pb$H)
  n_cells <- ncol(pb$W)
  lambda <- rep(3, n_sample)
  gamma <- 50

  unpack <- function(theta) {
    W <- pb$W
    W[, n_cells] <- theta[seq_len(n_gene)]
    H <- matrix(theta[n_gene + seq_len(n_sample * n_cells)], n_sample)
    return(list(W = W, H = H, sigma = theta[length(theta)]))
  }
  obj <- function(theta) {
    u <- unpack(theta)
    h <- rowSums(u$H) - 1
    return(sum(compute_obj_terms_eigen(u$W, u$H, pb$B, u$sigma)) +
      n_gene * n_sample / 2 * log(2 * pi * u$sigma^2) +
      sum(lambda * h) + gamma / 2 * sum(h^2))
  }
  theta <- c(pb$W[, n_cells], pb$H, 0.8)
  grad_num <- vapply(seq_along(theta), FUN = function(i) {
    e <- replace(numeric(length(theta)), i, 1e-6)
    return((obj(theta + e) - obj(theta - e)) / 2e-6)
  }, numeric(1))
  u <- unpack(theta)
  grad_ana <- compute_grad_eigen_fast(u$W, u$H, pb$B, u$sigma, lambda, gamma)

  expect_equal(as.vector(grad_ana), grad_num, tolerance = 1e-5)
})

test_that("objective terms include the arcsinh log-Jacobian", {
  pb <- make_small_problem()
  r <- pb$W %*% t(pb$H) - pb$B
  terms <- compute_obj_terms_eigen(pb$W, pb$H, pb$B, 0.7)

  expect_equal(terms[1], sum(asinh(r)^2) / (2 * 0.7^2))
  expect_equal(terms[2], 0.5 * sum(log1p(r^2)))
})

test_that("nmf_lbfgsb reports the total sum-to-one violation", {
  pb <- make_small_problem()
  n_cells <- ncol(pb$W)
  lambda <- 30
  fit <- nmf_lbfgsb(
    list(B = pb$B, W_cb = pb$W[, -n_cells], P_cb = pb$H[, -n_cells]),
    W_prime = 1, p_prime = 0.2, lambda_ = lambda, gamma_par = 100
  )

  expect_false(is.null(fit))
  # lambda > 0 pushes every row sum below 1, so sum(lambda * h) = -lambda * sum(|h|)
  expect_equal(fit$constraint, -fit$c1 / lambda)
  expect_equal(fit$loss, fit$frobNorm + fit$constNorm + fit$logJacobian)
})
