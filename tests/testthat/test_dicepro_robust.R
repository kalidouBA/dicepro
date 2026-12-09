sim_robust <- function(G = 200, K = 4, N = 10, seed = 1) {
  set.seed(seed)
  W <- matrix(exp(stats::rnorm(G * K, 3, 1.2)), G, K,
              dimnames = list(paste0("gene", seq_len(G)), paste0("type", seq_len(K))))
  p <- matrix(stats::rgamma(K * N, shape = 3), K, N)
  p <- sweep(p, 2, colSums(p), "/")
  B <- exp(stats::rnorm(G, 0, 0.5)) * (W %*% p) * exp(matrix(stats::rnorm(G * N, 0, 0.1), G, N))
  colnames(B) <- paste0("sample", seq_len(N))
  return(list(B = B, W = W, p = p))
}

test_that("dicepro_robust recovers the proportions with a complete reference", {
  d <- sim_robust()
  fit <- dicepro_robust(d$B, d$W)
  expect_true(fit$converged)
  expect_equal(dim(fit$composition), c(4L, 10L))
  expect_equal(unname(colSums(fit$composition)), rep(1, 10), tolerance = 1e-8)
  expect_true(all(fit$composition >= 0))
  expect_equal(rownames(fit$P), c(colnames(d$W), "Unknown"))
  expect_lt(max(abs(fit$composition - d$p)), 0.05)
})

test_that("dicepro_robust does not depend on the units of the reference", {
  d <- sim_robust(seed = 2)
  fit1 <- dicepro_robust(d$B, d$W)
  fit2 <- dicepro_robust(d$B, d$W * 1000)
  expect_equal(fit2$composition, fit1$composition, tolerance = 1e-8)
  expect_equal(fit2$beta * 1000, fit1$beta, tolerance = 1e-8)
})

test_that("dicepro_robust options give proportions on the simplex", {
  d <- sim_robust(N = 5, seed = 3)
  opts <- list(list(tau = "plugin"), list(tau = Inf), list(huber_k = Inf), list(column = FALSE),
               list(accel = "squarem"))
  for (o in opts) {
    fit <- do.call(dicepro_robust, c(list(B = d$B, W = d$W), o))
    expect_equal(unname(colSums(fit$composition)), rep(1, 5), tolerance = 1e-8)
  }
  expect_true(is.finite(dicepro_robust(d$B, d$W, tau = "plugin")$tau))
  expect_false("Unknown" %in% rownames(dicepro_robust(d$B, d$W, column = FALSE)$P))
})

test_that("dicepro_robust checks its inputs", {
  d <- sim_robust(N = 3)
  expect_error(dicepro_robust(d$B, d$W[rev(rownames(d$W)), ]), regexp = "same genes")
  expect_error(dicepro_robust(d$B, d$W, tau = -1), regexp = "tau")
  expect_error(dicepro_robust(d$B, d$W, huber_k = 0), regexp = "huber_k")
  B0 <- d$B
  B0[1, ] <- 0
  expect_error(dicepro_robust(B0, d$W), regexp = "positive mean")
})

test_that("dicepro_robust_prepare keeps shared, expressed and variable genes", {
  set.seed(4)
  W <- matrix(exp(stats::rnorm(60 * 3)), 60, 3, dimnames = list(paste0("g", 1:60), paste0("t", 1:3)))
  W["g15", ] <- 0
  B <- matrix(stats::runif(50 * 2), 50, 2, dimnames = list(paste0("g", 11:60), NULL))
  B["g20", ] <- 0
  d <- dicepro_robust_prepare(B, W, n_genes = 30)
  expect_identical(rownames(d$B), rownames(d$W))
  expect_equal(nrow(d$B), 30)
  kept <- setdiff(paste0("g", 11:60), c("g15", "g20"))
  top <- kept[order(apply(log2(W[kept, ] + 1), 1, stats::sd), decreasing = TRUE)[1:30]]
  expect_identical(rownames(d$W), top)
  expect_equal(nrow(dicepro_robust_prepare(B, W, n_genes = 100)$B), 48)
})
