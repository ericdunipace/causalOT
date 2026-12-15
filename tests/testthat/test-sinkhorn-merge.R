testthat::test_that("merged sinkhorn_xy agrees with and without the stabilized kernel", {
  causalOT:::torch_check()
  set.seed(20261214)
  n <- 80
  m <- 70
  d <- 3
  x <- matrix(stats::rnorm(n * d), n, d)
  y <- matrix(stats::rnorm(m * d), m, d)
  eps <- 0.5
  tol <- 1e-10
  C <- as.matrix(stats::dist(rbind(x, y)))[1:n, (n + 1):(n + m)]^2 / 2
  a <- stats::runif(n)
  a <- a / sum(a)
  b <- rep(1 / m, m)

  dt <- torch::torch_double()
  C_t <- torch::torch_tensor(C, dtype = dt)$clone()
  a_t <- torch::torch_tensor(a, dtype = dt)$clone()
  b_t <- torch::torch_tensor(b, dtype = dt)$clone()
  pr <- causalOT:::sinkhorn_precision(dt, n)
  path <- torch::torch_tensor(causalOT:::epsilon_trajectory(max(C), eps, 2000L), dtype = dt)

  solve <- function(use_kernel) {
    causalOT:::sinkhorn_compiled()$sinkhorn_xy(
      C_t, C_t, a_t$log(), b_t$log(), a_t, b_t,
      torch::torch_zeros(n, dtype = dt), torch::torch_zeros(m, dtype = dt),
      path, torch::jit_scalar(eps), torch::jit_scalar(tol), torch::jit_scalar(10L),
      torch::jit_scalar(2), torch::jit_scalar(0L), torch::jit_scalar(0L),
      torch::jit_scalar(pr$T_abs), torch::jit_scalar(pr$s_tiny), torch::jit_scalar(pr$ridge),
      torch::jit_scalar(FALSE), torch::jit_scalar(use_kernel)
    )
  }
  out_k <- solve(TRUE)
  out_l <- solve(FALSE)
  testthat::expect_true(out_k$converged$item())
  testthat::expect_true(out_l$converged$item())

  f_k <- as.numeric(out_k$f)
  g_k <- as.numeric(out_k$g)
  f_l <- as.numeric(out_l$f)
  g_l <- as.numeric(out_l$g)
  P_k <- exp((outer(f_k, g_k, "+") - C) / eps) * outer(a, b)
  P_l <- exp((outer(f_l, g_l, "+") - C) / eps) * outer(a, b)
  testthat::expect_lt(max(abs(rowSums(P_k) / a - 1)), tol)
  testthat::expect_lt(max(abs(colSums(P_k) / b - 1)), tol)
  testthat::expect_lt(max(abs(rowSums(P_l) / a - 1)), tol)
  testthat::expect_lt(max(abs(colSums(P_l) / b - 1)), tol)

  testthat::expect_lt(max(abs((f_k - mean(f_k)) - (f_l - mean(f_l)))), 1e-8)
  testthat::expect_lt(max(abs((g_k - mean(g_k)) - (g_l - mean(g_l)))), 1e-8)
})

testthat::test_that("merged sinkhorn_xx agrees with and without the stabilized kernel", {
  causalOT:::torch_check()
  set.seed(20261214)
  n <- 80
  d <- 3
  x <- matrix(stats::rnorm(n * d), n, d)
  eps <- 0.5
  tol <- 1e-10
  C <- as.matrix(stats::dist(x))^2 / 2
  a <- stats::runif(n)
  a <- a / sum(a)

  dt <- torch::torch_double()
  C_t <- torch::torch_tensor(C, dtype = dt)$clone()
  a_t <- torch::torch_tensor(a, dtype = dt)$clone()
  pr <- causalOT:::sinkhorn_precision(dt, n)
  path <- torch::torch_tensor(causalOT:::epsilon_trajectory(max(C), eps, 2000L), dtype = dt)

  solve <- function(use_kernel) {
    causalOT:::sinkhorn_compiled()$sinkhorn_xx(
      C_t, a_t$log(), a_t, torch::torch_zeros(n, dtype = dt),
      path, torch::jit_scalar(eps), torch::jit_scalar(tol), torch::jit_scalar(3L),
      torch::jit_scalar(2), torch::jit_scalar(0L),
      torch::jit_scalar(pr$T_abs), torch::jit_scalar(pr$s_tiny), torch::jit_scalar(pr$ridge),
      torch::jit_scalar(FALSE), torch::jit_scalar(use_kernel)
    )
  }
  out_k <- solve(TRUE)
  out_l <- solve(FALSE)
  testthat::expect_true(out_k$converged$item())
  testthat::expect_true(out_l$converged$item())

  f_k <- as.numeric(out_k$f)
  f_l <- as.numeric(out_l$f)
  # the self plan exp((f_i + f_j - C_ij) / eps) a_i a_j has both margins a
  P_k <- exp((outer(f_k, f_k, "+") - C) / eps) * outer(a, a)
  P_l <- exp((outer(f_l, f_l, "+") - C) / eps) * outer(a, a)
  testthat::expect_lt(max(abs(rowSums(P_k) / a - 1)), tol)
  testthat::expect_lt(max(abs(rowSums(P_l) / a - 1)), tol)

  testthat::expect_lt(max(abs(f_k - f_l)), 1e-8)
})
