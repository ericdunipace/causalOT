testthat::test_that("kernel forward matches the log-domain forward", {
  causalOT:::torch_check()
  set.seed(20261211)
  n <- 40
  m <- 30
  d <- 2
  x <- matrix(stats::rnorm(n * d), n, d)
  y <- matrix(stats::rnorm(m * d, 0.3), m, d)
  eps <- 0.05
  C_xy <- list(data = torch::torch_tensor(as.matrix(stats::dist(rbind(x, y)))[1:n, (n + 1):(n + m)]^2 / 2,
                                          dtype = torch::torch_double()))
  C_xx <- list(data = torch::torch_tensor(as.matrix(stats::dist(x))^2 / 2,
                                          dtype = torch::torch_double()))
  a_log <- torch::torch_tensor(rep(-log(n), n), dtype = torch::torch_double())
  b_log <- torch::torch_tensor(rep(-log(m), m), dtype = torch::torch_double())
  mod <- causalOT:::cotDualOpt$new(n = n, dtype = torch::torch_double(), device = torch::torch_device("cpu"))

  # a sequence of nearby u reuses the cached kernels; the last u has half its weights underflowed
  gammas <- list(stats::rnorm(n), stats::rnorm(n), stats::rnorm(n, sd = 3),
                 c(rep(0, n / 2), rep(-5000, n / 2)) + stats::rnorm(n))
  gammas[[2]] <- gammas[[1]] + 0.1 * gammas[[2]]
  for (g in gammas) {
    torch::with_no_grad(mod$gamma$copy_(torch::torch_tensor(g, dtype = torch::torch_double())))
    mod$use_kernel <- FALSE
    ref <- mod$forward(C_xy, C_xx, a_log, b_log, eps)
    mod$use_kernel <- TRUE
    ker <- mod$forward(C_xy, C_xx, a_log, b_log, eps)

    testthat::expect_true(all(is.finite(as.numeric(ker$d))))
    testthat::expect_equal(as.numeric(ker$d), as.numeric(ref$d), tolerance = 1e-12)
    testthat::expect_equal(as.numeric(ker$w1), as.numeric(ref$w1), tolerance = 1e-12)
    testthat::expect_equal(as.numeric(ker$w2), as.numeric(ref$w2), tolerance = 1e-12)
    testthat::expect_equal(ker$loss$item(), ref$loss$item(), tolerance = 1e-12)
  }
  testthat::expect_true(any(as.numeric(ref$w1) == 0))
})

testthat::test_that("fixed-point fits switch the kernel forward on", {
  causalOT:::torch_check()
  set.seed(20261211)
  x <- matrix(stats::rnorm(40), 20)
  y <- matrix(stats::rnorm(40, .5), 20)
  options <- causalOT::cotOptions(lambda = 1, polish = "none",
                                  dtype = torch::torch_double(), device = torch::torch_device("cpu"))
  fit <- causalOT:::COT$new(x, y, options = options)
  holder <- fit$.__enclos_env__$private$optimizer$.__enclos_env__$private$nn_holder
  testthat::expect_true(holder$use_kernel)
  testthat::expect_no_warning(fit$solve())
  testthat::expect_equal(sum(fit$weights), 1, tolerance = 1e-10)
})
