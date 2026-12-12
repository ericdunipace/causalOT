testthat::test_that("tensorized sinkhorn reaches tol 1e-12 without hitting the floor", {
  causalOT:::torch_check()
  set.seed(20261211)
  n <- 60
  m <- 50
  d <- 3
  x <- matrix(stats::rnorm(n * d), n, d)
  y <- matrix(stats::rnorm(m * d), m, d)

  ot <- causalOT:::OT$new(x = x, y = y, penalty = 0.5,
                          cost = NULL, p = 2, debias = TRUE, tensorized = "tensorized",
                          diameter = NULL)
  ot$sinkhorn_opt(niter = 1000, tol = 1e-12)

  testthat::expect_true(ot$sinkhorn_converged)
  testthat::expect_false(ot$sinkhorn_floor_hit)

  # the row marginal error of the returned pair is the last sweep's change
  pot <- ot$potentials
  eps <- as.numeric(ot$penalty)
  a <- rep(1 / n, n)
  b <- rep(1 / m, m)
  C <- as.matrix(ot$C_xy$data)
  P <- exp((outer(as.numeric(pot$f_xy), as.numeric(pot$g_yx), "+") - C) / eps) * outer(a, b)
  testthat::expect_lt(max(abs(rowSums(P) / a - 1)), 1e-11)
  testthat::expect_lt(max(abs(colSums(P) / b - 1)), 1e-11)
})

testthat::test_that("tensorized sinkhorn below the floor stops at the floor as converged", {
  causalOT:::torch_check()
  set.seed(20261211)
  n <- 60
  m <- 50
  d <- 3
  x <- matrix(stats::rnorm(n * d), n, d)
  y <- matrix(stats::rnorm(m * d), m, d)

  ot <- causalOT:::OT$new(x = x, y = y, penalty = 0.5,
                          cost = NULL, p = 2, debias = TRUE, tensorized = "tensorized",
                          diameter = NULL)
  # a floor that is not reached would run to niter and report not converged
  ot$sinkhorn_opt(niter = 1000, tol = 1e-17)

  testthat::expect_true(ot$sinkhorn_converged)
  testthat::expect_true(ot$sinkhorn_floor_hit)
})

testthat::test_that("sinkhorn floor flag resets on the next solve", {
  causalOT:::torch_check()
  set.seed(20261211)
  n <- 60
  m <- 50
  d <- 3
  x <- matrix(stats::rnorm(n * d), n, d)
  y <- matrix(stats::rnorm(m * d), m, d)

  # debias = FALSE: a cached g_yy keeps the flag of the solve that produced it
  ot <- causalOT:::OT$new(x = x, y = y, penalty = 0.5,
                          cost = NULL, p = 2, debias = FALSE, tensorized = "tensorized",
                          diameter = NULL)
  ot$sinkhorn_opt(niter = 1000, tol = 1e-17)
  testthat::expect_true(ot$sinkhorn_floor_hit)

  ot$sinkhorn_opt(niter = 1000, tol = 1e-8)
  testthat::expect_true(ot$sinkhorn_converged)
  testthat::expect_false(ot$sinkhorn_floor_hit)
})

testthat::test_that("cached g_yy is reused only when solved at a tol no looser than the request", {
  causalOT:::torch_check()
  set.seed(20261212)
  n <- 60
  m <- 50
  d <- 3
  x <- matrix(stats::rnorm(n * d), n, d)
  y <- matrix(stats::rnorm(m * d), m, d)

  ot <- causalOT:::OT$new(x = x, y = y, penalty = 0.5,
                          cost = NULL, p = 2, debias = TRUE, tensorized = "tensorized",
                          diameter = NULL)
  ot$sinkhorn_opt(niter = 1000, tol = 1e-2)
  g_loose <- ot$potentials$g_yy$clone()

  # a tighter request re-solves g_yy
  ot$sinkhorn_opt(niter = 1000, tol = 1e-12)
  g_tight <- ot$potentials$g_yy$clone()
  testthat::expect_false(torch::torch_equal(g_loose, g_tight))

  ref <- causalOT:::OT$new(x = x, y = y, penalty = 0.5,
                           cost = NULL, p = 2, debias = TRUE, tensorized = "tensorized",
                           diameter = NULL)
  ref$sinkhorn_opt(niter = 1000, tol = 1e-12)
  testthat::expect_lt(max(abs(as.numeric(g_tight) - as.numeric(ref$potentials$g_yy))), 1e-9)

  # a looser request reuses it, and the cache keeps the tighter tol
  ot$sinkhorn_opt(niter = 1000, tol = 1e-2)
  testthat::expect_true(torch::torch_equal(ot$potentials$g_yy, g_tight))
  ot$sinkhorn_opt(niter = 1000, tol = 1e-12)
  testthat::expect_true(torch::torch_equal(ot$potentials$g_yy, g_tight))
})

testthat::test_that("optimizer info() reports the per-lambda sinkhorn floor hit", {
  causalOT:::torch_check()
  torch::torch_set_num_threads(1L)
  set.seed(20261212)
  x <- matrix(stats::rnorm(40), 20)
  y <- matrix(stats::rnorm(40, .5), 20)

  options <- causalOT::cotOptions(lambda = c(0.5, 1), solver = "lbfgs", polish = "none",
                                  niter = 5L, ot_tol = 1e-17,
                                  dtype = torch::torch_double(), device = torch::torch_device("cpu"))
  fit <- causalOT:::COT$new(x, y, options = options)
  fit$solve()
  info <- fit$.__enclos_env__$private$optimizer$info()
  testthat::expect_length(info$sinkhorn_floor_hit, 2L)
  testthat::expect_true(all(unlist(info$sinkhorn_floor_hit)))

  options <- causalOT::cotOptions(lambda = c(0.5, 1), solver = "lbfgs", polish = "none",
                                  niter = 5L, ot_tol = 1e-8,
                                  dtype = torch::torch_double(), device = torch::torch_device("cpu"))
  fit <- causalOT:::COT$new(x, y, options = options)
  fit$solve()
  info <- fit$.__enclos_env__$private$optimizer$info()
  testthat::expect_length(info$sinkhorn_floor_hit, 2L)
  testthat::expect_false(any(unlist(info$sinkhorn_floor_hit)))
})

testthat::test_that("polish info carries the polish sinkhorn floor flag", {
  causalOT:::torch_check()
  torch::torch_set_num_threads(1L)
  set.seed(20261212)
  x <- matrix(stats::rnorm(40), 20)
  y <- matrix(stats::rnorm(40, .5), 20)

  options <- causalOT::cotOptions(lambda = 1, polish = "auto",
                                  dtype = torch::torch_double(), device = torch::torch_device("cpu"))
  fit <- causalOT:::COT$new(x, y, options = options)
  fit$solve()
  info <- fit$.__enclos_env__$private$optimizer$info()
  testthat::expect_type(info$polish[[1L]][[1L]]$sinkhorn_floor_hit, "logical")
  testthat::expect_type(info$sinkhorn_floor_hit[[1L]], "logical")
})
