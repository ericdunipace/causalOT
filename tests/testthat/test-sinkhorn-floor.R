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
