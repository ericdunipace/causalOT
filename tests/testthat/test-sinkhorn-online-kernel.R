testthat::test_that("online kernel sinkhorn matches the tensorized kernel", {
  causalOT:::torch_check()
  set.seed(20261212)
  n <- 60
  m <- 50
  d <- 3
  x <- matrix(stats::rnorm(n * d), n, d)
  y <- matrix(stats::rnorm(m * d), m, d)

  ot_t <- causalOT:::OT$new(x = x, y = y, penalty = 0.5, cost = NULL, p = 2,
                            debias = TRUE, tensorized = "tensorized", diameter = NULL)
  ot_o <- causalOT:::OT$new(x = x, y = y, penalty = 0.5, cost = NULL, p = 2,
                            debias = TRUE, tensorized = "online", diameter = NULL)
  ot_t$sinkhorn_opt(niter = 1000, tol = 1e-12)
  ot_o$sinkhorn_opt(niter = 1000, tol = 1e-12)

  testthat::expect_true(ot_o$sinkhorn_converged)
  testthat::expect_false(ot_o$sinkhorn_floor_hit)
  pt <- ot_t$potentials
  po <- ot_o$potentials
  testthat::expect_lt(max(abs(as.numeric(pt$f_xy) - as.numeric(po$f_xy))), 1e-9)
  testthat::expect_lt(max(abs(as.numeric(pt$g_yx) - as.numeric(po$g_yx))), 1e-9)
  testthat::expect_lt(max(abs(as.numeric(pt$f_xx) - as.numeric(po$f_xx))), 1e-9)
})

testthat::test_that("online kernel sinkhorn below the floor stops at the floor as converged", {
  causalOT:::torch_check()
  set.seed(20261212)
  n <- 60
  m <- 50
  d <- 3
  x <- matrix(stats::rnorm(n * d), n, d)
  y <- matrix(stats::rnorm(m * d), m, d)

  ot <- causalOT:::OT$new(x = x, y = y, penalty = 0.5, cost = NULL, p = 2,
                          debias = TRUE, tensorized = "online", diameter = NULL)
  ot$sinkhorn_opt(niter = 1000, tol = 1e-17)

  testthat::expect_true(ot$sinkhorn_converged)
  testthat::expect_true(ot$sinkhorn_floor_hit)
})