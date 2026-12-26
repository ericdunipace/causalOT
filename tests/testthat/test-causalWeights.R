testthat::test_that("summary penalty is deprecated", {
  causalOT:::torch_check()
  set.seed(23483)
  n <- 200
  d <- 3
  x <- matrix(stats::rnorm(n*d), n, d)
  z <- rep(c(0, 1), each = 100)
  weights <- calc_weight(x = x, z = z, method = "Logistic", estimand = "ATE")
  
  s1 <- summary(weights, epsilon = 10)
  lifecycle::expect_deprecated(s2 <- summary(weights, penalty = 10))
  testthat::expect_identical(s2, s1)
  testthat::expect_identical(s1$ot, ot_distance(weights, epsilon = 10))
  
  # both given
  lifecycle::expect_deprecated(
    testthat::expect_error(summary(weights, epsilon = 10, penalty = 10),
                           "Give `epsilon` only")
  )
  
  plot_local <- function(...) {
    cw <- weights
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    testthat::capture_output(result <- plot(cw, ...))
    result
  }

  p1 <- plot_local(epsilon = 10)
  lifecycle::expect_deprecated(
    p2 <- plot_local(penalty = 10)
  )
  testthat::expect_identical(p1$ot, s1$ot)
  testthat::expect_identical(p2$ot, s1$ot)
})
