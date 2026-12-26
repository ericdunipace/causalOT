testthat::test_that("arithmetic on OTProblems keeps precedence and operand order", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261216)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "weights")
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1)
  m3 <- Measure(x = matrix(stats::rnorm(16), 8, 2) - 1)
  m4 <- Measure(x = matrix(stats::rnorm(18), 9, 2) * 2)
  a <- OTProblem(m1, m2)
  b <- OTProblem(m1, m3)
  c4 <- OTProblem(m1, m4)

  # loss at the initial (uniform) weights for a fixed lambda
  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  s_a <- as.numeric(ot$loss)
  ot <- OTProblem(m1, m3)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  s_b <- as.numeric(ot$loss)
  ot <- OTProblem(m1, m4)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  s_c <- as.numeric(ot$loss)

  ot <- (a + b) * 2
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_equal(as.numeric(ot$loss), 2 * (s_a + s_b), tolerance = 1e-6,
                         label = "(a + b) * 2 scales both terms")

  ot <- 2 - a
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_equal(as.numeric(ot$loss), 2 - s_a, tolerance = 1e-6,
                         label = "2 - a keeps the number on the left")

  ot <- 1 / a
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_equal(as.numeric(ot$loss), 1 / s_a, tolerance = 1e-6,
                         label = "1 / a keeps the number on the left")

  ot <- a - (b + c4)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_equal(as.numeric(ot$loss), s_a - s_b - s_c, tolerance = 1e-6,
                         label = "a - (b + c) keeps the parentheses")

  # these two already work and must keep working
  ot <- a * 2 + b
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_equal(as.numeric(ot$loss), 2 * s_a + s_b, tolerance = 1e-6)
  ot <- 0.5 * a + 0.5 * b
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_equal(as.numeric(ot$loss), 0.5 * s_a + 0.5 * s_b, tolerance = 1e-6)
})

testthat::test_that("unary minus negates an OTProblem", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261216)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "weights")
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1)
  a <- OTProblem(m1, m2)

  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  s_a <- as.numeric(ot$loss)

  ot <- -a
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_equal(as.numeric(ot$loss), -s_a, tolerance = 1e-6)

  ot <- +a
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_equal(as.numeric(ot$loss), s_a, tolerance = 1e-6)
})

testthat::test_that("print shows the parentheses of the objective", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261216)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "weights")
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1)
  m3 <- Measure(x = matrix(stats::rnorm(16), 8, 2) - 1)
  out <- utils::capture.output(print((OTProblem(m1, m2) + OTProblem(m1, m3)) * 2))
  out <- paste(out, collapse = "\n")
  testthat::expect_true(grepl("(OT(", out, fixed = TRUE))
  testthat::expect_true(grepl(") * 2", out, fixed = TRUE))
})
