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

testthat::test_that("linear_terms splits a linear objective into terms", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261227)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "weights")
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1)
  m3 <- Measure(x = matrix(stats::rnorm(16), 8, 2) - 1)
  a <- OTProblem(m1, m2)
  b <- OTProblem(m1, m3)
  key_a <- ls(a$.__enclos_env__$private$problems)
  key_b <- ls(b$.__enclos_env__$private$problems)

  ot <- 2 * a + b / 4 - 3
  lt <- ot$.__enclos_env__$private$linear_terms()
  testthat::expect_identical(lt, list(
    terms = list(
      list(kind = "sinkhorn", key = key_a, coef = 2),
      list(kind = "sinkhorn", key = key_b, coef = 0.25)
    ),
    const = -3
  ))

  # the same problem twice is one term
  ot <- a + a
  lt <- ot$.__enclos_env__$private$linear_terms()
  testthat::expect_identical(lt, list(
    terms = list(list(kind = "sinkhorn", key = key_a, coef = 2)),
    const = 0
  ))

  ot <- -(a - 2 * b) + 5
  lt <- ot$.__enclos_env__$private$linear_terms()
  testthat::expect_identical(lt, list(
    terms = list(
      list(kind = "sinkhorn", key = key_a, coef = -1),
      list(kind = "sinkhorn", key = key_b, coef = 2)
    ),
    const = 5
  ))

  ot <- a - a
  lt <- ot$.__enclos_env__$private$linear_terms()
  testthat::expect_identical(lt, list(terms = list(), const = 0))

  # a term multiplied by 0 is dropped too
  ot <- 0 * a
  lt <- ot$.__enclos_env__$private$linear_terms()
  testthat::expect_identical(lt, list(terms = list(), const = 0))
  ot <- a * 0 + b
  lt <- ot$.__enclos_env__$private$linear_terms()
  testthat::expect_identical(lt, list(
    terms = list(list(kind = "sinkhorn", key = key_b, coef = 1)),
    const = 0
  ))
})

testthat::test_that("linear_terms reads parentheses and penalty terms", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261227)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "weights")
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1)
  a <- OTProblem(m1, m2)
  key_a <- ls(a$.__enclos_env__$private$problems)
  priv <- a$.__enclos_env__$private

  priv$objective <- rlang::expr(
    2 * (oop_loss_select(private$ot_objects[[!!key_a]]) +
      3 * oop_penalty_select(private$measure_penalties[["pen1"]]))
  )
  testthat::expect_identical(priv$linear_terms(), list(
    terms = list(
      list(kind = "sinkhorn", key = key_a, coef = 2),
      list(kind = "penalty", key = "pen1", coef = 6)
    ),
    const = 0
  ))
  testthat::expect_false(priv$single_sinkhorn_term())

  # one penalty and no Sinkhorn term
  priv$objective <- rlang::expr(
    oop_penalty_select(private$measure_penalties[["pen1"]])
  )
  testthat::expect_false(priv$single_sinkhorn_term())
})

testthat::test_that("linear_terms is NULL for a nonlinear objective", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261227)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "weights")
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1)
  m3 <- Measure(x = matrix(stats::rnorm(16), 8, 2) - 1)
  a <- OTProblem(m1, m2)
  b <- OTProblem(m1, m3)

  ot <- a * b
  testthat::expect_null(ot$.__enclos_env__$private$linear_terms())
  ot <- 2 / a
  testthat::expect_null(ot$.__enclos_env__$private$linear_terms())
  ot <- 1 / a
  testthat::expect_null(ot$.__enclos_env__$private$linear_terms())
  ot <- a / 0
  testthat::expect_null(ot$.__enclos_env__$private$linear_terms())
  ot <- a + Inf
  testthat::expect_null(ot$.__enclos_env__$private$linear_terms())

  # there is no sqrt method, so build the call directly
  ot <- a + 0
  priv <- ot$.__enclos_env__$private
  priv$objective <- rlang::call2("sqrt", priv$objective)
  testthat::expect_null(priv$linear_terms())
  testthat::expect_false(priv$single_sinkhorn_term())
})

testthat::test_that("single_sinkhorn_term needs one term with a positive coefficient", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261227)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "weights")
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1)
  m3 <- Measure(x = matrix(stats::rnorm(16), 8, 2) - 1)
  a <- OTProblem(m1, m2)
  b <- OTProblem(m1, m3)

  testthat::expect_true(a$.__enclos_env__$private$single_sinkhorn_term())
  ot <- 2 * a + 3
  testthat::expect_true(ot$.__enclos_env__$private$single_sinkhorn_term())
  ot <- a + a
  testthat::expect_true(ot$.__enclos_env__$private$single_sinkhorn_term())

  ot <- -a
  testthat::expect_false(ot$.__enclos_env__$private$single_sinkhorn_term())
  ot <- 2 - a
  testthat::expect_false(ot$.__enclos_env__$private$single_sinkhorn_term())
  ot <- a + b
  testthat::expect_false(ot$.__enclos_env__$private$single_sinkhorn_term())
  ot <- 1 / a
  testthat::expect_false(ot$.__enclos_env__$private$single_sinkhorn_term())
  ot <- a - a
  testthat::expect_false(ot$.__enclos_env__$private$single_sinkhorn_term())
})

testthat::test_that("the optimality check allows a scaled and shifted divergence", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261227)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "weights")
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1)
  m3 <- Measure(x = matrix(stats::rnorm(16), 8, 2) - 1)
  a <- OTProblem(m1, m2)
  b <- OTProblem(m1, m3)

  ot <- 2 * a + 1
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_true(ot$.__enclos_env__$private$optimality_check_eligible())

  ot <- -a
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_false(ot$.__enclos_env__$private$optimality_check_eligible())

  ot <- a + b
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_false(ot$.__enclos_env__$private$optimality_check_eligible())
})

testthat::test_that("eval_lambda scores the divergence without the penalties", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261227)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "weights")
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1)
  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  torch::torch_manual_seed(2)
  boot <- priv$draw_boot_measure()
  wts <- priv$get_weights(clone = TRUE)
  score <- priv$eval_lambda(wts, boot)

  priv$objective <- rlang::expr(
    !!priv$objective +
      3 * oop_penalty_select(private$measure_penalties[["pen1"]])
  )
  testthat::expect_equal(priv$eval_lambda(wts, boot), score, tolerance = 1e-6)

  # only a number is left once the penalty is 0
  priv$objective <- rlang::expr(
    oop_penalty_select(private$measure_penalties[["pen1"]]) + 2
  )
  testthat::expect_identical(priv$eval_lambda(wts, boot), 2)
})

testthat::test_that("a scale and a constant do not change the gap check", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261227)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "weights",
                dtype = torch::torch_float64())
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1,
                dtype = torch::torch_float64())
  a <- OTProblem(m1, m2)

  ot <- a + 0
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  s_a <- as.numeric(ot$loss)

  # the gap is compared with the divergence, not with the whole objective
  ot <- 2 * a + 1000
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  priv$optimality_ok(1e-6, priv$convergence_scale())
  testthat::expect_equal(priv$phase1_cert$divergence, s_a, tolerance = 1e-8)

  # a polished fit reports the loss of the whole objective
  ot <- 2 * a + 1000
  ot$setup_arguments(epsilon = 1, debias = TRUE, polish = "auto")
  ot$solve(niter = 50, tol = 1e-7, optimizer = "torch",
           torch_optim = torch::optim_lbfgs,
           torch_args = list(line_search_fn = "strong_wolfe"))
  priv <- ot$.__enclos_env__$private
  testthat::expect_identical(priv$polish_info[[1]][[1]]$status, "refined")
  testthat::expect_equal(as.numeric(unlist(priv$final_loss)),
                         as.numeric(ot$loss), tolerance = 1e-8)
})
