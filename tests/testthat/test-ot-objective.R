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

testthat::test_that("value_grad gives the divergence and its gradient on each side", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  n <- 10
  m <- 12
  x <- matrix(stats::rnorm(n * 2), n, 2)
  y <- matrix(stats::rnorm(m * 2), m, 2) + 1
  a <- stats::rexp(n)
  a <- a / sum(a)
  b <- stats::rexp(m)
  b <- b / sum(b)
  ot <- causalOT:::OT$new(x = x, y = y, a = a, b = b, epsilon = 1,
                          debias = TRUE, tensorized = "tensorized",
                          dtype = torch::torch_float64())
  priv <- ot$.__enclos_env__$private
  testthat::expect_true(ot$has_value_grad())

  # default is the source side
  ev <- ot$value_grad(niter = 5000, tol = 1e-12)
  testthat::expect_named(ev, c("value", "grad", "potentials"))
  testthat::expect_named(ev$grad, "a")
  testthat::expect_named(ev$potentials, c("f_xy", "g_yx", "f_xx", "g_yy"))
  testthat::expect_equal(ev$value$item(), causalOT:::sinkhorn_dist(ot)$item(),
                         tolerance = 1e-12)
  testthat::expect_true(ot$sinkhorn_converged)

  ev <- ot$value_grad(side = "b", niter = 5000, tol = 1e-12)
  testthat::expect_named(ev$grad, "b")
  ev <- ot$value_grad(side = c("a", "b", "a"), niter = 5000, tol = 1e-12)
  testthat::expect_named(ev$grad, c("a", "b"))
  testthat::expect_error(ot$value_grad(side = "z"))

  # against finite differences along directions that keep the total mass
  h <- 1e-5
  da <- stats::rnorm(n) * a
  da <- da - a * sum(da)
  db <- stats::rnorm(m) * b
  db <- db - b * sum(db)
  ot$a <- a + h * da
  up <- ot$value_grad("a", niter = 5000, tol = 1e-12)$value$item()
  ot$a <- a - h * da
  down <- ot$value_grad("a", niter = 5000, tol = 1e-12)$value$item()
  ot$a <- a
  testthat::expect_equal(sum(as.numeric(ev$grad$a) * da), (up - down) / (2 * h),
                         tolerance = 1e-6)
  ot$b <- b + h * db
  up <- ot$value_grad("b", niter = 5000, tol = 1e-12)$value$item()
  ot$b <- b - h * db
  down <- ot$value_grad("b", niter = 5000, tol = 1e-12)$value$item()
  ot$b <- b
  testthat::expect_equal(sum(as.numeric(ev$grad$b) * db), (up - down) / (2 * h),
                         tolerance = 1e-6)
})

testthat::test_that("value_grad reuses the self potential of a fixed side only", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  n <- 10
  m <- 12
  x <- matrix(stats::rnorm(n * 2), n, 2)
  y <- matrix(stats::rnorm(m * 2), m, 2) + 1
  a <- stats::rexp(n)
  a <- a / sum(a)
  b <- stats::rexp(m)
  b <- b / sum(b)
  ot <- causalOT:::OT$new(x = x, y = y, epsilon = 1, debias = TRUE,
                          tensorized = "tensorized",
                          dtype = torch::torch_float64())
  fresh <- causalOT:::OT$new(x = x, y = y, a = a, b = b, epsilon = 1,
                             debias = TRUE, tensorized = "tensorized",
                             dtype = torch::torch_float64())
  truth <- fresh$value_grad(c("a", "b"), niter = 5000, tol = 1e-12)

  # b is fixed, so g_yy is the same tensor
  ev <- ot$value_grad("a", niter = 5000, tol = 1e-12)
  ot$a <- a
  ev2 <- ot$value_grad("a", niter = 5000, tol = 1e-12)
  testthat::expect_identical(ev2$potentials$g_yy, ev$potentials$g_yy)

  # b changed, so g_yy is solved again even when only a is asked for
  ot$b <- b
  ev <- ot$value_grad("a", niter = 5000, tol = 1e-12)
  testthat::expect_equal(ev$value$item(), truth$value$item(), tolerance = 1e-10)
  testthat::expect_equal(as.numeric(ev$potentials$g_yy),
                         as.numeric(truth$potentials$g_yy), tolerance = 1e-10)

  # same for f_xx
  ot$a <- rep(1 / n, n)
  ev <- ot$value_grad("b", niter = 5000, tol = 1e-12)
  ev2 <- ot$value_grad("b", niter = 5000, tol = 1e-12)
  testthat::expect_identical(ev2$potentials$f_xx, ev$potentials$f_xx)
  ot$a <- a
  ev <- ot$value_grad("b", niter = 5000, tol = 1e-12)
  testthat::expect_equal(ev$value$item(), truth$value$item(), tolerance = 1e-10)
  testthat::expect_equal(as.numeric(ev$potentials$f_xx),
                         as.numeric(truth$potentials$f_xx), tolerance = 1e-10)

  # and when epsilon changes
  ot$epsilon <- 0.5
  fresh$epsilon <- 0.5
  ev <- ot$value_grad("b", niter = 5000, tol = 1e-12)
  truth <- fresh$value_grad(c("a", "b"), niter = 5000, tol = 1e-12)
  testthat::expect_equal(ev$value$item(), truth$value$item(), tolerance = 1e-10)
})

testthat::test_that("value_grad needs debiased, tensorized costs and a finite epsilon", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  x <- matrix(stats::rnorm(20), 10, 2)
  y <- matrix(stats::rnorm(24), 12, 2) + 1

  ot <- causalOT:::OT$new(x = x, y = y, epsilon = 1, debias = FALSE,
                          tensorized = "tensorized")
  testthat::expect_false(ot$has_value_grad())
  testthat::expect_error(ot$value_grad("a"), "requires debias = TRUE")

  ot <- causalOT:::OT$new(x = x, y = y, epsilon = 1, debias = TRUE,
                          tensorized = "online")
  testthat::expect_false(ot$has_value_grad())
  testthat::expect_error(ot$value_grad("a"), "tensorized costs")

  ot <- causalOT:::OT$new(x = x, y = y, epsilon = Inf, debias = TRUE,
                          tensorized = "tensorized")
  testthat::expect_false(ot$has_value_grad())
  testthat::expect_error(ot$value_grad("a"), "finite epsilon")

  ot <- causalOT:::OT$new(x = x, y = y, epsilon = 0, debias = TRUE,
                          tensorized = "tensorized")
  testthat::expect_false(ot$has_value_grad())
  testthat::expect_error(ot$value_grad("a"), "finite epsilon")
})

testthat::test_that("objective_eval matches autograd with the source adapted", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  w <- stats::rexp(10)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), weights = w / sum(w),
                adapt = "weights", dtype = torch::torch_float64())
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1,
                dtype = torch::torch_float64())
  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE, ot_niter = 5000, ot_tol = 1e-12)
  priv <- ot$.__enclos_env__$private
  # setup leaves a placeholder epsilon until solve
  priv$set_epsilon(1)
  add_1 <- rlang::obj_address(m1)

  ev <- priv$objective_eval()
  testthat::expect_named(ev, c("value", "grad", "hess"))
  testthat::expect_null(ev$hess)
  testthat::expect_s3_class(ev$grad, "weightEnv")
  testthat::expect_identical(ls(ev$grad), add_1)

  loss <- ot$loss
  g <- torch::autograd_grad(loss, priv$weights[[add_1]])[[1]]
  testthat::expect_equal(as.numeric(ev$value), as.numeric(loss), tolerance = 1e-10)
  testthat::expect_equal(as.numeric(ev$grad[[add_1]]), as.numeric(g),
                         tolerance = 1e-10)

  # one plain term gives back the tensors of value_grad
  ev <- priv$objective_eval()
  ot_obj <- priv$ot_objects[[ls(priv$ot_objects)]]
  pot <- ot_obj$potentials
  testthat::expect_identical(as.numeric(ev$grad[[add_1]]),
                             as.numeric(pot$f_xy - pot$f_xx))

  # follows the weights of the measure
  w <- stats::rexp(10)
  m1$weights <- torch::torch_tensor(w / sum(w), dtype = torch::torch_float64())$clone()
  ev <- priv$objective_eval()
  loss <- ot$loss
  g <- torch::autograd_grad(loss, priv$weights[[add_1]])[[1]]
  testthat::expect_equal(as.numeric(ev$value), as.numeric(loss), tolerance = 1e-10)
  testthat::expect_equal(as.numeric(ev$grad[[add_1]]), as.numeric(g),
                         tolerance = 1e-10)
})

testthat::test_that("objective_eval matches autograd with the target adapted", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  w <- stats::rexp(12)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2),
                dtype = torch::torch_float64())
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1, weights = w / sum(w),
                adapt = "weights", dtype = torch::torch_float64())
  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE, ot_niter = 5000, ot_tol = 1e-12)
  priv <- ot$.__enclos_env__$private
  priv$set_epsilon(1)
  add_2 <- rlang::obj_address(m2)

  ev <- priv$objective_eval()
  testthat::expect_identical(ls(ev$grad), add_2)
  loss <- ot$loss
  g <- torch::autograd_grad(loss, priv$weights[[add_2]])[[1]]
  testthat::expect_equal(as.numeric(ev$value), as.numeric(loss), tolerance = 1e-10)
  testthat::expect_equal(as.numeric(ev$grad[[add_2]]), as.numeric(g),
                         tolerance = 1e-10)
})

testthat::test_that("objective_eval matches autograd for two terms sharing a measure", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  w <- stats::rexp(10)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), weights = w / sum(w),
                adapt = "weights", dtype = torch::torch_float64())
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1,
                dtype = torch::torch_float64())
  m3 <- Measure(x = matrix(stats::rnorm(16), 8, 2) - 1,
                dtype = torch::torch_float64())
  add_1 <- rlang::obj_address(m1)

  ot <- 2 * OTProblem(m1, m2) + 0.5 * OTProblem(m1, m3) + 3
  ot$setup_arguments(epsilon = 1, debias = TRUE, ot_niter = 5000, ot_tol = 1e-12)
  priv <- ot$.__enclos_env__$private
  priv$set_epsilon(1)
  ev <- priv$objective_eval()
  testthat::expect_identical(ls(ev$grad), add_1)
  loss <- ot$loss
  g <- torch::autograd_grad(loss, priv$weights[[add_1]])[[1]]
  testthat::expect_equal(as.numeric(ev$grad[[add_1]]), as.numeric(g),
                         tolerance = 1e-10)
  # torch gives a float32 loss when a number is on the left, so check the value
  # against the sum of the terms too
  testthat::expect_equal(as.numeric(ev$value), as.numeric(loss), tolerance = 1e-6)
  ot_a <- priv$ot_objects[[ls(OTProblem(m1, m2)$.__enclos_env__$private$problems)]]
  ot_b <- priv$ot_objects[[ls(OTProblem(m1, m3)$.__enclos_env__$private$problems)]]
  s_a <- as.numeric(causalOT:::oop_loss_select(ot_a))
  s_b <- as.numeric(causalOT:::oop_loss_select(ot_b))
  testthat::expect_equal(as.numeric(ev$value), 2 * s_a + 0.5 * s_b + 3,
                         tolerance = 1e-10)

  # coefficients that float32 can't hold
  ot <- 0.3 * OTProblem(m1, m2) - 0.1 * OTProblem(m1, m3) + 0.7
  ot$setup_arguments(epsilon = 1, debias = TRUE, ot_niter = 5000, ot_tol = 1e-12)
  priv <- ot$.__enclos_env__$private
  priv$set_epsilon(1)
  ev <- priv$objective_eval()
  ot_a <- priv$ot_objects[[ls(OTProblem(m1, m2)$.__enclos_env__$private$problems)]]
  ot_b <- priv$ot_objects[[ls(OTProblem(m1, m3)$.__enclos_env__$private$problems)]]
  ev_a <- ot_a$value_grad("a", niter = 5000, tol = 1e-12)
  ev_b <- ot_b$value_grad("a", niter = 5000, tol = 1e-12)
  testthat::expect_equal(as.numeric(ev$value),
                         0.3 * as.numeric(ev_a$value) -
                           0.1 * as.numeric(ev_b$value) + 0.7,
                         tolerance = 1e-10)
  testthat::expect_equal(as.numeric(ev$grad[[add_1]]),
                         0.3 * as.numeric(ev_a$grad$a) -
                           0.1 * as.numeric(ev_b$grad$a),
                         tolerance = 1e-10)
})

testthat::test_that("objective_eval matches autograd with two adapted measures", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  w1 <- stats::rexp(10)
  w2 <- stats::rexp(12)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), weights = w1 / sum(w1),
                adapt = "weights", dtype = torch::torch_float64())
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1, weights = w2 / sum(w2),
                adapt = "weights", dtype = torch::torch_float64())
  m3 <- Measure(x = matrix(stats::rnorm(16), 8, 2) - 1,
                dtype = torch::torch_float64())
  add_1 <- rlang::obj_address(m1)
  add_2 <- rlang::obj_address(m2)

  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE, ot_niter = 5000, ot_tol = 1e-12)
  priv <- ot$.__enclos_env__$private
  priv$set_epsilon(1)
  ev <- priv$objective_eval()
  testthat::expect_setequal(ls(ev$grad), c(add_1, add_2))
  loss <- ot$loss
  g <- torch::autograd_grad(
    loss, list(priv$weights[[add_1]], priv$weights[[add_2]])
  )
  testthat::expect_equal(as.numeric(ev$value), as.numeric(loss), tolerance = 1e-10)
  testthat::expect_equal(as.numeric(ev$grad[[add_1]]), as.numeric(g[[1]]),
                         tolerance = 1e-10)
  testthat::expect_equal(as.numeric(ev$grad[[add_2]]), as.numeric(g[[2]]),
                         tolerance = 1e-10)

  # m2 is the target of the first term and the source of the second
  ot <- OTProblem(m1, m2) + OTProblem(m2, m3)
  ot$setup_arguments(epsilon = 1, debias = TRUE, ot_niter = 5000, ot_tol = 1e-12)
  priv <- ot$.__enclos_env__$private
  priv$set_epsilon(1)
  ev <- priv$objective_eval()
  testthat::expect_setequal(ls(ev$grad), c(add_1, add_2))
  loss <- ot$loss
  g <- torch::autograd_grad(
    loss, list(priv$weights[[add_1]], priv$weights[[add_2]])
  )
  testthat::expect_equal(as.numeric(ev$value), as.numeric(loss), tolerance = 1e-10)
  testthat::expect_equal(as.numeric(ev$grad[[add_1]]), as.numeric(g[[1]]),
                         tolerance = 1e-10)
  testthat::expect_equal(as.numeric(ev$grad[[add_2]]), as.numeric(g[[2]]),
                         tolerance = 1e-10)
})

testthat::test_that("objective_eval adds the value of a term with nothing adapted", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  w <- stats::rexp(10)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), weights = w / sum(w),
                adapt = "weights", dtype = torch::torch_float64())
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1,
                dtype = torch::torch_float64())
  m3 <- Measure(x = matrix(stats::rnorm(16), 8, 2) - 1,
                dtype = torch::torch_float64())
  add_1 <- rlang::obj_address(m1)

  ot <- OTProblem(m1, m2) + OTProblem(m2, m3) * 2
  ot$setup_arguments(epsilon = 1, debias = TRUE, ot_niter = 5000, ot_tol = 1e-12)
  priv <- ot$.__enclos_env__$private
  priv$set_epsilon(1)
  ev <- priv$objective_eval()
  testthat::expect_identical(ls(ev$grad), add_1)
  loss <- ot$loss
  g <- torch::autograd_grad(loss, priv$weights[[add_1]])[[1]]
  testthat::expect_equal(as.numeric(ev$value), as.numeric(loss), tolerance = 1e-10)
  testthat::expect_equal(as.numeric(ev$grad[[add_1]]), as.numeric(g),
                         tolerance = 1e-10)

  # the constant term follows epsilon
  priv$set_epsilon(0.5)
  ev <- priv$objective_eval()
  priv$ot_update(only_params = FALSE)
  testthat::expect_equal(as.numeric(ev$value), as.numeric(ot$loss),
                         tolerance = 1e-10)

  # no terms left
  ot <- 0 * OTProblem(m1, m2) + 3
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  ev <- ot$.__enclos_env__$private$objective_eval()
  testthat::expect_identical(as.numeric(ev$value), 3)
  testthat::expect_identical(ls(ev$grad), character(0))
})

testthat::test_that("objective_eval says why it can't run", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  x1 <- matrix(stats::rnorm(20), 10, 2)
  x2 <- matrix(stats::rnorm(24), 12, 2) + 1
  m1 <- Measure(x = x1, adapt = "weights")
  m2 <- Measure(x = x2)

  # same adapted measure on both sides
  ot <- OTProblem(m1, m1)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_error(ot$.__enclos_env__$private$objective_eval(),
                         "same adapted measure on both sides")

  # nonlinear
  ot <- 1 / OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_error(ot$.__enclos_env__$private$objective_eval(),
                         "linear objective")

  # not debiased
  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = FALSE)
  testthat::expect_error(ot$.__enclos_env__$private$objective_eval(),
                         "requires debias = TRUE")

  # online costs
  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE, cost.online = "online")
  testthat::expect_error(ot$.__enclos_env__$private$objective_eval(),
                         "tensorized costs")

  # infinite epsilon
  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = Inf, debias = TRUE)
  ot$.__enclos_env__$private$set_epsilon(Inf)
  testthat::expect_error(ot$.__enclos_env__$private$objective_eval(),
                         "finite epsilon")

  # adapted supports
  m3 <- Measure(x = x1, adapt = "x")
  ot <- OTProblem(m3, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  testthat::expect_error(ot$.__enclos_env__$private$objective_eval(),
                         "adapt = 'weights'")
})

testthat::test_that("objective_kkt matches cot_ccp_kkt and sums over measures", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  w1 <- stats::rexp(10)
  w2 <- stats::rexp(12)
  x1 <- matrix(stats::rnorm(20), 10, 2)
  x2 <- matrix(stats::rnorm(24), 12, 2) + 1
  m1 <- Measure(x = x1, weights = w1 / sum(w1), adapt = "weights",
                dtype = torch::torch_float64())
  m2 <- Measure(x = x2, dtype = torch::torch_float64())
  add_1 <- rlang::obj_address(m1)

  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE, ot_niter = 5000, ot_tol = 1e-12)
  priv <- ot$.__enclos_env__$private
  priv$set_epsilon(1)
  ev <- priv$objective_eval()
  kkt <- priv$objective_kkt(ev)
  old <- causalOT:::cot_ccp_kkt(priv$ot_objects[[ls(priv$ot_objects)]])
  testthat::expect_named(old, c("kkt_constant", "kkt_max_deviation", "fw_gap"))
  testthat::expect_identical(kkt$fw_gap, old$fw_gap)
  testthat::expect_identical(kkt$per_measure[[add_1]], old)
  testthat::expect_identical(kkt$value, ev$value)
  testthat::expect_true(kkt$fw_gap > 0)

  # evaluates the objective if not given
  kkt2 <- priv$objective_kkt()
  testthat::expect_equal(kkt2$fw_gap, kkt$fw_gap, tolerance = 1e-10)

  # two adapted measures
  m3 <- Measure(x = x2, weights = w2 / sum(w2), adapt = "weights",
                dtype = torch::torch_float64())
  add_3 <- rlang::obj_address(m3)
  ot <- OTProblem(m1, m3)
  ot$setup_arguments(epsilon = 1, debias = TRUE, ot_niter = 5000, ot_tol = 1e-12)
  priv <- ot$.__enclos_env__$private
  priv$set_epsilon(1)
  ev <- priv$objective_eval()
  kkt <- priv$objective_kkt(ev)
  testthat::expect_named(kkt$per_measure, c(add_1, add_3))
  g1 <- as.numeric(ev$grad[[add_1]])
  g3 <- as.numeric(ev$grad[[add_3]])
  gap_1 <- sum(as.numeric(m1$weights) * g1) - min(g1)
  gap_3 <- sum(as.numeric(m3$weights) * g3) - min(g3)
  testthat::expect_equal(kkt$per_measure[[add_1]]$fw_gap, gap_1, tolerance = 1e-10)
  testthat::expect_equal(kkt$per_measure[[add_3]]$fw_gap, gap_3, tolerance = 1e-10)
  testthat::expect_equal(kkt$fw_gap, gap_1 + gap_3, tolerance = 1e-10)
})

testthat::test_that("solver_eligibility is TRUE for linear problems in the weights", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "weights")
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1)
  m3 <- Measure(x = matrix(stats::rnorm(16), 8, 2) - 1)
  m4 <- Measure(x = matrix(stats::rnorm(18), 9, 2) * 2, adapt = "weights")

  # one term
  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_true(priv$solver_eligibility("lbfgs"))
  testthat::expect_true(priv$solver_eligibility("frankwolfe"))
  testthat::expect_true(priv$solver_eligibility("mirror"))
  testthat::expect_true(priv$solver_eligibility("certificate"))

  # two terms sharing an adapted measure
  ot <- OTProblem(m1, m2) + OTProblem(m1, m3)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_true(priv$solver_eligibility("lbfgs"))
  testthat::expect_true(priv$solver_eligibility("frankwolfe"))
  testthat::expect_true(priv$solver_eligibility("mirror"))
  testthat::expect_true(priv$solver_eligibility("certificate"))

  # the gap check and the polish still need a single term
  testthat::expect_false(priv$optimality_check_eligible())
  testthat::expect_match(priv$polish_eligible(), "requires one debiased")

  # two adapted measures
  ot <- OTProblem(m1, m4)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_true(priv$solver_eligibility("lbfgs"))
  testthat::expect_true(priv$solver_eligibility("frankwolfe"))
  testthat::expect_true(priv$solver_eligibility("mirror"))
  testthat::expect_true(priv$solver_eligibility("certificate"))
  testthat::expect_false(priv$optimality_check_eligible())

  # a term with nothing adapted is a constant
  ot <- 2 * OTProblem(m1, m2) + OTProblem(m2, m3) + 1
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_true(priv$solver_eligibility("mirror"))
  testthat::expect_true(priv$solver_eligibility("certificate"))

  # COT solver names are not known here
  testthat::expect_error(priv$solver_eligibility("fixed_point"))
  testthat::expect_error(priv$solver_eligibility("polish"))
})

testthat::test_that("solver_eligibility says which shape blocks a solver", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "weights")
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1)
  m3 <- Measure(x = matrix(stats::rnorm(16), 8, 2) - 1)
  a <- OTProblem(m1, m2)
  b <- OTProblem(m1, m3)

  # nonlinear
  ot <- a * b
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_match(priv$solver_eligibility("mirror"),
                         "mirror requires a linear objective; found `OT\\(.*\\) \\* OT\\(.*`")
  testthat::expect_match(priv$solver_eligibility("certificate"),
                         "certificate requires a linear objective")
  testthat::expect_true(priv$solver_eligibility("lbfgs"))
  testthat::expect_true(priv$solver_eligibility("frankwolfe"))

  ot <- 1 / a
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_match(priv$solver_eligibility("mirror"), "found `1/OT\\(")
  testthat::expect_match(priv$solver_eligibility("certificate"), "linear objective")
  testthat::expect_true(priv$solver_eligibility("lbfgs"))
  testthat::expect_true(priv$solver_eligibility("frankwolfe"))

  # negative coefficients
  ot <- -a
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_match(priv$solver_eligibility("mirror"), "non-positive coefficients; found -1$")
  testthat::expect_match(priv$solver_eligibility("certificate"), "non-positive coefficients")
  testthat::expect_true(priv$solver_eligibility("lbfgs"))
  testthat::expect_true(priv$solver_eligibility("frankwolfe"))

  # with two terms the reason names the one that blocks
  key_b <- ls(b$.__enclos_env__$private$problems)
  ot <- a - b
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_match(priv$solver_eligibility("mirror"), "non-positive coefficients")
  testthat::expect_match(priv$solver_eligibility("mirror"), key_b, fixed = TRUE)
  testthat::expect_match(priv$solver_eligibility("certificate"), "non-positive coefficients")
  testthat::expect_true(priv$solver_eligibility("lbfgs"))
  testthat::expect_true(priv$solver_eligibility("frankwolfe"))

  # the terms cancel
  ot <- a - a
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_match(priv$solver_eligibility("mirror"), "at least one term")
  testthat::expect_match(priv$solver_eligibility("certificate"), "at least one term")

  # a term that isn't a Sinkhorn term
  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  priv$objective <- rlang::expr(
    !!priv$objective + oop_penalty_select(private$measure_penalties[["pen1"]])
  )
  testthat::expect_match(priv$solver_eligibility("mirror"), "penalty term pen1")
  testthat::expect_match(priv$solver_eligibility("certificate"), "penalty term pen1")
})

testthat::test_that("solver_eligibility says which measure blocks a solver", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  x1 <- matrix(stats::rnorm(20), 10, 2)
  x2 <- matrix(stats::rnorm(24), 12, 2) + 1
  m1 <- Measure(x = x1, adapt = "weights")
  m2 <- Measure(x = x2)

  # adapted supports
  m3 <- Measure(x = x1, adapt = "x")
  ot <- OTProblem(m3, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_match(priv$solver_eligibility("mirror"),
                         'requires adapt = "weights".*found adapt = "x"')
  testthat::expect_match(priv$solver_eligibility("certificate"), 'found adapt = "x"')
  testthat::expect_true(priv$solver_eligibility("lbfgs"))
  testthat::expect_true(priv$solver_eligibility("frankwolfe"))

  # nothing adapted
  m4 <- Measure(x = x1)
  ot <- OTProblem(m4, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_match(priv$solver_eligibility("mirror"), "no measure is adapted")
  testthat::expect_match(priv$solver_eligibility("certificate"), "no measure is adapted")

  # same adapted measure on both sides
  ot <- OTProblem(m1, m1)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_match(priv$solver_eligibility("mirror"),
                         "same adapted measure on both sides")
  testthat::expect_match(priv$solver_eligibility("certificate"),
                         "same adapted measure on both sides")
  testthat::expect_true(priv$solver_eligibility("lbfgs"))
  testthat::expect_true(priv$solver_eligibility("frankwolfe"))

  # balance constraints
  m5 <- Measure(x = x1, adapt = "weights", balance.functions = x1,
                target.values = colMeans(x2))
  ot <- OTProblem(m5, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_match(priv$solver_eligibility("mirror"), "balance constraints")
  testthat::expect_match(priv$solver_eligibility("certificate"), "balance constraints")
  testthat::expect_match(priv$polish_eligible(), "balance constraints")
  testthat::expect_false(priv$optimality_check_eligible())
  testthat::expect_true(priv$solver_eligibility("lbfgs"))
  testthat::expect_true(priv$solver_eligibility("frankwolfe"))
})

testthat::test_that("solver_eligibility says which option blocks a solver", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "weights")
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1)

  # before the OT objects exist
  ot <- OTProblem(m1, m2)
  priv <- ot$.__enclos_env__$private
  testthat::expect_match(priv$solver_eligibility("mirror"), "setup_arguments")

  # not debiased
  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = FALSE)
  priv <- ot$.__enclos_env__$private
  testthat::expect_match(priv$solver_eligibility("mirror"), "debias = TRUE")
  testthat::expect_match(priv$solver_eligibility("certificate"), "debias = TRUE")
  testthat::expect_true(priv$solver_eligibility("lbfgs"))
  testthat::expect_true(priv$solver_eligibility("frankwolfe"))

  # infinite and zero epsilon
  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  priv$set_epsilon(Inf)
  testthat::expect_match(priv$solver_eligibility("mirror"), "finite positive epsilon; found Inf")
  testthat::expect_match(priv$solver_eligibility("certificate"), "finite positive epsilon; found Inf")
  testthat::expect_false(priv$optimality_check_eligible())
  priv$set_epsilon(0)
  testthat::expect_match(priv$solver_eligibility("mirror"), "finite positive epsilon; found 0")
  testthat::expect_match(priv$solver_eligibility("certificate"), "finite positive epsilon; found 0")
  testthat::expect_true(priv$solver_eligibility("lbfgs"))
  testthat::expect_true(priv$solver_eligibility("frankwolfe"))

  # online costs only block the mirror
  ot <- OTProblem(m1, m2)
  ot$setup_arguments(epsilon = 1, debias = TRUE, cost.online = "online")
  priv <- ot$.__enclos_env__$private
  testthat::expect_match(priv$solver_eligibility("mirror"), "tensorized costs")
  testthat::expect_true(priv$solver_eligibility("certificate"))
  testthat::expect_true(priv$solver_eligibility("lbfgs"))
  testthat::expect_true(priv$solver_eligibility("frankwolfe"))
  testthat::expect_true(priv$optimality_check_eligible())
  testthat::expect_true(priv$polish_eligible())
})

testthat::test_that("the mirror solver stops with the eligibility reason", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261228)
  x <- matrix(stats::rnorm(20), 10, 2)
  y <- matrix(stats::rnorm(24), 12, 2) + 1
  opt <- cotOptions(lambda = 1, solver = "mirror", cost.online = "online", niter = 2L)
  cot <- causalOT:::COT$new(source = x, target = y, options = opt)
  testthat::expect_error(cot$solve(), "solver = 'ccp'.*requires tensorized costs")
})

testthat::test_that("adapted points match a fresh OT at finite epsilon", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261229)
  x1 <- matrix(stats::rnorm(20), 10, 2)
  x2 <- matrix(stats::rnorm(24), 12, 2) + 1
  z1 <- x1 * 0.7 + 0.5
  z2 <- x2 * 1.2 - 0.4
  w1 <- stats::rexp(10)
  w1 <- w1 / sum(w1)
  w2 <- stats::rexp(12)
  w2 <- w2 / sum(w2)
  h <- 1e-4

  for (online in c("tensorized", "online")) {
    for (side in c("1", "2", "both")) {
      lab <- paste(online, "side", side)
      move_1 <- side != "2"
      move_2 <- side != "1"
      m1 <- Measure(x = x1, weights = w1, adapt = if (move_1) "x" else "none",
                    dtype = torch::torch_float64())
      m2 <- Measure(x = x2, weights = w2, adapt = if (move_2) "x" else "none",
                    dtype = torch::torch_float64())
      ot <- OTProblem(m1, m2)
      ot$setup_arguments(epsilon = 1, debias = TRUE, cost.online = online,
                         ot_niter = 5000, ot_tol = 1e-12)
      ot$.__enclos_env__$private$set_epsilon(1)

      # solve at the first points, then move them
      ot$loss
      if (move_1) m1$x <- z1
      if (move_2) m2$x <- z2
      loss <- ot$loss
      loss$backward()

      x_t <- torch::torch_tensor(if (move_1) z1 else x1, dtype = torch::torch_float64(),
                                 requires_grad = move_1)
      y_t <- torch::torch_tensor(if (move_2) z2 else x2, dtype = torch::torch_float64(),
                                 requires_grad = move_2)
      fresh <- causalOT:::OT$new(x = x_t, y = y_t, a = w1, b = w2, epsilon = 1,
                                 debias = TRUE, tensorized = online)
      fresh$sinkhorn_opt(5000, 1e-12)
      loss_f <- causalOT:::sinkhorn_dist(fresh)
      loss_f$backward()

      testthat::expect_equal(loss$item(), loss_f$item(), tolerance = 1e-9, label = lab)

      # and a finite difference, which also catches a doubled gradient
      if (move_1) {
        g <- as.matrix(m1$x$grad)
        testthat::expect_equal(g, as.matrix(x_t$grad), tolerance = 1e-8, label = lab)
        e <- matrix(0, 10, 2)
        e[3, 1] <- h
        m1$x <- z1 + e
        up <- ot$loss$item()
        m1$x <- z1 - e
        down <- ot$loss$item()
        m1$x <- z1
        testthat::expect_equal(g[3, 1], (up - down) / (2 * h), tolerance = 1e-5,
                               label = paste(lab, "gradient in x"))
      }
      if (move_2) {
        g <- as.matrix(m2$x$grad)
        testthat::expect_equal(g, as.matrix(y_t$grad), tolerance = 1e-8, label = lab)
        e <- matrix(0, 12, 2)
        e[5, 2] <- h
        m2$x <- z2 + e
        up <- ot$loss$item()
        m2$x <- z2 - e
        down <- ot$loss$item()
        m2$x <- z2
        testthat::expect_equal(g[5, 2], (up - down) / (2 * h), tolerance = 1e-5,
                               label = paste(lab, "gradient in y"))
      }
    }
  }
})

testthat::test_that("adapted points match finite differences at infinite epsilon", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261230)
  x1 <- matrix(stats::rnorm(12), 6, 2)
  x2 <- matrix(stats::rnorm(14), 7, 2) + 1
  z1 <- x1 * 0.7 + 0.5
  z2 <- x2 * 1.2 - 0.4
  w1 <- stats::rexp(6)
  w1 <- w1 / sum(w1)
  w2 <- stats::rexp(7)
  w2 <- w2 / sum(w2)
  h <- 1e-5

  # the exact value for the Euclidean cost, straight from the points
  value <- function(x, y, debias) {
    D <- as.matrix(stats::dist(rbind(x, y)))
    s <- if (debias) c(w1, -w2) else NULL
    if (debias) -0.5 * sum(s * (D %*% s)) else sum(w1 * (D[1:6, 7:13] %*% w2))
  }

  for (online in c("tensorized", "online")) {
    for (debias in c(TRUE, FALSE)) {
      for (side in c("1", "2", "both")) {
        lab <- paste(online, "side", side, "debias", debias)
        move_1 <- side != "2"
        move_2 <- side != "1"
        m1 <- Measure(x = x1, weights = w1, adapt = if (move_1) "x" else "none",
                      dtype = torch::torch_float64())
        m2 <- Measure(x = x2, weights = w2, adapt = if (move_2) "x" else "none",
                      dtype = torch::torch_float64())
        ot <- OTProblem(m1, m2)
        ot$setup_arguments(epsilon = 1, debias = debias, cost.online = online,
                           cost.function = causalOT:::euclidean_cost)
        ot$.__enclos_env__$private$set_epsilon(Inf)
        if (move_1) m1$x <- z1
        if (move_2) m2$x <- z2
        x <- if (move_1) z1 else x1
        y <- if (move_2) z2 else x2
        loss <- ot$loss
        loss$backward()
        testthat::expect_equal(loss$item(), value(x, y, debias), tolerance = 1e-8,
                               label = lab)

        if (move_1) {
          fd <- matrix(0, 6, 2)
          for (k in seq_along(fd)) {
            up <- down <- x
            up[k] <- up[k] + h
            down[k] <- down[k] - h
            fd[k] <- (value(up, y, debias) - value(down, y, debias)) / (2 * h)
          }
          testthat::expect_equal(as.matrix(m1$x$grad), fd, tolerance = 1e-6,
                                 label = paste(lab, "gradient in x"))
        }
        if (move_2) {
          fd <- matrix(0, 7, 2)
          for (k in seq_along(fd)) {
            up <- down <- y
            up[k] <- up[k] + h
            down[k] <- down[k] - h
            fd[k] <- (value(x, up, debias) - value(x, down, debias)) / (2 * h)
          }
          testthat::expect_equal(as.matrix(m2$x$grad), fd, tolerance = 1e-6,
                                 label = paste(lab, "gradient in y"))
        }
      }
    }
  }
})

testthat::test_that("weight gradients at infinite epsilon are not doubled", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261231)
  x <- matrix(stats::rnorm(12), 6, 2)
  y <- matrix(stats::rnorm(14), 7, 2) + 1
  w1 <- stats::rexp(6)
  w1 <- w1 / sum(w1)
  w2 <- stats::rexp(7)
  w2 <- w2 / sum(w2)
  D <- as.matrix(stats::dist(rbind(x, y)))^2 / 2
  self_a <- as.numeric(D[1:6, 1:6] %*% w1)
  self_b <- as.numeric(D[7:13, 7:13] %*% w2)
  cross_a <- as.numeric(D[1:6, 7:13] %*% w2)
  cross_b <- as.numeric(t(D[1:6, 7:13]) %*% w1)

  for (online in c("tensorized", "online")) {
    # with and without gradients in the points
    for (points in c(FALSE, TRUE)) {
      for (debias in c(TRUE, FALSE)) {
        lab <- paste(online, "points", points, "debias", debias)
        x_t <- torch::torch_tensor(x, dtype = torch::torch_float64(), requires_grad = points)
        y_t <- torch::torch_tensor(y, dtype = torch::torch_float64(), requires_grad = points)
        a <- torch::torch_tensor(w1, dtype = torch::torch_float64(), requires_grad = TRUE)
        b <- torch::torch_tensor(w2, dtype = torch::torch_float64(), requires_grad = TRUE)
        ot <- causalOT:::OT$new(x = x_t, y = y_t, a = w1, b = w2, epsilon = Inf,
                                debias = debias, tensorized = online)
        ot$a <- a
        ot$b <- b
        causalOT:::inf_sinkhorn_dist(ot)$backward()
        testthat::expect_equal(as.numeric(a$grad), cross_a - debias * self_a,
                               tolerance = 1e-8, label = paste(lab, "a"))
        testthat::expect_equal(as.numeric(b$grad), cross_b - debias * self_b,
                               tolerance = 1e-8, label = paste(lab, "b"))
      }
    }
  }
})

testthat::test_that("update_points leaves the self cost of a fixed side alone", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261232)
  x <- torch::torch_tensor(matrix(stats::rnorm(20), 10, 2), dtype = torch::torch_float64())
  y <- torch::torch_tensor(matrix(stats::rnorm(24), 12, 2), dtype = torch::torch_float64())

  for (online in c("tensorized", "online")) {
    ot <- causalOT:::OT$new(x = x, y = y, epsilon = 1, debias = TRUE, tensorized = online)
    ot$sinkhorn_opt(1000, 1e-8)
    priv <- ot$.__enclos_env__$private
    testthat::expect_true(priv$g_yy_current(1e-8))
    C_xx <- ot$C_xx$data
    C_yy <- ot$C_yy$data

    testthat::expect_identical(ot$update_points(x + 1, y, moved = "x"), ot)
    testthat::expect_identical(ot$C_yy$data, C_yy)
    testthat::expect_false(identical(ot$C_xx$data, C_xx))
    testthat::expect_true(priv$g_yy_current(1e-8))

    C_xx <- ot$C_xx$data
    ot$update_points(x + 1, y * 2, moved = "y")
    testthat::expect_identical(ot$C_xx$data, C_xx)
    testthat::expect_false(identical(ot$C_yy$data, C_yy))
    testthat::expect_false(priv$g_yy_current(1e-8))

    testthat::expect_error(ot$update_points(x, y, moved = "z"), "subset")
  }

  # no self costs to update
  ot <- causalOT:::OT$new(x = x, y = y, epsilon = 1, debias = FALSE)
  ot$update_points(x + 1, y)
  testthat::expect_null(ot$C_xx)
  testthat::expect_null(ot$C_yy)
})

testthat::test_that("eval_lambda scores the candidate points", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261233)
  x1 <- matrix(stats::rnorm(20), 10, 2)
  x2 <- matrix(stats::rnorm(24), 12, 2) + 1
  z1 <- x1 * 0.7 + 0.5
  z2 <- x2 * 1.2 - 0.4

  for (online in c("tensorized", "online")) {
    for (eps in c(1, Inf)) {
      for (side in c("1", "2", "both")) {
        lab <- paste(online, "side", side, "epsilon", eps)
        move_1 <- side != "2"
        move_2 <- side != "1"
        m1 <- Measure(x = x1, adapt = if (move_1) "x" else "none",
                      dtype = torch::torch_float64())
        m2 <- Measure(x = x2, adapt = if (move_2) "x" else "none",
                      dtype = torch::torch_float64())
        ot <- OTProblem(m1, m2)
        ot$setup_arguments(epsilon = 1, debias = TRUE, cost.online = online)
        priv <- ot$.__enclos_env__$private
        priv$set_epsilon(eps)
        torch::torch_manual_seed(2)
        boot <- priv$draw_boot_measure()

        # the candidate isn't the point the measures are at
        wts <- priv$parameters_get_set(clone = TRUE)
        if (move_1) {
          wts[[rlang::obj_address(m1)]] <- torch::torch_tensor(z1, dtype = torch::torch_float64())
        }
        if (move_2) {
          wts[[rlang::obj_address(m2)]] <- torch::torch_tensor(z2, dtype = torch::torch_float64())
        }
        score <- priv$eval_lambda(wts, boot)

        w1 <- as.numeric(boot[[rlang::obj_address(m1)]])
        w2 <- as.numeric(boot[[rlang::obj_address(m2)]])
        fresh <- causalOT:::OT$new(x = if (move_1) z1 else x1, y = if (move_2) z2 else x2,
                                   a = w1 / sum(w1), b = w2 / sum(w2), epsilon = eps,
                                   debias = TRUE, tensorized = online)
        cur <- priv$ot_objects[[ls(priv$ot_objects)]]
        for (C in c("C_xy", "C_yx", "C_xx", "C_yy")) {
          if (online == "tensorized") {
            testthat::expect_equal(as.matrix(cur[[C]]$data), as.matrix(fresh[[C]]$data),
                                   tolerance = 1e-10, label = paste(lab, C))
          } else {
            testthat::expect_equal(as.matrix(cur[[C]]$data$x), as.matrix(fresh[[C]]$data$x),
                                   tolerance = 1e-10, label = paste(lab, C, "x"))
            testthat::expect_equal(as.matrix(cur[[C]]$data$y), as.matrix(fresh[[C]]$data$y),
                                   tolerance = 1e-10, label = paste(lab, C, "y"))
          }
        }
        # eval_lambda only solves to 1e-3 at finite epsilon
        fresh$sinkhorn_opt(5000, 1e-10)
        testthat::expect_equal(score, causalOT:::oop_loss_select(fresh)$item(),
                               tolerance = if (is.finite(eps)) 1e-2 else 1e-8,
                               label = lab)
      }
    }
  }
})

testthat::test_that("eval_lambda does not rebuild costs of weight-only problems", {
  testthat::skip_on_cran()
  causalOT:::torch_check()
  set.seed(20261234)
  m1 <- Measure(x = matrix(stats::rnorm(20), 10, 2), adapt = "x")
  m2 <- Measure(x = matrix(stats::rnorm(24), 12, 2) + 1)
  m3 <- Measure(x = matrix(stats::rnorm(16), 8, 2) - 1, adapt = "weights")
  a <- OTProblem(m1, m2)
  b <- OTProblem(m3, m2)
  key_a <- ls(a$.__enclos_env__$private$problems)
  key_b <- ls(b$.__enclos_env__$private$problems)
  ot <- a + b
  ot$setup_arguments(epsilon = 1, debias = TRUE)
  priv <- ot$.__enclos_env__$private
  priv$set_epsilon(Inf)
  ot_a <- priv$ot_objects[[key_a]]
  ot_b <- priv$ot_objects[[key_b]]
  old_a <- list(ot_a$C_xy$data, ot_a$C_yx$data, ot_a$C_xx$data)
  old_a_yy <- ot_a$C_yy$data
  old_b <- list(ot_b$C_xy$data, ot_b$C_yx$data, ot_b$C_xx$data, ot_b$C_yy$data)

  priv$eval_lambda(priv$parameters_get_set(clone = TRUE), priv$draw_boot_measure())
  testthat::expect_identical(
    list(ot_b$C_xy$data, ot_b$C_yx$data, ot_b$C_xx$data, ot_b$C_yy$data), old_b)
  testthat::expect_false(identical(ot_a$C_xy$data, old_a[[1]]))
  testthat::expect_false(identical(ot_a$C_yx$data, old_a[[2]]))
  testthat::expect_false(identical(ot_a$C_xx$data, old_a[[3]]))
  testthat::expect_identical(ot_a$C_yy$data, old_a_yy)
})
