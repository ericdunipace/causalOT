testthat::test_that("default grid starts at lambda = 0 and fits it as exact NNM", {
  causalOT:::torch_check()
  torch::torch_set_num_threads(1L)
  set.seed(11)
  x <- matrix(rnorm(60), 30)
  y <- matrix(rnorm(80, .5), 40)
  C <- outer(rowSums(x^2), rowSums(y^2), "+") / 2 - tcrossprod(x, y)
  w_nnm <- tabulate(apply(C, 2, which.min), nrow(x)) / ncol(C)
  options <- causalOT::cotOptions(lambda = "auto",
    dtype = torch::torch_double(), device = torch::torch_device("cpu"))
  fit <- causalOT:::COT$new(x, y, options = options)
  p <- fit$.__enclos_env__$private$optimizer$.__enclos_env__$private
  grid <- p$hyper_input_list$epsilon
  d <- p$ot_objects[[ls(p$ot_objects)]]$diameter
  testthat::expect_length(grid, 8L)
  testthat::expect_identical(sum(grid == 0), 1L)
  testthat::expect_equal(sort(grid[is.finite(grid) & grid > 0]),
    exp(seq(log(d) - 13.82, log(d) + 9.21, length.out = 7L))[-1L])
  fit$solve()
  i0 <- which(grid == 0)
  w0 <- p$weights_list[[i0]][[1L]]
  w0 <- as.numeric(w0[[ls(w0)]]$to(device = "cpu"))
  testthat::expect_equal(w0, w_nnm, tolerance = 1e-14)
  testthat::expect_equal(p$final_loss[[i0]][[1L]], mean(apply(C, 2, min)), tolerance = 1e-12)
  testthat::expect_identical(p$reason_run[[i0]][[1L]], "ok")
  testthat::expect_true(p$converged_run[[i0]][[1L]])
  testthat::expect_identical(p$state_run[[i0]][[1L]]$polish$status, "nnm")
  testthat::expect_no_warning(fit$grid_search())
  scores <- fit$.__enclos_env__$private$optimizer$info()$hyperparam.metrics$lambda
  testthat::expect_true(is.finite(scores[[i0]]))
})

testthat::test_that("lambda = 0 does not change the fits at the other lambdas", {
  causalOT:::torch_check()
  torch::torch_set_num_threads(1L)
  set.seed(11)
  x <- matrix(rnorm(60), 30)
  y <- matrix(rnorm(80, .5), 40)
  for (solver in c("fixed_point", "lbfgs")) {
    with_zero <- causalOT:::COT$new(x, y, options = causalOT::cotOptions(
      lambda = c(0, .05, 2), solver = solver,
      dtype = torch::torch_double(), device = torch::torch_device("cpu")))
    without <- causalOT:::COT$new(x, y, options = causalOT::cotOptions(
      lambda = c(.05, 2), solver = solver,
      dtype = torch::torch_double(), device = torch::torch_device("cpu")))
    with_zero$solve()
    without$solve()
    p1 <- with_zero$.__enclos_env__$private$optimizer$.__enclos_env__$private
    p2 <- without$.__enclos_env__$private$optimizer$.__enclos_env__$private
    for (lam in c(.05, 2)) {
      e1 <- p1$weights_list[[which(p1$hyper_input_list$epsilon == lam)]][[1L]]
      e2 <- p2$weights_list[[which(p2$hyper_input_list$epsilon == lam)]][[1L]]
      testthat::expect_identical(as.numeric(e1[[ls(e1)]]$to(device = "cpu")),
        as.numeric(e2[[ls(e2)]]$to(device = "cpu")))
    }
  }
})

testthat::test_that("a selected lambda = 0 returns NNM weights for each solver and cost", {
  causalOT:::torch_check()
  torch::torch_set_num_threads(1L)
  set.seed(11)
  x <- matrix(rnorm(60), 30)
  y <- matrix(rnorm(80, .5), 40)
  C <- outer(rowSums(x^2), rowSums(y^2), "+") / 2 - tcrossprod(x, y)
  w_nnm <- tabulate(apply(C, 2, which.min), nrow(x)) / ncol(C)
  for (args in list(list(solver = "fixed_point"), list(solver = "lbfgs"),
                    list(cost.online = "online"))) {
    options <- do.call(causalOT::cotOptions, c(list(lambda = c(0, .05, 2),
      dtype = torch::torch_double(), device = torch::torch_device("cpu")), args))
    fit <- causalOT:::COT$new(x, y, options = options)
    fit$solve()
    opt <- fit$.__enclos_env__$private$optimizer
    grid <- opt$.__enclos_env__$private$hyper_input_list$epsilon
    fit$grid_search(.rbf.eligible = grid == 0)
    testthat::expect_identical(opt$selected_epsilon, 0)
    testthat::expect_identical(opt$info()$hyperparam.metrics$lambda.selector, "auto")
    testthat::expect_equal(fit$weights, w_nnm, tolerance = 1e-14)
  }
})

testthat::test_that("the treatment kernel score at lambda = 0 is the identity-kernel limit", {
  set.seed(3)
  x <- matrix(rnorm(40), 20)
  z <- rep(0:1, 10)
  C <- as.matrix(stats::dist(x))^2 / 2
  C <- C / stats::median(C[upper.tri(C)])
  s0 <- causalOT:::cot_trt_rbf_score(C, z, 0)
  small <- causalOT:::cot_trt_rbf_score(C, z, min(C[upper.tri(C)]) / 800)
  testthat::expect_true(is.finite(s0$score))
  testthat::expect_equal(s0$score, small$score, tolerance = 1e-12)
  testthat::expect_identical(s0$alpha, small$alpha)
})

testthat::test_that("balance functions keep the default grid strictly positive", {
  causalOT:::torch_check()
  set.seed(11)
  x <- matrix(rnorm(60), 30, dimnames = list(NULL, c("X1", "X2")))
  y <- matrix(rnorm(80, .5), 40, dimnames = list(NULL, c("X1", "X2")))
  options <- causalOT::cotOptions(lambda = "auto", balance.formula = "~X1+X2",
    dtype = torch::torch_double(), device = torch::torch_device("cpu"))
  fit <- causalOT:::COT$new(x, y, options = options)
  grid <- fit$.__enclos_env__$private$optimizer$.__enclos_env__$private$hyper_input_list$epsilon
  testthat::expect_true(all(grid > 0))
  testthat::expect_length(grid, 8L)
})

testthat::test_that("OTProblem loss works when epsilon = 0 is set", {
  causalOT:::torch_check()
  set.seed(11)
  n <- 30
  m <- 40
  d <- 2
  x <- matrix(stats::rnorm(n*d), n, d)
  y <- matrix(stats::rnorm(m*d, .5), m, d)
  C <- outer(rowSums(x^2), rowSums(y^2), "+") / 2 - tcrossprod(x, y)
  w_nnm <- tabulate(apply(C, 2, which.min), n) / m
  nnm <- mean(apply(C, 2, min))
  
  for (debias in c(TRUE, FALSE)) {
    for (cost.online in c("tensorized", "online")) {
      mx <- Measure(x = x, adapt = "weights", dtype = torch::torch_double())
      my <- Measure(x = y, dtype = torch::torch_double())
      ot <- OTProblem(mx, my)
      ot$setup_arguments(epsilon = 0, debias = debias, cost.online = cost.online)
      suppressWarnings(ot$solve())
      ot$choose_hyperparameters()
      testthat::expect_identical(ot$selected_epsilon, 0)
      testthat::expect_equal(as.numeric(mx$weights$detach()), w_nnm)
      testthat::expect_length(ot$loss$item(), 1L)
      testthat::expect_equal(ot$loss$item(), nnm, tolerance = 1e-10)
    }
  }
  
  # single precision
  mx <- Measure(x = x, adapt = "weights", dtype = torch::torch_float())
  my <- Measure(x = y, dtype = torch::torch_float())
  ot <- OTProblem(mx, my)
  ot$setup_arguments(epsilon = 0)
  suppressWarnings(ot$solve())
  ot$choose_hyperparameters()
  testthat::expect_equal(ot$loss$item(), nnm, tolerance = 1e-5)
})

testthat::test_that("OTProblem loss works when epsilon = 0 is selected", {
  causalOT:::torch_check()
  set.seed(11)
  n <- 30
  m <- 40
  d <- 2
  x <- matrix(stats::rnorm(n*d), n, d)
  y <- matrix(stats::rnorm(m*d, .5), m, d)
  C <- outer(rowSums(x^2), rowSums(y^2), "+") / 2 - tcrossprod(x, y)
  nnm <- mean(apply(C, 2, min))
  
  for (debias in c(TRUE, FALSE)) {
    mx <- Measure(x = x, adapt = "weights", dtype = torch::torch_double())
    my <- Measure(x = y, dtype = torch::torch_double())
    ot <- OTProblem(mx, my)
    ot$setup_arguments(epsilon = c(0, 1000), debias = debias)
    suppressWarnings(ot$solve(niter = 2L, torch_optim = torch::optim_rmsprop))
    set.seed(23)
    torch::torch_manual_seed(23)
    suppressWarnings(
      ot$choose_hyperparameters(n_boot_epsilon = 10L, epsilon_bootstrap = 0.1,
                                lambda.selector = "bootstrap")
    )
    testthat::expect_identical(ot$selected_epsilon, 0)
    testthat::expect_equal(ot$loss$item(), nnm, tolerance = 1e-10)
  }
})

testthat::test_that("exact OT distance works for weights that aren't NNM", {
  causalOT:::torch_check()
  testthat::skip_if_not_installed("approxOT")
  set.seed(11)
  n <- 30
  x <- matrix(stats::rnorm(n), n, 1)
  y <- matrix(stats::rnorm(n, .5), n, 1)
  # sorted matching is optimal in 1d with equal weights
  exact <- mean((sort(x) - sort(y))^2) / 2
  
  for (debias in c(TRUE, FALSE)) {
    for (cost.online in c("tensorized", "online")) {
      ot <- causalOT:::OT$new(x = x, y = y, epsilon = 0, debias = debias,
                              tensorized = cost.online,
                              dtype = torch::torch_double())
      ot$sinkhorn_opt()
      loss <- causalOT:::oop_loss_select(ot)
      testthat::expect_identical(length(dim(loss)), 0L)
      testthat::expect_equal(loss$item(), exact, tolerance = 1e-10)
      testthat::expect_equal(
        ot_distance(x, y, epsilon = 0, debias = debias, online.cost = cost.online),
        exact, tolerance = 1e-5)
    }
  }
  
  # single precision
  ot <- causalOT:::OT$new(x = x, y = y, epsilon = 0, dtype = torch::torch_float())
  testthat::expect_equal(causalOT:::oop_loss_select(ot)$item(), exact,
                         tolerance = 1e-5)
})

testthat::test_that("composite OTProblem loss works when epsilon = 0 is selected", {
  causalOT:::torch_check()
  testthat::skip_if_not_installed("approxOT")
  set.seed(11)
  d <- 2
  x1 <- matrix(stats::rnorm(20*d), 20, d)
  x2 <- matrix(stats::rnorm(25*d, -.3), 25, d)
  y <- matrix(stats::rnorm(30*d, .5), 30, d)
  C1 <- outer(rowSums(x1^2), rowSums(y^2), "+") / 2 - tcrossprod(x1, y)
  C2 <- outer(rowSums(x2^2), rowSums(y^2), "+") / 2 - tcrossprod(x2, y)
  
  m1 <- Measure(x = x1, adapt = "weights", dtype = torch::torch_double())
  m2 <- Measure(x = x2, adapt = "weights", dtype = torch::torch_double())
  my <- Measure(x = y, dtype = torch::torch_double())
  ot <- OTProblem(m1, my) + OTProblem(m2, my)
  ot$setup_arguments(epsilon = 0)
  suppressWarnings(ot$solve(niter = 2L, torch_optim = torch::optim_rmsprop))
  suppressWarnings(ot$choose_hyperparameters())
  testthat::expect_identical(ot$selected_epsilon, 0)
  
  b <- rep(1/30, 30)
  p1 <- approxOT::transport_plan_given_C(as.numeric(m1$weights$detach()), b, p = 1,
                                         cost = C1, method = "networkflow")
  p2 <- approxOT::transport_plan_given_C(as.numeric(m2$weights$detach()), b, p = 1,
                                         cost = C2, method = "networkflow")
  exact <- sum(C1[cbind(p1$from, p1$to)] * p1$mass) +
    sum(C2[cbind(p2$from, p2$to)] * p2$mass)
  testthat::expect_equal(ot$loss$item(), exact, tolerance = 1e-10)
  
  # NNM is the lower bound
  testthat::expect_gte(ot$loss$item(),
                       mean(apply(C1, 2, min)) + mean(apply(C2, 2, min)) - 1e-10)
})
