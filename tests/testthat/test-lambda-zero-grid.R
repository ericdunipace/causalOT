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
  grid <- p$penalty_input_list$lambda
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
      e1 <- p1$weights_list[[which(p1$penalty_input_list$lambda == lam)]][[1L]]
      e2 <- p2$weights_list[[which(p2$penalty_input_list$lambda == lam)]][[1L]]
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
    grid <- opt$.__enclos_env__$private$penalty_input_list$lambda
    fit$grid_search(.rbf.eligible = grid == 0)
    testthat::expect_identical(opt$selected_lambda, 0)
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
  grid <- fit$.__enclos_env__$private$optimizer$.__enclos_env__$private$penalty_input_list$lambda
  testthat::expect_true(all(grid > 0))
  testthat::expect_length(grid, 8L)
})
