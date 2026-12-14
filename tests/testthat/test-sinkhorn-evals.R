testthat::test_that("optimizer info() counts Sinkhorn solves per lambda and delta", {
  causalOT:::torch_check()
  torch::torch_set_num_threads(1L)
  set.seed(20261213)
  x <- matrix(stats::rnorm(40), 20)
  y <- matrix(stats::rnorm(40, .5), 20)

  # lbfgs, no polish
  options <- causalOT::cotOptions(lambda = c(0.5, 1), solver = "lbfgs", polish = "none",
                                  niter = 5L,
                                  dtype = torch::torch_double(), device = torch::torch_device("cpu"))
  fit <- causalOT:::COT$new(x, y, options = options)
  fit$solve()
  info <- fit$.__enclos_env__$private$optimizer$info()
  testthat::expect_length(info$sinkhorn_evals, 2L)
  evals <- info$sinkhorn_evals[[1L]][[1L]]
  testthat::expect_named(evals, c("fit", "polish"))
  testthat::expect_true(all(unlist(info$sinkhorn_evals) == round(unlist(info$sinkhorn_evals))))
  testthat::expect_true(all(vapply(info$sinkhorn_evals, function(l) l[[1L]][["fit"]], numeric(1)) > 0))
  testthat::expect_true(all(vapply(info$sinkhorn_evals, function(l) l[[1L]][["polish"]], numeric(1)) == 0))

  # fixed point, polish auto
  options <- causalOT::cotOptions(lambda = 1, polish = "auto",
                                  dtype = torch::torch_double(), device = torch::torch_device("cpu"))
  fit <- causalOT:::COT$new(x, y, options = options)
  fit$solve()
  info <- fit$.__enclos_env__$private$optimizer$info()
  evals <- info$sinkhorn_evals[[1L]][[1L]]
  testthat::expect_true(all(evals == round(evals)))
  testthat::expect_gt(evals[["fit"]], 0)
  testthat::expect_gt(evals[["polish"]], 0)

  # fixed point, no polish; lambda = 0 is nearest-neighbour matching and records zeros
  options <- causalOT::cotOptions(lambda = c(0, 1), polish = "none",
                                  dtype = torch::torch_double(), device = torch::torch_device("cpu"))
  fit <- causalOT:::COT$new(x, y, options = options)
  fit$solve()
  info <- fit$.__enclos_env__$private$optimizer$info()
  testthat::expect_length(info$sinkhorn_evals, 2L)
  testthat::expect_equal(info$sinkhorn_evals[[1L]][[1L]], c(fit = 0, polish = 0))
  testthat::expect_gt(info$sinkhorn_evals[[2L]][[1L]][["fit"]], 0)
  testthat::expect_equal(info$sinkhorn_evals[[2L]][[1L]][["polish"]], 0)
})
