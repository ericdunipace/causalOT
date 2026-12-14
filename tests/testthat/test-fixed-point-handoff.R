testthat::test_that("fixed-point handoff stops no later and the polish finishes", {
  causalOT:::torch_check()
  torch::torch_set_num_threads(1L)
  set.seed(42)
  x <- matrix(rnorm(200), 100)
  y <- matrix(rnorm(200, .5), 100)
  fits <- lapply(c(1, 10), function(k) {
    opts <- causalOT::cotOptions(lambda = 1, polish = "auto",
      dtype = torch::torch_double(), device = torch::torch_device("cpu"),
      cost.online = "tensorized")
    fit <- causalOT:::COT$new(x, y, options = opts)
    fit$.__enclos_env__$private$optimizer$.__enclos_env__$private$polish_handoff <- k
    fit$solve()
    fit
  })
  info <- lapply(fits, function(f) f$.__enclos_env__$private$optimizer$info())
  testthat::expect_lte(info[[2]]$iterations[[1]][[1]], info[[1]]$iterations[[1]][[1]])
  testthat::expect_true(info[[2]]$polish[[1]][[1]]$status %in% c("refined", "already_optimal"))
})

testthat::test_that("fixed-point handoff is off without the polish", {
  causalOT:::torch_check()
  torch::torch_set_num_threads(1L)
  set.seed(42)
  x <- matrix(rnorm(200), 100)
  y <- matrix(rnorm(200, .5), 100)
  fits <- lapply(c(1, 10), function(k) {
    opts <- causalOT::cotOptions(lambda = 1, polish = "none",
      dtype = torch::torch_double(), device = torch::torch_device("cpu"),
      cost.online = "tensorized")
    fit <- causalOT:::COT$new(x, y, options = opts)
    fit$.__enclos_env__$private$optimizer$.__enclos_env__$private$polish_handoff <- k
    fit$solve()
    fit
  })
  info <- lapply(fits, function(f) f$.__enclos_env__$private$optimizer$info())
  testthat::expect_identical(info[[2]]$iterations, info[[1]]$iterations)
  testthat::expect_identical(fits[[2]]$weights, fits[[1]]$weights)
})