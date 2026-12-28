# COT general form using object oriented code and R6 classes

#' Measure
#'
#' An R6 class for representing empirical measures (data + weights) with optional
#' gradient-based adaptation via torch.
#'
#' @name Measure
#' @description Constructor for an R6 Measure object.
#' @details Use `Measure()` to construct a measure. The returned object supports
#'   active bindings like `$weights` and `$x`, and methods like `$detach()`. See below for defined methods and fields.
#' @examples
#' if(torch::torch_is_installed()) {
#' m <- Measure(x = matrix(0, 10, 2), adapt = "none",
#'              device = torch::torch_device("cpu"),
#'              dtype = torch::torch_double())
#' print(m)
#' m$x
#' m$x <- matrix(1,10,2) # must have same dimensions
#' m$x
#' m$weights
#' m$weights <- 1:10/sum(1:10)
#' m$weights
#'
#' # with gradients
#' m <- Measure(x = matrix(0, 10, 2),
#'              adapt = "weights",
#'              device = torch::torch_device("cpu"),
#'              dtype = torch::torch_double())
#' m$requires_grad # TRUE
#' m$requires_grad <- "none" # turns off
#' m$requires_grad # FALSE
#' m$requires_grad <- "x"
#' m$requires_grad # TRUE
#' m <- Measure(matrix(0, 10, 2), adapt = "none",
#'              device = torch::torch_device("cpu"),
#'              dtype = torch::torch_double())
#' m$grad # NULL
#' m <- Measure(matrix(0, 10, 2), adapt = "weights",
#'              device = torch::torch_device("cpu"),
#'              dtype = torch::torch_double())
#' loss <- sum(m$weights * 1:10)
#' loss$backward()
#' m$grad
#' # note the weights gradient is on the log softmax scale
#' #and the first parameter is fixed for identifiability
#' m$grad <- rep(1,9)
#' m$grad
#' }
cot_default_unit_id <- function(x, unit.id = NULL) {
  if (!is.null(unit.id)) {
    return(unit.id)
  }

  row_ids <- rownames(x)
  if (is.null(row_ids)) {
    return(NULL)
  }

  if (identical(row_ids, as.character(seq_len(NROW(x))))) {
    return(NULL)
  }

  row_ids
}

Measure_ <- R6::R6Class(
  "Measure", # change name later for Roxygen purposes
  public = {
    list(
      #' @field balance_functions the functions of the data that
      #' we want to adjust towards the targets
      balance_functions = "torch_tensor",

      #' @field balance_target the values the balance_functions are targeting
      balance_target = "vector",

      # values
      #' @field adapt What aspect of the data will be adapted. One of "none","weights", or "x".
      adapt = "character",

      #' @field device the [torch::torch_device()] of the data.
      device = "torch_device",

      #' @field dtype the [torch::torch_dtype] of the data.
      dtype = "torch_dtype",

      #' @field n the rows of the covariates, x.
      n = "integer",

      #' @field d the columns of the covariates, x.
      d = "integer",

      #' @field unit_id Optional unit identifiers for exact cross-support LOO exclusion.
      unit_id = NULL,

      #' @field probability_measure is the measure a probability measure?
      probability_measure = "logical",

      #' @description
      #' generates a deep clone of the object without gradients.
      detach = function() {
        #removes gradient calculation in copy
        orig_adapt <- self$adapt

        if (orig_adapt != "none") {
          if (orig_adapt == "weights") {
            private$mass_$requires_grad <- FALSE
          } else if (orig_adapt == "x") {
            private$data_$requires_grad <- FALSE
          }
        }

        temp_obj <- self$clone(deep = TRUE)

        if (orig_adapt != "none") {
          temp_obj$adapt <- "none"
          if (orig_adapt == "weights") {
            private$mass_$requires_grad <- TRUE
          } else if (orig_adapt == "x") {
            private$data_$requires_grad <- TRUE
          }
        }
        return(temp_obj)
      },

      #' @description
      #' Makes a copy of the weights parameters.
      get_weight_parameters = function() {
        private$mass_$clone()
      },

      #' prints the measure object
      #' @param ... Not used
      print = function(...) {
        cat("Measure: ", rlang::obj_address(self), "\n", sep = "")
        cat("  x      : a ", self$n, "x", self$d, " matrix \n", sep = "")
        if (self$d > 5) {
          cat(
            "           ",
            paste(
              round(as_matrix(private$data_[1, 1:5]), digits = 2),
              collapse = ", "
            ),
            ", \u2026",
            "\n",
            sep = ""
          )
          if (self$n > 1) {
            cat(
              "           ",
              paste(
                round(as_matrix(private$data_[2, 1:5]), digits = 2),
                collapse = ", "
              ),
              ", \u2026",
              "\n",
              sep = ""
            )
          }
          if (self$n > 2) {
            cat(
              "           ",
              paste(
                round(as_matrix(private$data_[3, 1:5]), digits = 2),
                collapse = ", "
              ),
              ", \u2026",
              "\n",
              sep = ""
            )
          }
          if (self$n > 3) {
            cat(
              "           ",
              paste(
                round(as_matrix(private$data_[4, 1:5]), digits = 2),
                collapse = ", "
              ),
              ", \u2026",
              "\n",
              sep = ""
            )
          }
          if (self$n > 4) {
            cat(
              "           ",
              paste(
                round(as_matrix(private$data_[5, 1:5]), digits = 2),
                collapse = ", "
              ),
              ", \u2026",
              "\n",
              sep = ""
            )
          }
        } else {
          cat(
            "           ",
            paste(
              round(as_matrix(private$data_[1, 1:5]), digits = 2),
              collapse = ", "
            ),
            "\n",
            sep = ""
          )
          if (self$n > 1) {
            cat(
              "           ",
              paste(
                round(as_matrix(private$data_[2, 1:5]), digits = 2),
                collapse = ", "
              ),
              "\n",
              sep = ""
            )
          }
          if (self$n > 2) {
            cat(
              "           ",
              paste(
                round(as_matrix(private$data_[3, 1:5]), digits = 2),
                collapse = ", "
              ),
              "\n",
              sep = ""
            )
          }
          if (self$n > 3) {
            cat(
              "           ",
              paste(
                round(as_matrix(private$data_[4, 1:5]), digits = 2),
                collapse = ", "
              ),
              "\n",
              sep = ""
            )
          }
          if (self$n > 4) {
            cat(
              "           ",
              paste(
                round(as_matrix(private$data_[5, 1:5]), digits = 2),
                collapse = ", "
              ),
              "\n",
              sep = ""
            )
          }
        }
        if (self$n > 5) {
          cat("           \u22EE \n")
          # cat("           .\n")
          # cat("           .\n")
        }
        if (self$n > 5) {
          cat(
            "  weights: ",
            paste(
              round(t(as_numeric(self$weights[1:5])), digits = 2),
              collapse = ", "
            ),
            ", \u2026",
            "\n",
            sep = ""
          )
        } else {
          cat(
            "  weights: ",
            paste(
              round(t(as_numeric(self$weights[1:5])), digits = 2),
              collapse = ", "
            ),
            "\n",
            sep = ""
          )
        }
        if (all(as_logical(!is.na(self$balance_target)))) {
          cat("  balance: ", "\n", sep = "")
          cat(
            "   funct.: ",
            paste(
              round(as_matrix(self$balance_functions[1, 1:5]), digits = 2),
              collapse = ", "
            ),
            "\n",
            sep = ""
          )
          cat(
            "   target: ",
            paste(
              round(t(as_numeric(self$balance_target[1:5])), digits = 2),
              collapse = ", "
            ),
            " \u2026",
            "\n",
            sep = ""
          )
        }
        cat("  adapt  : ", self$adapt, "\n", sep = "")
        cat("  dtype  : ", capture.output(self$dtype), "\n", sep = "")
        cat("  device : ", capture.output(self$device), "\n", sep = "")
      },

      #' Constructor function
      #' @param x The data points
      #' @param weights The empirical measure. If NULL, assigns equal weight to each observation
      #' @param probability.measure Is the empirical measure a probability measure? Default is TRUE.
      #' @param adapt Should we try to adapt the data ("x"), the weights ("weights"), or neither ("none"). Default is "none".
      #' @param balance.functions A matrix of functions of the covariates to target for mean balance. If NULL and `target.values` are provided, will use the data in `x`.
      #' @param target.values The targets for the balance functions. Should be the same length as columns in `balance.functions.`
      #' @param dtype The [torch::torch_dtype] or NULL.
      #' @param device The device to have the data on. Should be result of [torch::torch_device()] or NULL. NULL uses the CPU.
      initialize = function(
        x,
        weights = NULL,
        probability.measure = TRUE,
        adapt = c("none", "weights", "x"),
        balance.functions = NA_real_,
        target.values = NA_real_,
        unit.id = NULL,
        dtype = NULL,
        device = NULL
      ) {
        unit_id_input <- cot_default_unit_id(x, unit.id = unit.id)
        # browser()
        if (!is.matrix(x)) {
          x <- as.matrix(x)
        }
        self$d <- ncol(x)
        self$n <- nrow(x)
        if (!is.null(unit_id_input)) {
          if (length(unit_id_input) != self$n) {
            stop("Argument 'unit.id' must have length equal to nrow(x).")
          }
          self$unit_id <- as.character(unit_id_input)
        } else {
          self$unit_id <- NULL
        }

        self$adapt <- match.arg(adapt)
        self$probability_measure <- isTRUE(probability.measure)

        self$device <- cuda_device_check(device)
        self$dtype <- cuda_dtype_check(dtype, self$device)
        # device
        # if (is.null(device)) {
        #   cuda_opt <- torch::cuda_is_available() && torch::cuda_device_count() >= 1
        #   if (cuda_opt) {
        #     self$device <-  torch::torch_device("cuda")
        #   } else {
        #     self$device <-  torch::torch_device("cpu")
        #   }
        # } else {
        #   stopifnot("device argument must be NULL or an object of class 'torch_device'" = torch::is_torch_device(device))
        #   self$device <- device
        # }
        #
        # #dtype
        # if ( is.null(dtype) ) {
        #   if (grepl("cuda", capture.output(print(self$device)) ) ) {
        #     dtype <- torch::torch_float()
        #   } else {
        #     dtype <- torch::torch_double()
        #   }
        # }
        # stopifnot("Argument 'dtype' must be of class 'torch_dtype'. Please see '?torch_dtype' for more info." = torch::is_torch_dtype(dtype))
        #
        # set data
        private$data_ <- torch::torch_tensor(
          x,
          dtype = self$dtype,
          device = self$device
        )$contiguous()

        if (self$adapt == "x") {
          if (!private$data_$requires_grad) private$data_$requires_grad <- TRUE
        }

        # browser()
        self$balance_target <- as.numeric(target.values)
        if (self$adapt == "none") {
          self$balance_target <- NA_real_
        }
        if (missing(balance.functions)) {
          balance.functions <- NA_real_
        }
        if (all(is.na(self$balance_target)) || self$adapt == "none") {
          balance.functions <- NA_real_
        }
        if (all(is.na(balance.functions)) && !all(is.na(self$balance_target))) {
          balance.functions <- private$data_
        }
        # browser()
        if (
          !inherits(balance.functions, "torch_tensor") &&
            !all(is.na(balance.functions))
        ) {
          self$balance_functions <- torch::torch_tensor(
            as.matrix(balance.functions),
            dtype = self$dtype,
            device = self$device
          )$contiguous()
        } else {
          self$balance_functions <- balance.functions
        }
        if (
          !inherits(self$balance_target, "torch_tensor") &&
            !all(is.na(self$balance_target))
        ) {
          self$balance_target <- torch::torch_tensor(
            self$balance_target,
            dtype = self$dtype,
            device = self$device
          )$contiguous()
        } else if (!all(is.na(self$balance_target))) {
          self$balance_target <- self$balance_target$to(
            device = self$device,
            dtype = self$dtype
          )$contiguous()
        }

        if (self$adapt == "x") {
          if (
            !all(is.na(self$balance_functions)) &&
              !self$balance_functions$requires_grad
          ) {
            self$balance_functions$requires_grad <- TRUE
          }
          if (!all(is.na(self$balance_functions))) {
            if (
              rlang::obj_address(private$data_) !=
                rlang::obj_address(self$balance_functions)
            ) {
              warning(
                "x and balance.functions may not come from same data. Adapting the two together may not make sense. If you would like x and balance.functions to have the same underlying data, you can either feed the same torch tensor into both or leave balance.functions blank and it will use the values in data by default if target.values are supplied."
              )
            }
          }
        }

        stopifnot(
          "Argument 'target.values' must be NA or the same length as the number of columns in 'balance.functions'." = all(is.na(
            self$balance_target
          )) ||
            length(self$balance_target) == ncol(self$balance_functions)
        )

        # adjust be Std Dev
        if (
          inherits(self$balance_target, "torch_tensor") &&
            !as.logical(all(is.na(self$balance_target$to(device = "cpu"))))
        ) {
          if (!self$adapt == "x") {
            sds <- self$balance_functions$std(1)
            self$balance_functions <- self$balance_functions / sds
            self$balance_target <- self$balance_target / sds
            non_zero_sd <- as.logical(0 < sds$to(device = "cpu"))
            if (sum(non_zero_sd) == 0) {
              warning(
                "All columns of balance.functions have zero variance. Balance functions not used."
              )
              self$balance_functions <- NA_real_
              self$balance_target <- NA_real_
            } else {
              sel_nz <- which(non_zero_sd)
              self$balance_functions <- self$balance_functions[,
                sel_nz,
                drop = FALSE
              ]
              self$balance_target <- self$balance_target[sel_nz]
            }
          }
        }

        weights <- check_weights(weights, private$data_, self$device)

        if (self$adapt == "weights") {
          # browser()
          private$mass_ <- torch::torch_zeros(
            length(weights) - 1L,
            dtype = self$dtype,
            device = self$device
          )
          private$get_mass_ <- function() {
            private$transform_(private$mass_)
          }
          private$assign_mass_ <- function(value) {
            # torch::autograd_set_grad_mode(enabled = FALSE)
            torch::with_no_grad({
              private$mass_$copy_(private$inv_transform_(value)$to(
                device = self$device
              ))
              if (!torch::is_undefined_tensor(private$mass_$grad)) {
                private$mass_$grad$copy_(0.0)
              }
            })
            # torch::autograd_set_grad_mode(enabled = TRUE)
          }

          private$mass_$requires_grad <- TRUE
        } else {
          private$get_mass_ <- function() {
            return(private$mass_)
          }
          private$assign_mass_ <- function(value) {
            private$mass_ <- value$to(device = self$device)
          }
        }

        if (self$probability_measure) {
          private$inv_transform_ <- function(value) {
            min_neg <- round(log(.Machine$double.xmin)) - 50.0
            logs <- torch::torch_log(value / sum(value))
            logs[logs < min_neg] <- min_neg
            logs <- logs[2:length(logs)] - logs[1]
            return(logs)
          }

          private$transform_ <- function(value) {
            full_param <- torch::torch_cat(
              list(
                torch::torch_zeros(
                  1L,
                  device = self$device,
                  dtype = value$dtype
                ),
                value
              )
            )
            return(full_param$log_softmax(1)$exp())
          }
        } else {
          private$inv_transform_ <- torch::torch_log
          private$transform_ <- torch::torch_exp
        }
        private$assign_mass_(weights)

        # assign initial values
        private$init_weights_ <- self$weights$detach()
        if (self$adapt == "none" || self$adapt == "weights") {
          private$init_data_ <- private$data_
        } else if (self$adapt == "x") {
          private$init_data_ <- private$data_$detach()$clone()
        } else {
          stop("adapt hasn't been properly set!")
        }
        if (torch::cuda_is_available()) {
          torch::cuda_empty_cache()
        }
        return(invisible(self))
      }
    )
  },
  active = {
    list(
      #' @field grad gets or sets gradient
      grad = function(value) {
        # return grad values as appropriate
        if (missing(value)) {
          if (self$adapt == "none") {
            return(NULL)
          } else if (self$adapt == "x") {
            return(private$data_$grad)
          } else if (self$adapt == "weights") {
            return(private$mass_$grad)
          }
        }

        # save grad values
        torch::with_no_grad({
          if (!is_torch_tensor(value)) {
            value <- torch::torch_tensor(
              value,
              dtype = self$dtype,
              device = self$device
            )
          }
          if (self$adapt == "none") {
            stop("No elements of this Measure object have gradients")
          } else if (self$adapt == "x") {
            l_v <- length(value)
            dim_v <- dim(value)

            if (
              any(dim_v != c(self$n, self$d)) &&
                l_v != self$d &&
                l_v != self$d * self$n
            ) {
              stop(sprintf(
                "Length of input for the `x` gradients must be of length %s or %s. Alternatively, better to supply a matrix of dimension %s by %s directly.",
                self$d,
                self$d * self$n,
                self$n,
                self$d
              ))
            }

            private$data_$grad <- value$to(device = private$data_$device)
          } else if (self$adapt == "weights") {
            l_v <- length(value)

            if (l_v != (self$n - 1)) {
              stop(sprintf(
                "Input value must be of length %s for the weight gradients. The first value is fixed to make the vector identifiable and thus does not have a gradient.",
                self$n - 1
              ))
            }

            private$mass_$grad <- value$to(device = private$mass_$device)
          }
        })
      },

      #' @field init_weights returns the initial value of the weights
      init_weights = function(value) {
        if (!missing(value)) {
          stop(
            "Can't change the initial weights. Try setting the weights by using the `$weights` operator."
          )
        }
        return(private$init_weights_$clone())
      },

      #' @field init_data returns the initial value of the data
      init_data = function(value) {
        if (!missing(value)) {
          stop(
            "Can't change the initial values. Try setting the data by using the `$x` operator."
          )
        }
        return(private$init_data_$clone())
      },

      #' @field requires_grad checks or turns on/off gradient
      requires_grad = function(value) {
        if (missing(value)) {
          rg <- switch(self$adapt, "none" = FALSE, TRUE)
          return(rg)
        }
        value <- match.arg(value, c("none", "weights", "x"))
        if (value == "none") {
          if (self$adapt == "weights") {
            private$mass_$requires_grad <- FALSE
          } else if (self$adapt == "x") {
            private$data_$requires_grad <- FALSE
          }
          self$adapt <- "none"
        } else if (value == "x") {
          if (self$adapt == "weights") {
            warning(
              "Turning off gradients for weights and turning on for x values."
            )
            private$mass_$requires_grad <- FALSE
          } else if (self$adapt == "x") {
            warning("Gradients already on for the x values.")
          }
          private$data_$requires_grad <- TRUE
          self$adapt <- "x"
        } else if (value == "weights") {
          if (self$adapt == "x") {
            warning(
              "Turning off gradients for x values and turning on for weights"
            )
            private$data_$requires_grad <- FALSE
          } else if (self$adapt == "weights") {
            warning("Gradients already on for the weights.")
          }
          if (self$adapt != "weights") {
            private$get_mass_ <- function() {
              private$transform_(private$mass_)
            }
            private$assign_mass_ <- function(value) {
              # torch::autograd_set_grad_mode(enabled = FALSE)
              torch::with_no_grad({
                private$mass_$copy_(private$inv_transform_(value)$to(
                  device = self$device
                ))
              })
              # torch::autograd_set_grad_mode(enabled = TRUE)
            }

            if (self$probability_measure) {
              private$inv_transform_ <- function(value) {
                min_neg <- round(log(.Machine$double.xmin)) - 50.0
                logs <- torch::torch_log(value / sum(value))
                logs[logs < min_neg] <- min_neg
                logs <- logs[2:length(logs)] - logs[1]
                return(logs)
              }

              private$transform_ <- function(value) {
                full_param <- torch::torch_cat(
                  list(torch::torch_zeros(1L, dtype = value$dtype), value)
                )
                return(full_param$log_softmax(1)$exp())
              }
            } else {
              private$inv_transform_ <- torch::torch_log
              private$transform_ <- torch::torch_exp
            }

            private$assign_mass_(self$weights)
          }
          private$mass_$requires_grad <- TRUE
          self$adapt <- "weights"
        }
      },

      #' @field weights gets or sets weights
      weights = function(value) {
        if (missing(value)) {
          return(private$get_mass_())
        }
        stopifnot("Input is NA" = !isTRUE(all(is.na(value))))
        stopifnot("Input is NULL" = !isTRUE(is.null(value)))
        stopifnot(
          "Input value is not same length as nrows of data" = (length(value) ==
            self$n)
        )

        # browser()
        if (!inherits(value, "torch_tensor")) {
          value <- torch::torch_tensor(
            value,
            dtype = private$mass_$dtype,
            device = self$device
          )$contiguous()
        } else {
          stopifnot(
            "Input tensor and original weights have different dtypes! " = isTRUE(
              value$dtype == private$mass_$dtype
            )
          )
          if (isFALSE(value$device == private$mass_$device)) {
            value <- value$to(device = private$mass_$device)
          }
        }

        if (self$probability_measure) {
          stopifnot(
            "supplied weights must be >=0" = all(as.logical((value >= 0)$to(
              device = "cpu"
            )))
          )
          if (as.logical((sum(value) != 1)$to(device = "cpu"))) {
            value <- (value / sum(value))$detach()
          }
        }

        private$assign_mass_(value)
      },

      #' @field x Gets or sets the data.
      x = function(value) {
        # return data tensor if no value provided
        if (missing(value)) {
          return(private$data_)
        }

        # check input data
        stopifnot("Input is NA" = !all(is.na(value)))
        stopifnot("Input is NULL" = !is.null(value))

        # check if input is tensor
        if (!inherits(value, "torch_tensor")) {
          value <- torch::torch_tensor(
            value,
            device = self$device,
            dtype = private$data_$dtype
          )
        } else {
          stopifnot(
            "Input tensor and original data have different dtypes! " = isTRUE(
              value$dtype == private$data_$dtype
            )
          )
        }

        # make sure dimensions are correct
        l_value <- length(value)

        if (l_value != (self$n * self$d)) {
          stop(sprintf(
            "Input must either be a matrix of dimension %s by %s or a vector with total length %s",
            self$n,
            self$d,
            self$n * self$d
          ))
        }

        dims_v <- dim(value)

        if (length(dims_v) != 2) {
          if (length(dims_y) > 2) {
            warning("Tensor being reshaped to a two dimensional tensor")
          }
          value <- value$view(c(self$n, self$d))
        }

        # set data
        # torch::autograd_set_grad_mode(enabled = FALSE)
        torch::with_no_grad({
          private$data_$copy_(value$to(device = self$device))
        })
        # torch::autograd_set_grad_mode(enabled = TRUE)

        # check if balance.function data is equal to data
        bf_not_equal_data <- isTRUE(
          rlang::obj_address(self$balance_functions) !=
            rlang::obj_address(private$data_)
        )

        if (bf_not_equal_data && !all(is.na(self$balance_functions))) {
          warning(
            "Measure data reset but not the balance_functions. You may need to manually reset this as well."
          )
        }
      }
    )
  },
  private = {
    list(
      # values
      data_ = "torch_tensor",
      init_data_ = "torch_tensor",
      init_weights_ = "torch_tensor",
      mass_ = "torch_tensor",

      # functions
      assign_mass_ = "function", #transforms if needed
      deep_clone = function(name, value) {
        if (inherits(value, "torch_tensor")) {
          value$clone()
        } else {
          value
        }
      },
      get_mass_ = "function", #transforms if needed
      inv_transform_ = "function", # needs inv log_softmax for prob measure
      transform_ = "function" # needs log_softmax
    )
  }
)

#' @rdname Measure
#' @param x The data points
#' @param weights The empirical measure. If NULL, assigns equal weight to each observation
#' @param probability.measure Is the empirical measure a probability measure? Default is TRUE.
#' @param adapt Should we try to adapt the data ("x"), the weights ("weights"), or neither ("none"). Default is "none".
#' @param balance.functions A matrix of functions of the covariates to target for mean balance. If NULL and `target.values` are provided, will use the data in `x`.
#' @param target.values The targets for the balance functions. Should be the same length as columns in `balance.functions.`
#' @param unit.id Optional unit identifiers. If NULL, non-automatic row names from `x` are used when available.
#' @param dtype The torch_tensor dtype or NULL.
#' @param device The device to have the data on. Should be result of [torch::torch_device()] or NULL. NULL uses the CPU.
#' @return Returns a `Measure` object
#' @export
Measure <- function(
  x,
  weights = NULL,
  probability.measure = TRUE,
  adapt = c("none", "weights", "x"),
  balance.functions = NA_real_,
  target.values = NA_real_,
  unit.id = NULL,
  dtype = NULL,
  device = NULL
) {
  return(Measure_$new(
    x = x,
    weights = weights,
    probability.measure = probability.measure,
    adapt = adapt,
    balance.functions = balance.functions,
    target.values = target.values,
    unit.id = unit.id,
    dtype = dtype,
    device = device
  ))
}

#' Internal function to select appropriate loss function
#'
#' @description Selects exact, sinkhorn, or energy distance losses depending on value
#' of penalty parameter
#'
#' @param ot an OT object
#' @keywords internal
oop_loss_select <- function(ot) {
  lambda <- ot$epsilon
  if (as.numeric(lambda) == 0) {
    return(exact_ot_dist(ot))
  } else if (is.finite(lambda)) {
    return(sinkhorn_dist(ot))
  } else if (is.infinite(lambda)) {
    return(inf_sinkhorn_dist(ot))
  }
}

# Frank-Wolfe gap and KKT residuals for weights w with gradient g. At an optimum
# g is constant on the support of w and no smaller anywhere else
weight_kkt <- function(w, g, support.tol = 1e-10) {
  active <- as.logical((w > support.tol)$to(device = "cpu"))
  kappa <- if (any(active)) {
    (w[active]$dot(g[active]) / w[active]$sum())$item()
  } else {
    NA_real_
  }
  kkt_dev <- if (any(active)) {
    (g[active] - kappa)$abs()$max()$item()
  } else {
    NA_real_
  }
  fw_gap <- (w$dot(g) - g$min())$item()
  list(kkt_constant = kappa, kkt_max_deviation = kkt_dev, fw_gap = fw_gap)
}

#' OTProblem
#'
#' An R6 class for creating optimal transport problems with two `Measure` objects.
#'
#' @name OTProblem
#' @description User-facing constructor for an R6 `OTProblem` object.
#' @details Use `OTProblem()` to construct an object of class
#' `OTProblem`. The component objects must be of class [Measure].
#'
#' The process of solving an OT problem involves three steps:
#' (1) setting up the problem by creating `Measure` objects and combining them into an `OTProblem` object,
#' (2) choosing the hyperparameters for the problem, and
#' (3) solving the problem by minimizing the objective function.
#'  The first step is done by creating `Measure` objects and
#'  then combining them into an `OTProblem` object using
#'  the `$add()`, `$subtract()`, `$multiply()`, and `$divide()` methods.
#'  The second step is done by calling the `$setup_arguments()` method on the `OTProblem` object.
#'  The third step is done by calling the `$solve()` method on the `OTProblem` object.
#'
#' @examples
#' if (torch::torch_is_installed()) {
#'   # setup measures
#'   x <- matrix(1, 100, 10)
#'   m1 <- Measure(x = x,
#'              device = torch::torch_device("cpu"),
#'              dtype = torch::torch_double())
#'
#'   y <- matrix(2, 100, 10)
#'   m2 <- Measure(x = y, adapt = "weights",
#'              device = torch::torch_device("cpu"),
#'              dtype = torch::torch_double())
#'
#'   z <- matrix(3,102, 10)
#'   m3 <- Measure(x = z,
#'              device = torch::torch_device("cpu"),
#'              dtype = torch::torch_double())
#'
#'   # setup OT problems
#'   ot1 <- OTProblem(m1, m2,
#'              device = torch::torch_device("cpu"),
#'              dtype = torch::torch_double())
#'   ot2 <- OTProblem(m3, m2,
#'              device = torch::torch_device("cpu"),
#'              dtype = torch::torch_double())
#'
#'   # you can add or subtract OTProblem objects into
#'   # a new OTProblem
#'   ot <- 0.5 * ot1 + 0.5 * ot2
#'   print(ot)
#'
#'   # Then you choose the hyperparameters
#'   ot$setup_arguments(epsilon = 1000)
#'
#'   # then you can solve the objective function
#'   ot$solve(niter = 1, torch_optim = torch::optim_rmsprop)
#'   }
OTProblem_ <- R6::R6Class(
  "OTProblem",
  public = {
    list(
      #' @field device the [torch::torch_device()] of the data.
      device = "torch_device",

      #' @field dtype the [torch::torch_dtype] of the data.
      dtype = "torch_dtype",

      #' @field selected_delta the delta value selected after `choose_hyperparameters`
      selected_delta = "numeric", # final delta

      #' @field selected_epsilon the epsilon value selected after `choose_hyperparameters`
      selected_epsilon = "numeric", # final epsilon

      #' @field polished_weights Float64 source weights of the selected fit when
      #' it was polished, otherwise `NULL`.
      polished_weights = NULL,

      #' @description
      #' adds `o2` to the `OTProblem`
      #' @param o2 A number or object of class `OTProblem`
      #' @examples
      #' # example code
      #' if (torch::torch_is_installed()) {
      #'  # setup measures
      #'  x <- matrix(1, 100, 10)
      #'  m1 <- Measure(x = x,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #'  y <- matrix(2, 100, 10)
      #'  m2 <- Measure(x = y,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #'  z <- matrix(3,102, 10)
      #'
      #'  m3 <- Measure(x = z,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #' # setup OT problems
      #'  ot1 <- OTProblem(m1, m2)
      #'
      #'  ot2 <- OTProblem(m3, m2)
      #'
      #'  print(ot1)
      #'  print(ot2)
      #'
      #'  ot1$add(ot2)
      #'
      #'  print(ot1)
      #'  print(ot2)
      #'
      #' }
      add = function(o2) {
        private$unaryop(o2, "+")
      },

      #' @description
      #' subtracts `o2` from `OTProblem`
      #' @param o2 A number or object of class `OTProblem`
      #' @examples
      #' if (torch::torch_is_installed()) {
      #'  # setup measures
      #'  x <- matrix(1, 100, 10)
      #'  m1 <- Measure(x = x,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #'  y <- matrix(2, 100, 10)
      #'  m2 <- Measure(x = y,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #'  z <- matrix(3,102, 10)
      #'
      #'  m3 <- Measure(x = z,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #' # setup OT problems
      #'  ot1 <- OTProblem(m1, m2)
      #'
      #'  ot2 <- OTProblem(m3, m2)
      #'
      #'  print(ot1)
      #'  print(ot2)
      #'
      #'  ot1$subtract(ot2)
      #'
      #'  print(ot1)
      #'  print(ot2)
      #'
      #' }
      subtract = function(o2) {
        private$unaryop(o2, "-")
      },

      #' @description
      #' multiplies `OTProblem` by `o2`
      #' @param o2 A number or object of class OTProblem
      #' @examples
      #' if (torch::torch_is_installed()) {
      #'  # setup measures
      #'  x <- matrix(1, 100, 10)
      #'  m1 <- Measure(x = x,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #'  y <- matrix(2, 100, 10)
      #'  m2 <- Measure(x = y,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #'  z <- matrix(3,102, 10)
      #'
      #'  m3 <- Measure(x = z,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #' # setup OT problems
      #'  ot1 <- OTProblem(m1, m2)
      #'
      #'  ot2 <- OTProblem(m3, m2)
      #'
      #'  print(ot1)
      #'  print(ot2)
      #'
      #'  ot1$multiply(ot2)
      #'
      #'  print(ot1)
      #'  print(ot2)
      #'
      #' }
      multiply = function(o2) {
        private$unaryop(o2, "*")
      },

      #' @description
      #' divides OTProblem by agument `o2`
      #' @param o2 A number or object of class OTProblem
      #' @examples
      #' if (torch::torch_is_installed()) {
      #'  # setup measures
      #'  x <- matrix(1, 100, 10)
      #'  m1 <- Measure(x = x,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #'  y <- matrix(2, 100, 10)
      #'  m2 <- Measure(x = y,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #'  z <- matrix(3,102, 10)
      #'
      #'  m3 <- Measure(x = z,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #' # setup OT problems
      #'  ot1 <- OTProblem(m1, m2)
      #'
      #'  ot2 <- OTProblem(m3, m2)
      #'
      #'  print(ot1)
      #'  print(ot2)
      #'
      #'  ot1$divide(ot2)
      #'
      #'  print(ot1)
      #'  print(ot2)
      #'
      #' }
      divide = function(o2) {
        private$unaryop(o2, "/")
      },

      #' @description
      #' prints the OT problem object
      #' @param ... Not used at this time
      print = function(...) {
        obj <- rlang::expr_text(private$objective)
        obj <- gsub("oop_loss_select", "OT", obj)
        obj <- gsub('private$ot_objects[[\"', "", obj, fixed = TRUE)
        obj <- gsub('\"]]', "", obj, fixed = TRUE)
        obj <- gsub("\n +", "", obj)
        obj <- gsub("+ ", "+\n  ", obj, fixed = TRUE)
        obj <- gsub("- ", "-\n  ", obj, fixed = TRUE)
        cat("OT Problem: \n")
        cat("  ", obj, "\n", sep = "")
      },

      #' @description
      #' Constructor method
      #' @param measure_1 An object of class [Measure]
      #' @param measure_2 An object of class [Measure]
      #' @param ... Not used at this time
      #' @return An R6 object of class `OTProblem`
      initialize = function(measure_1, measure_2) {
        # browser()
        add_1 <- rlang::obj_address(measure_1)
        add_2 <- rlang::obj_address(measure_2)
        addresses <- c(add_1, add_2)
        address_names <- paste0(addresses, collapse = ", ")

        stopifnot(
          "argument 'measure_1' must be of class 'Measure'" = inherits(
            measure_1,
            "Measure"
          )
        )
        stopifnot(
          "argument 'measure_2' must be of class 'Measure'" = inherits(
            measure_2,
            "Measure"
          )
        )

        dtype <- measure_1$dtype
        device <- measure_1$device

        if (isFALSE(measure_2$dtype == dtype)) {
          stop(sprintf(
            "Measures must have same data type! measure_1 is of type %s, while measure_2 is of type %s.",
            dtype,
            measure_2$dtype
          ))
        }
        if (!(measure_2$device == device)) {
          # can't use != with torch device
          stop(sprintf(
            "Measures should be on same device! measure_1 is is on device %s, while measure_2 is on device %s.",
            device,
            measure_2$device
          ))
        }
        if (measure_1$d != measure_2$d) {
          stop(sprintf(
            "Measures should have the same number of columns! measure_1 has %s columns, while measure_2 has %s columns.",
            measure_1$d,
            measure_2$d
          ))
        }

        self$dtype <- dtype
        self$device <- device

        #environment with names as obj_add, and measures as elements of environment
        private$measures <- rlang::env(
          !!add_1 := measure_1,
          !!add_2 := measure_2
        )
        private$measure_order <- unique(addresses)

        # env with names as obj_add1, obj_add2 (sorted),
        #contains vector with c(obj_add1, obj_add2)
        private$problems <- rlang::env(!!address_names := addresses)

        # envionrment with names as obj_add1, obj_add2 (sorted), then a list with f, g duals
        # self$duals <- rlang::env(!!address_names := list(!!addresses[1] := torch::torch_zeros(private$measures[[addresses[1] ]]$n, device = device, dtype = dtype)),
        #                          !!addresses[2] := torch::torch_zeros(private$measures[[addresses[2] ]]$n, device = device, dtype = dtype) )

        # ot_objects
        # envionrment with names as obj_add1, obj_add2 (sorted), with OT class objects
        private$ot_objects <- rlang::env()

        # target_objects
        # envionrment with names as obj_add1, obj_add2 (sorted), with list of balance.functions, means and delta values
        private$target_objects <- rlang::env()

        # hyperparameter lists
        private$hyper_list <- list(epsilon = NA_real_, delta = NA_real_)
        private$hyper_input_list <- list(epsilon = NA_real_, delta = NA_real_)

        # parameter list initialize
        private$parameters <- list()

        private$objective <- rlang::expr(
          oop_loss_select(private$ot_objects[[!!address_names]])
        )

        private$args_set <- FALSE
        private$opt <- private$sched <- NULL

        return(invisible(self))
      },

      #' @description
      #' Sets up the OT problems for the `OTProblem` object. This should be run before `choose_hyperparameters` and `solve`.
      #' @param epsilon Entropic regularization of the transport plan (larger =
      #'   smoother plan, more bias). Numeric candidates in solver cost units, or
      #'   `"auto"` to select one positive value before fitting using
      #'   pooled binary-label prediction. If omitted, a default grid is used.
      #' @param delta The constraint paramters to try for the balance function problems, if any.
      #' @param grid.length The number of hyperparameters to try if not provided
      #' @param cost.function The cost function for the data. Can be any function that takes arguments `x1`, `x2`, `p`. Defaults to the Euclidean distance.
      #' @param p The power to raise the cost matrix by. Default is 2
      #' @param cost.online Should online costs be used? Default is "auto" but "tensorized" stores the cost matrix in memory while "online" will calculate it on the fly.
      #' @param debias Should debiased a debiased `OTProblem` be used? Defaults to TRUE
      #' @param diameter Diameter of the cost function.
      #' @param ot_niter Number of iterations to run the solver
      #' @param ot_tol Sinkhorn tolerance: iterations stop once the largest change
      #' in the potentials is below `ot_tol * epsilon`.
      #' @return returns the object invisibly
      #'
      #' @examples
      #' if (torch::torch_is_installed()) {
      #'  # setup measures
      #'  x <- matrix(1, 100, 10)
      #'  m1 <- Measure(x = x,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'  y <- matrix(2, 100, 10)
      #'  m2 <- Measure(x = y, adapt = "weights",
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #'  ot <- OTProblem(m1, m2)
      #'  ot$setup_arguments(epsilon = 1000)
      #' }
      #' @param polish Primal weight refinement, `"auto"` or `"none"`; see [cotOptions()].
      #' @param lambda.selection.data Optional list containing pooled covariates `x`,
      #'   binary labels `z`, and optional unique `unit.id`. Covariates must have
      #'   the solver's feature order and scaling. For a single two-sample term,
      #'   labels can instead be inferred from measure membership; absent unit IDs,
      #'   this assumes independent samples. In a general OT problem these labels
      #'   represent sample membership, not necessarily causal treatment. The
      #'   caller chooses the pooling and labels for the intended comparison.
      #'   Shared IDs require explicit pooled data, and supplied IDs must be
      #'   unique. Identical covariate rows are not deduplicated. Composite
      #'   objectives require explicit data. RBF selection requires fixed
      #'   supports, uniform original masses, a conditionally negative definite cost, and two
      #'   observations per class.
      #' @param lambda.selector.control Selection controls; set `details = TRUE`
      #'   to retain the adaptive evaluation trace.
      #' @param lambda `r lifecycle::badge("deprecated")` Use `epsilon` instead.
      setup_arguments = function(
        epsilon,
        delta,
        grid.length = 7L,
        cost.function = NULL,
        p = 2,
        cost.online = "auto",
        debias = TRUE,
        diameter = NULL,
        ot_niter = 1000L,
        ot_tol = 1e-3,
        polish = c("none", "auto"),
        lambda.selection.data = NULL,
        lambda.selector.control = list(),
        lambda = deprecated()
      ) {
        if (lifecycle::is_present(lambda)) {
          lifecycle::deprecate_warn(
            when = "2.0.0",
            what = "OTProblem$setup_arguments(lambda)",
            with = "OTProblem$setup_arguments(epsilon)"
          )
          if (!missing(epsilon)) {
            stop("Give `epsilon` only; `lambda` is deprecated.")
          }
          epsilon <- lambda
        }
        adaptive_rbf <- !missing(epsilon) && identical(epsilon, "auto")
        private$polish_method <- match.arg(polish)
        private$polish_cache <- new.env(parent = emptyenv())
        private$reason_run <- list()
        private$polish_info <- private$polish_gap <- private$polish_weights <- list()
        self$polished_weights <- NULL
        private$converged_run <- private$iterations_run <- private$final_loss <- private$weights_list <- list()
        private$sinkhorn_floor_run <- list()
        private$sinkhorn_evals_run <- list()
        prob_names <- ls(private$problems)
        # Preserve original supports and masses before any optimization mutates them.
        private$rbf_prepared <- NULL
        private$rbf_adaptive <- NULL
        private$rbf_context_error <- NULL
        private$rbf_hard_error <- NULL
        private$rbf_dimension <- NULL
        private$rbf_cache <- new.env(parent = emptyenv())
        private$rbf_support_snapshot <- lapply(
          as.list(private$measures),
          function(m) {
            cot_to_numeric_matrix(m$x$detach())
          }
        )
        private$rbf_cost <- list(p = p, cost_function = cost.function)
        private$rbf_cost_reason <- NULL
        private$rbf_snapshot <- tryCatch(
          {
            measures <- lapply(ls(private$measures), function(k) {
              private$measures[[k]]
            })
            if (
              any(vapply(
                measures,
                function(m) identical(m$adapt, "x"),
                logical(1)
              ))
            ) {
              private$rbf_hard_error <- "RBF selection does not support adapt = 'x'."
              stop(private$rbf_hard_error)
            }
            if (
              any(vapply(
                measures,
                function(m) {
                  w <- as.numeric(m$init_weights$detach()$to(device = "cpu"))
                  any(!is.finite(w)) ||
                    max(abs(w - 1 / length(w))) > 1e-6 / length(w)
                },
                logical(1)
              ))
            ) {
              private$rbf_hard_error <- "RBF selection requires uniform original base observation weights."
              stop(private$rbf_hard_error)
            }
            dims <- vapply(
              measures,
              function(m) as.integer(m$x$size(2)),
              integer(1)
            )
            if (length(unique(dims)) != 1L) {
              private$rbf_hard_error <- "RBF selection requires a common covariate geometry."
              stop(private$rbf_hard_error)
            }
            private$rbf_dimension <- dims[1L]
            if (!is.null(lambda.selection.data)) {
              context <- cot_trt_rbf_context(
                lambda.selection.data$x,
                lambda.selection.data$z,
                lambda.selection.data$unit.id
              )
              if (ncol(context$x) != dims[1L]) {
                stop(
                  "lambda.selection.data must match the solver covariate dimension."
                )
              }
              context
            } else {
              if (
                length(prob_names) != 1L ||
                  !private$single_sinkhorn_term()
              ) {
                stop(
                  "Composite OT problems require explicit lambda.selection.data."
                )
              }
              adds <- private$problems[[prob_names[[1L]]]]
              if (identical(adds[[1L]], adds[[2L]])) {
                stop(
                  "RBF selection cannot infer labels from the same measure on both sides."
                )
              }
              a <- private$measures[[adds[[1L]]]]
              b <- private$measures[[adds[[2L]]]]
              for (ids in list(a$unit_id, b$unit_id)) {
                if (!is.null(ids) && (anyNA(ids) || anyDuplicated(ids))) {
                  stop(
                    "Inference requires unique, nonmissing unit IDs within each measure."
                  )
                }
              }
              if (
                !is.null(a$unit_id) &&
                  !is.null(b$unit_id) &&
                  length(intersect(a$unit_id, b$unit_id))
              ) {
                stop(
                  "Overlapping unit IDs require explicit lambda.selection.data."
                )
              }
              xa <- cot_to_numeric_matrix(a$x$detach())
              xb <- cot_to_numeric_matrix(b$x$detach())
              ids <- if (!is.null(a$unit_id) && !is.null(b$unit_id)) {
                c(a$unit_id, b$unit_id)
              } else {
                NULL
              }
              cot_trt_rbf_context(
                rbind(xa, xb),
                c(rep(0L, nrow(xa)), rep(1L, nrow(xb))),
                ids
              )
            }
          },
          error = function(e) {
            private$rbf_context_error <- conditionMessage(e)
            NULL
          }
        )
        if (adaptive_rbf) {
          private$prepare_rbf()
          prep <- private$rbf_prepared
          selection <- cot_trt_rbf_search(function(t) {
            cot_trt_rbf_score(prep$C, prep$z, t)
          })
          selection$method <- "auto"
          selection$mode <- "adaptive"
          selection$median_cost <- prep$median_cost
          selection$lambda <- selection$multiplier * prep$median_cost
          selection$criterion <- prep$criterion
          selection$sample_size <- prep$sample_size
          selection$sample_indices <- prep$sample_indices
          selection$sample_seed <- prep$sample_seed
          selection$median_is_subsample <- prep$median_is_subsample
          if (!isTRUE(lambda.selector.control$details)) {
            selection$evaluations <- NULL
          }
          private$rbf_adaptive <- selection
          epsilon <- selection$lambda
        }
        if (private$args_set) {
          warning(
            "OT problems already set up. This function will erase previous objects"
          )
        }
        problem_1 <- problem_2 <- measure_1 <- measure_2 <- NULL
        device_vector <- NULL
        not_warned <- FALSE

        for (v in prob_names) {
          problem_1 <- private$problems[[v]][[1]]
          problem_2 <- private$problems[[v]][[2]]
          measure_1 <- private$measures[[problem_1]]
          measure_2 <- private$measures[[problem_2]]
          private$ot_objects[[v]] <- OT$new(
            x = measure_1$x$detach(),
            y = measure_2$x$detach(),
            a = measure_1$weights$detach(),
            b = measure_2$weights$detach(),
            epsilon = 10.0,
            cost_function = cost.function,
            p = p,
            debias = debias,
            tensorized = cost.online,
            diameter = diameter,
            device = self$device,
            dtype = self$dtype
          )
          if (not_warned && isTRUE(!(device_vector == measure_1$device))) {
            warning(
              "All measures not on same device. This could slow things down."
            )
            not_warned <- FALSE
          } else {
            device_vector <- measure_1$device
          }
        }

        # ot opt param
        private$ot_niter <- as.integer(ot_niter)
        private$ot_tol <- as.numeric(ot_tol)

        # targets
        measure_addresses <- private$measure_keys(private$measures)
        delta_set <- NA_real_
        not_na_bt <- not_na_bf <- FALSE
        meas <- NULL
        for (v in measure_addresses) {
          meas <- private$measures[[v]]
          not_na_bt <- !all(is.na(meas$balance_target))
          not_na_bf <- !all(is.na(meas$balance_functions))
          if (not_na_bt && not_na_bf) {
            if (meas$adapt != "none") {
              if (meas$balance_functions$requires_grad) {
                delta_set <- 0.0
              } else {
                delta_set <- NA_real_
              }
              private$target_objects[[v]] <- list(
                bf = meas$balance_functions,
                bt = meas$balance_target,
                delta = delta_set
              )
            }
          }
        }

        # parameters
        measure_addresses <- private$measure_keys(private$measures)
        adapt <- NULL
        meas <- NULL
        for (v in measure_addresses) {
          meas <- private$measures[[v]]
          adapt <- meas$adapt
          if (adapt != "none") {
            private$parameters[[v]] <-
              switch(
                adapt,
                "x" = meas$.__enclos_env__$private$data_,
                "weights" = meas$.__enclos_env__$private$mass_
              )
          }
        }

        # make sure ot_args ok
        stopifnot("'ot_niter' must be > 0" = private$ot_niter > 0)
        stopifnot("'ot_tol' must be > 0" = private$ot_tol > 0)

        # ot epsilon

        diameters <- length(private$ot_objects)
        names_ot <- ls(private$ot_objects)
        v <- NULL
        for (i in seq_along(private$ot_objects)) {
          v <- names_ot[i]
          diameters[i] <- private$ot_objects[[v]]$diameter
        }
        max_diameter <- max(diameters)
        stopifnot(
          "The maximum diameter of the OT problem is not finite!" = is.finite(
            max_diameter
          )
        )
        l_md <- log(max_diameter)
        stopifnot(
          "The log of the maximum diameter of the OT problem is not finite!" = is.finite(
            l_md
          )
        )
        if (missing(epsilon) || is.null(epsilon) || all(is.na(epsilon))) {
          #log(max_diam * 1e-6) to log(max_diam * 1e4), about
          epsilon <- exp(seq(l_md - 13.82, l_md + 9.21, length.out = grid.length))
          # without balance functions epsilon = 0 is nearest-neighbour matching,
          # solved exactly. It replaces the smallest epsilon, whose fit is NNM to
          # rounding but the slowest of the grid and often fails to converge.
          if (length(private$target_objects) == 0L && length(epsilon) > 1L) {
            epsilon <- c(0, epsilon[-1L])
          }
          epsilon <- c(epsilon, Inf)
        }
        epsilon <- as.numeric(epsilon)
        private$rbf_input_order <- order(epsilon, decreasing = TRUE)
        epsilon <- epsilon[private$rbf_input_order]
        private$hyper_input_list$epsilon <- epsilon
        private$hyper_list$epsilon <- epsilon
        private$hyper_list$epsilon[private$hyper_input_list$epsilon == 0] <-
          max_diameter / 1e9

        if (length(private$target_objects) != 0) {
          if (missing(delta) || is.null(delta) || all(is.na(delta))) {
            diffs <- numeric(length(private$target_objects))
            names_TO <- ls(private$target_objects)
            measure <- NULL
            for (i in seq_along(private$target_objects)) {
              v <- names_TO[i]
              measure <- private$measures[[v]]
              if (measure$adapt == "weights") {
                diffs[i] <- ((private$target_objects[[v]]$bf *
                  measure$weights$detach()$view(c(measure$n, 1)))$sum(1) -
                  private$target_objects[[v]]$bt)$abs()$max()$item()
              }
            }
            max_diffs <- max(diffs)

            delta <- c(seq(1e-4, max_diffs, length.out = grid.length))
          }

          delta <- sort(as.numeric(delta), decreasing = TRUE)
          private$hyper_input_list$delta <- delta
          private$hyper_list$delta <- delta

          stopifnot(
            "'delta' values must be >=0." = all(private$hyper_list$delta >= 0)
          )
        } else {
          private$hyper_input_list$delta <- private$hyper_list$delta
        }

        # flag to warn about overwrite next time function called
        private$args_set <- TRUE

        return(invisible(self))
      },

      #' @description
      #' Solve the `OTProblem` at each parameter value. Must run setup_arguments first.
      #' @param niter The nubmer of iterations to run solver at each combination of hyperparameter values
      #' @param tol The tolerance for convergence
      #' @param optimizer The optimizer to use. One of "torch" or "frank-wolfe"
      #' @param torch_optim The `torch_optimizer` to use. Default is [torch::optim_lbfgs]
      #' @param torch_scheduler The [torch::lr_scheduler] to use. Default is [torch::lr_reduce_on_plateau]
      #' @param torch_args Arguments passed to the torch optimizer and scheduler
      #' @param osqp_args Arguments passed to [osqp::osqpSettings()] if appropriate
      #' @param quick.balance.function Should [osqp::osqp()] be used to select balance function constraints (delta) or not. Default true.
      #' @return returns the object invisibly
      #' @examples
      #' if (torch::torch_is_installed()) {
      #'  # setup measures
      #'  x <- matrix(1, 100, 10)
      #'  m1 <- Measure(x = x,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'  y <- matrix(2, 100, 10)
      #'  m2 <- Measure(x = y, adapt = "weights",
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #'  ot <- OTProblem(m1, m2)
      #'  ot$setup_arguments(epsilon = 1000)
      #'  ot$solve(niter = 1, torch_optim = torch::optim_rmsprop)
      #' }
      solve = function(
        niter = 1000L,
        tol = 1e-5,
        optimizer = c("torch", "frank-wolfe"),
        torch_optim = torch::optim_lbfgs,
        torch_scheduler = torch::lr_reduce_on_plateau,
        torch_args = NULL,
        osqp_args = NULL,
        quick.balance.function = TRUE
      ) {
        # check that everything setup already
        stopifnot(
          "arguments not set! Run '$setup_arguments' first." = private$args_set
        )
        # check that niter and tol arguments provided
        # stopifnot("`niter` argument must be provided" = !missing(niter))
        stopifnot("Argument `niter` must be > 0" = (niter > 0))
        # stopifnot("Argument `tol` must be provided" = !missing(tol))
        stopifnot("Argument `tol` must be >=0" = (tol >= 0))

        # collect osqp args
        private$osqp_args <- osqp_args[
          names(osqp_args) %in% methods::formalArgs(osqp::osqpSettings)
        ]

        # check feasibility of deltas
        # can also do a quick, approximate selection of deltas
        private$delta_values_setup(
          run.quick = quick.balance.function,
          osqp_args = private$osqp_args
        )

        # setup optimizer
        optimizer <- match.arg(optimizer)
        stopifnot(
          "Optimizer must be one of 'torch' or 'frank-wolfe'." = (optimizer %in%
            c("torch", "frank-wolfe"))
        )
        private$optimizer_name <- optimizer
        opt_call <- opt <- scheduler_call <- opt_sched <- NULL

        # assign optimizer to `private$optimization_step` holder
        if (optimizer == "torch") {
          private$torch_optim_setup(torch_optim, torch_scheduler, torch_args)
        } else if (optimizer == "frank-wolfe") {
          private$frankwolfe_setup()
          private$optimization_step <- private$frankwolfe_step
        } else {
          stop("Optimizer must be one of 'torch' or 'frank-wolfe'.")
        }

        # strategy for this function
        # outer loop iterates over lambda
        # inner loop iterates over delta
        # for mirror descent ONLY
        # add BF violations
        # calculate loss
        # torch_optim step
        # for frank-wolfe
        # run ot opt
        # get results from LP
        # step (armijo line search)

        # setup holder for weights
        private$weights_list <- vector(
          "list",
          length(private$hyper_list$epsilon)
        )
        names(private$weights_list) <- as.character(private$hyper_list$epsilon)

        # setup diagnostic collection of variables
        private$iterations_run <- vector(
          "list",
          length(private$hyper_list$epsilon)
        ) |>
          setNames(as.character(private$hyper_list$epsilon))

        private$final_loss <- vector(
          "list",
          length(private$hyper_list$epsilon)
        ) |>
          setNames(as.character(private$hyper_list$epsilon))

        private$converged_run <- vector(
          "list",
          length(private$hyper_list$epsilon)
        ) |>
          setNames(as.character(private$hyper_list$epsilon))
        private$sinkhorn_floor_run <- private$converged_run
        private$sinkhorn_evals_run <- private$converged_run

        # optimize over lambda values
        private$reason_run <- vector(
          "list",
          length(private$hyper_list$epsilon)
        )
        names(private$reason_run) <- as.character(private$hyper_list$epsilon)
        private$state_run <- vector("list", length(private$hyper_list$epsilon))
        private$iterate_over_lambda(niter, tol)
        private$check_fit_path()
        torch_cubic_reassign()
        return(invisible(self))
      },

      #' @description Internal: inspect numerical eligibility for ATE coordination.
      #' @return A lambda grid and eligibility vector.
      rbf_path_eligibility = function() {
        res <- private$setup_choose_hyperparameters()
        valid_fit <- function(w) {
          keys <- ls(w)
          length(keys) > 0L &&
            all(vapply(
              keys,
              function(k) {
                if (length(dim(w[[k]])) > 1L) {
                  all(is.finite(as.numeric(w[[k]]$to(device = "cpu"))))
                } else {
                  cot_fit_valid(w[[k]], 0)
                }
              },
              logical(1)
            ))
        }
        eligible <- vapply(
          seq_along(res$lambda),
          function(i) {
            any(vapply(res$weights_list[[i]], valid_fit, logical(1)))
          },
          logical(1)
        )
        list(
          lambda = as.numeric(res$lambda_input),
          eligible = unname(eligible),
          original_index = private$rbf_input_order
        )
      },
      #' @description Internal: the lambda grid the `"auto"` selector would score.
      #' @return The input lambda grid, or `NULL` if `"auto"` cannot score it.
      rbf_grid = function() {
        lambda <- private$hyper_input_list$epsilon
        usable <- is.null(private$rbf_unavailable()) &&
          length(lambda) > 1L &&
          any(is.finite(lambda) & lambda > 0)
        if (usable) lambda else NULL
      },
      #' @description Internal: share a prepared RBF context and score cache.
      #' @return The prepared context and cache.
      rbf_shared_scores = function() {
        private$prepare_rbf()
        list(prepared = private$rbf_prepared, cache = private$rbf_cache)
      },

      #' @description
      #' Selects the hyperparameter values through a bootstrap algorithm
      #' @param n_boot_epsilon The number of bootstrap iterations to run when selecting epsilon
      #' @param n_boot_delta The number of bootstrap iterations to run when selecting delta
      #' @param epsilon_bootstrap The value of epsilon to use when selecting epsilon. Higher numbers run faster.
      #' @param lambda.selector Selection rule to apply across the
      #'   fitted epsilon grid. `"auto"` (default) directly scores each eligible
      #'   finite, positive supplied epsilon using centered kernel-ridge
      #'   leave-one-out prediction of the pooled binary labels. Ties favor the
      #'   larger epsilon. When that rule cannot be used for the problem, `"auto"`
      #'   uses `"bootstrap"`, the bootstrap selector of earlier versions.
      #'   The kernel is the solver's Gibbs kernel `exp(-C/epsilon)`
      #'   (Gaussian RBF for `p = 2`).
      #' @param lambda.selector.control Optional list of controls for the
      #'   epsilon selector.
      #' @param lambda.selection.data Optional replacement list of pooled `x`,
      #'   binary `z`, and optional unique `unit.id`, in the solver's feature
      #'   representation. If omitted, reuse the setup snapshot.
      #' @param .rbf.eligible,.rbf.shared Internal arguments for coordinating ATE arms.
      #' @param n_boot_lambda `r lifecycle::badge("deprecated")` Use `n_boot_epsilon` instead.
      #' @param lambda_bootstrap `r lifecycle::badge("deprecated")` Use `epsilon_bootstrap` instead.
      #' @return returns the object invisibly
      #'
      #' @examples
      #' if (torch::torch_is_installed()) {
      #'  # setup measures
      #'  x <- matrix(1, 100, 10)
      #'  m1 <- Measure(x = x,
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'  y <- matrix(2, 100, 10)
      #'  m2 <- Measure(x = y, adapt = "weights",
      #'              device = torch::torch_device("cpu"),
      #'              dtype = torch::torch_double())
      #'
      #'  ot <- OTProblem(m1, m2)
      #'  ot$setup_arguments(epsilon = c(1,1000))
      #'  ot$solve(niter = 1, torch_optim = torch::optim_rmsprop)
      #'  ot$choose_hyperparameters(n_boot_epsilon = 2, n_boot_delta = 10, epsilon_bootstrap = 100)
      #'
      #'  # Fixed-support two-sample membership can be inferred. For overlapping
      #'  # supports or composite objectives, supply pooled x, binary z, and
      #'  # optional unique unit.id through lambda.selection.data at setup.
      #'  x0 <- matrix(c(-2, -1, 0, 1), ncol = 1)
      #'  x1 <- matrix(c(0, 1, 2, 3), ncol = 1)
      #'  rbf <- OTProblem(Measure(x0, adapt = "weights"), Measure(x1))
      #'  rbf$setup_arguments(epsilon = c(.1, 1, 10))
      #'  rbf$solve(niter = 2)
      #'  rbf$choose_hyperparameters(lambda.selector = "auto")
      #'  rbf$info()$hyperparam.metrics$lambda.details
      #' }

      choose_hyperparameters = function(
        n_boot_epsilon = 100L,
        n_boot_delta = 1000L,
        epsilon_bootstrap = Inf,
        lambda.selector = c("auto", "bootstrap"),
        lambda.selector.control = list(),
        lambda.selection.data = NULL,
        .rbf.eligible = NULL,
        .rbf.shared = NULL,
        n_boot_lambda = deprecated(),
        lambda_bootstrap = deprecated()
      ) {
        if (lifecycle::is_present(n_boot_lambda)) {
          lifecycle::deprecate_warn(
            when = "2.0.0",
            what = "OTProblem$choose_hyperparameters(n_boot_lambda)",
            with = "OTProblem$choose_hyperparameters(n_boot_epsilon)"
          )
          if (!missing(n_boot_epsilon)) {
            stop("Give `n_boot_epsilon` only; `n_boot_lambda` is deprecated.")
          }
          n_boot_epsilon <- n_boot_lambda
        }
        if (lifecycle::is_present(lambda_bootstrap)) {
          lifecycle::deprecate_warn(
            when = "2.0.0",
            what = "OTProblem$choose_hyperparameters(lambda_bootstrap)",
            with = "OTProblem$choose_hyperparameters(epsilon_bootstrap)"
          )
          if (!missing(epsilon_bootstrap)) {
            stop("Give `epsilon_bootstrap` only; `lambda_bootstrap` is deprecated.")
          }
          epsilon_bootstrap <- lambda_bootstrap
        }

        # check arguments
        stopifnot("n_boot_delta must be >= 0" = n_boot_delta >= 0)
        if (length(lambda.selector) > 1L) {
          lambda.selector <- lambda.selector[[1L]]
        }
        lambda.selector <- cot_normalize_lambda_selector(lambda.selector)
        lambda.selector.control <- cot_normalize_lambda_selector_control(
          lambda.selector.control
        )

        stopifnot("n_boot_epsilon must be >= 0" = n_boot_epsilon >= 0)
        stopifnot("epsilon_bootstrap must be > 0" = epsilon_bootstrap > 0)

        if (!is.null(lambda.selection.data)) {
          context <- cot_trt_rbf_context(
            lambda.selection.data$x,
            lambda.selection.data$z,
            lambda.selection.data$unit.id
          )
          if (
            !is.null(private$rbf_dimension) &&
              ncol(context$x) != private$rbf_dimension
          ) {
            stop(
              "lambda.selection.data must match the solver covariate dimension."
            )
          }
          private$rbf_snapshot <- context
          private$rbf_context_error <- NULL
          private$rbf_prepared <- NULL
          private$rbf_cost_reason <- NULL
          private$rbf_cache <- new.env(parent = emptyenv())
        }

        if (!is.null(.rbf.shared)) {
          reason <- private$rbf_unavailable()
          if (!is.null(reason)) {
            stop(reason)
          }
          for (key in names(private$rbf_support_snapshot)) {
            if (
              !identical(
                cot_to_numeric_matrix(private$measures[[key]]$x$detach()),
                private$rbf_support_snapshot[[key]]
              )
            ) {
              stop(
                "The fitted support changed after setup; run setup_arguments and solve again before lambda selection."
              )
            }
          }
          private$rbf_prepared <- .rbf.shared$prepared
          private$rbf_cache <- .rbf.shared$cache
        }

        # alter lists if needed for inherited classes
        res <- private$setup_choose_hyperparameters()

        # pull out current delta and lambda values
        delta_values <- res$delta
        lambda_values <- res$lambda
        lambda_input_values <- res$lambda_input

        # vector parameters for temporary holders
        n_delta <- length(delta_values)
        n_lambda <- length(lambda_values)
        lambda_keys <- as.character(lambda_values)

        # current weights list
        weights_list <- lapply(seq_along(lambda_values), function(i) {
          res$weights_list[[i]]
        })
        converged_list <- lapply(seq_along(lambda_values), function(i) {
          res$converged[[i]]
        })
        weights_converged <- rep(TRUE, n_lambda)
        fit_failed <- function(w) {
          keys <- ls(w)
          !length(keys) ||
            !all(vapply(
              keys,
              function(k) {
                if (length(dim(w[[k]])) > 1L) {
                  return(all(is.finite(as.numeric(w[[k]]$to(device = "cpu")))))
                }
                cot_fit_valid(w[[k]], 0)
              },
              logical(1)
            ))
        }
        delta_failed <- lapply(weights_list, function(path) {
          vapply(path, fit_failed, logical(1))
        })
        # setup final metrics list
        private$weights_metrics <- list(
          delta = vector("list", n_lambda),
          lambda = rep(NA_real_, n_lambda),
          lambda.grid = as.numeric(lambda_input_values),
          lambda.selected = NA_real_,
          lambda.selector = lambda.selector,
          lambda.loo = NA_character_,
          lambda.note = NA_character_
        )

        # check if function already ran before
        if (is.numeric(self$selected_epsilon)) {
          warning(sprintf(
            "Lambda value of %s previously selected. This function will erase previous bootstrap selection",
            self$selected_epsilon
          ))
        }

        if (n_delta > 1) {
          # begin delta select
          # setup temporary vector to hold delta evaluations
          delta_temp_metric <- vector("numeric", n_delta)
          class(delta_temp_metric) <- c("weightEnv", class(delta_temp_metric))

          lambda_temp_metric <- vector("list", n_lambda)

          for (l in seq_along(lambda_values)) {
            lambda_temp_metric[[l]] <- vector("numeric", n_delta)
          }

          self$selected_delta <- vector("numeric", n_lambda)

          # boot measure holder
          boot_measure <- NULL

          # running delta evaluations
          for (i in seq_len(n_boot_delta)) {
            boot_measure <- private$draw_boot_measure()
            for (l in seq_along(lambda_values)) {
              delta_temp_metric <- vapply(
                weights_list[[l]],
                FUN = function(w, boot) {
                  if (fit_failed(w)) Inf else private$eval_delta(w, boot)
                },
                FUN.VALUE = 0.0,
                boot = boot_measure
              )
              lambda_temp_metric[[l]] <- lambda_temp_metric[[l]] +
                delta_temp_metric / n_boot_delta
            }
          }

          # assign metrics back to final location
          private$weights_metrics$delta <- lambda_temp_metric

          # select final deltas
          delta_eval_holder <- vector("numeric", n_delta)
          d_idx <- NULL
          targ_names <- ls(private$target_objects)
          param_names <- ls(private$parameters)

          # run through the parameter list and assign all to temp_wt
          # for (address in param_names ) {
          #   for(l in l_names) {
          #     # only look at delta eval if has target
          #     if (address %in% targ_names) {
          #       for (d in d_names) {
          #         delta_eval_holder[[d]] <- private$weights_metrics$delta[[l]][[d]][[address]]
          #       }
          #       d_idx <- which.min(delta_eval_holder)
          #     } else {
          #       d_idx <- 1L
          #     }
          #
          #     # assign final selected weights
          #     temp_wt[[l]][[t_address]] <- private$weights_list[[l]][[d_idx]][[address]]
          #   }
          # }
          min_d_idx <- NULL
          for (l in seq_along(lambda_values)) {
            lambda_temp_metric[[l]][delta_failed[[l]]] <- Inf
            min_d_idx <- which.min(lambda_temp_metric[[l]])[1]
            weights_list[[l]] <- weights_list[[l]][[min_d_idx]]
            self$selected_delta[[l]] <- delta_values[[min_d_idx]]
            weights_converged[[l]] <- isTRUE(converged_list[[l]][[min_d_idx]])
          }
        } else {
          new_weights_list <- vector("list", length(weights_list))
          for (l in seq_along(lambda_values)) {
            new_weights_list[[l]] <- weights_list[[l]][[1L]]
            weights_converged[[l]] <- isTRUE(converged_list[[l]][[1L]])
          }
          weights_list <- new_weights_list

          if (length(private$target_objects) > 0) {
            self$selected_delta <- list(rep(
              NA_real_,
              length(private$target_objects)
            ))
            names_target <- private$measure_keys(private$target_objects)
            for (v in seq_along(private$target_objects)) {
              self$selected_delta[[1L]][[
                v
              ]] <- private$target_objects[[names_target[v]]]$delta
            }
            names(self$selected_delta[[1L]]) <- names_target
          }
        } # end of delta selection

        lambda_selection <- private$select_lambda_metric(
          weights_list = weights_list,
          weights_converged = weights_converged,
          lambda_values = lambda_values,
          lambda_input_values = lambda_input_values,
          lambda_selector = lambda.selector,
          lambda_selector_control = lambda.selector.control,
          n_boot_epsilon = n_boot_epsilon,
          epsilon_bootstrap = epsilon_bootstrap,
          weights_failed = vapply(weights_list, fit_failed, logical(1)) |
            if (is.null(.rbf.eligible)) {
              rep(FALSE, n_lambda)
            } else {
              if (length(.rbf.eligible) != n_lambda || anyNA(.rbf.eligible)) {
                stop("Invalid shared RBF eligibility vector.")
              }
              !.rbf.eligible
            }
        )
        private$weights_metrics$lambda <- lambda_selection$metrics
        private$weights_metrics$lambda.selected <- lambda_selection$selected_lambda
        private$weights_metrics$lambda.selector <- lambda_selection$selector
        private$weights_metrics$lambda.loo <- lambda_selection$loo
        excluded <- lambda_input_values[vapply(delta_failed, all, logical(1))]
        if (length(excluded)) {
          lambda_selection$note <- paste(
            if (is.na(lambda_selection$note)) "" else lambda_selection$note,
            "Excluded numerically failed lambda:",
            paste(excluded, collapse = ", ")
          )
        }
        private$weights_metrics$lambda.note <- lambda_selection$note
        if (!is.null(private$rbf_adaptive) && lambda.selector == "auto") {
          private$weights_metrics$lambda.selector <- "auto"
          private$weights_metrics$lambda.details <- private$rbf_adaptive
        }
        if (!is.null(lambda_selection$details)) {
          private$weights_metrics$lambda.details <- lambda_selection$details
        }

        if (n_lambda > 1) {
          weights_list <- weights_list[[lambda_selection$selected_index]]
          self$selected_epsilon <- lambda_selection$selected_lambda
          private$set_epsilon(self$selected_epsilon)

          if (length(self$selected_delta) > 1) {
            self$selected_delta <- self$selected_delta[[
              lambda_selection$selected_index
            ]]
          }
        } else {
          weights_list <- weights_list[[1L]]
          self$selected_epsilon <- lambda_selection$selected_lambda
          private$set_epsilon(self$selected_epsilon)
        }

        selected_key <- lambda_keys[[lambda_selection$selected_index]]
        d_index <- if (n_delta > 1L) {
          match(self$selected_delta, delta_values)
        } else {
          1L
        }
        private$set_delta(delta_values[[d_index]])
        selected_converged <- private$converged_run[[
          lambda_selection$selected_index
        ]][[d_index]]
        selected_state <- private$state_run[[lambda_selection$selected_index]][[
          d_index
        ]]
        status <- c(selected_state$polish$status, "")[[1L]]
        gap <- c(selected_state$gap, gap = NA_real_, D = NA_real_)
        self$polished_weights <- selected_state$polished
        reason <- private$reason_run[[lambda_selection$selected_index]][[
          d_index
        ]]
        # Without the polish, only warn when phase 1 missed its own stopping
        # rule, like OSQP without its polish. The gap check stays in info().
        unpolished_stopped <- identical(status, "none") &&
          !identical(reason, "niter")
        if (
          identical(selected_converged, FALSE) &&
            !startsWith(status, "skipped") &&
            !inherits(self, "cotDualEntropyFixedPointTrain") &&
            !unpolished_stopped
        ) {
          ratio <- gap[["gap"]] / max(gap[["D"]], .Machine$double.xmin)
          detail <- if (length(ratio) == 1L && is.finite(ratio)) {
            sprintf("; gap/D = %.6g", ratio)
          } else {
            ""
          }
          warning(
            sprintf(
              "Selected lambda %s is not converged (%s%s); use polish = 'auto' or a larger niter.",
              lambda_selection$selected_lambda,
              reason,
              detail
            ),
            call. = FALSE
          )
        }
        # set weights back to the measures
        private$restore_fit_state(
          lambda_selection$selected_index,
          d_index,
          weights_list
        )

        # private$ot_update(only_params = FALSE, get_weights = TRUE, use_grad = FALSE)
      },

      #' @description
      #' Provides diagnostics after solve and choose_hyperparameter methods have been run.
      #' @return a list with slots
      #' \itemize{
      #' \item `loss` the final loss values
      #' \item `iterations` The number of iterations run for each combination of parameters
      #' \item `balance.function.differences` The final differences in the balance functions
      #' \item `hyperparam.metrics` A list of the bootstrap evaluation for delta and lambda values
      #' \item `polish` Per-lambda and per-delta polish `status` and `iterations`,
      #' and `sinkhorn_floor_hit`, whether the polish's last Sinkhorn solve stopped
      #' at the dtype's rounding floor.
      #' Eligible fixed-point fits report the same refinement or skip statuses
      #' as eligible primal fits; `none` means polishing was disabled; `nnm`
      #' marks `lambda = 0`, solved exactly by nearest-neighbour matching.
      #' \item `converged` whether the Frank–Wolfe gap is below atol + tol * D.
      #' \item `sinkhorn_floor_hit` Per-lambda and per-delta: whether the last
      #' Sinkhorn solve of the fit asked for a tolerance below the dtype's rounding
      #' floor and stopped at the floor (counted as converged).
      #' \item `sinkhorn_evals` Per-lambda and per-delta: the number of Sinkhorn
      #' solves, `c(fit = , polish = )`. `fit` counts solves on the fit's OT
      #' objects, including the evaluation after a polish; `polish` counts solves
      #' on the polish's float64 copy. The fixed-point solver's forward passes are
      #' not Sinkhorn solves and are not counted. `lambda = 0` records zeros.
      #' \item `reason` Per-lambda and per-delta outcome message: `ok`, `niter`,
      #' `gap above tolerance`, `gap unavailable`, `polish error: <msg>`, or
      #' `error: <msg>`.}
      #' @examples
      #' if (torch::torch_is_installed()) {
      #'   ot$info()
      #' }
      info = function() {
        losses <- if (is.list(private$final_loss)) {
          do.call("rbind", private$final_loss)
        } else {
          NULL
        }

        metrics <- private$weights_metrics
        if (!is.character(metrics)) {
          delta_df <- do.call("cbind", metrics$delta)
          metrics["delta"] <- list(delta_df)
        } else {
          metrics <- "Hyperparameters not selected yet"
        }

        bal <- as.list(private$balance_check())

        iter <- if (is.list(private$iterations_run)) {
          do.call("rbind", private$iterations_run)
        } else {
          NULL
        }

        return(list(
          loss = losses,
          iterations = iter,
          balance.function.differences = bal,
          hyperparam.metrics = metrics,
          reason = private$reason_run,
          converged = private$converged_run,
          sinkhorn_floor_hit = private$sinkhorn_floor_run,
          sinkhorn_evals = private$sinkhorn_evals_run,
          polish = private$polish_info
        ))
      }
    )
  },
  active = {
    list(
      #' @field loss Prints the current value of the objective. Only available after the solve method has been run
      loss = function() {
        private$ot_update()
        return(eval(private$objective)$to(device = self$device))
      },

      #' @field hyperparameters Returns a list of the epsilon and delta values that will be iterated through. To set these values, use the `setup_arguments` function.
      hyperparameters = function() {
        return(private$hyper_list)
      },

      #' @field penalty `r lifecycle::badge("deprecated")` Use `hyperparameters` instead.
      penalty = function() {
        lifecycle::deprecate_warn(
          when = "2.0.0",
          what = I("`OTProblem$penalty`"),
          with = I("`OTProblem$hyperparameters`")
        )
        return(self$hyperparameters)
      },

      #' @field selected_lambda `r lifecycle::badge("deprecated")` Use `selected_epsilon` instead.
      selected_lambda = function(value) {
        # assignment calls this from the base env, which lifecycle would
        # treat as an indirect call and not warn
        lifecycle::deprecate_warn(
          when = "2.0.0",
          what = I("`OTProblem$selected_lambda`"),
          with = I("`OTProblem$selected_epsilon`"),
          user_env = globalenv()
        )
        if (missing(value)) {
          return(self$selected_epsilon)
        }
        self$selected_epsilon <- value
      }
    )
  },
  private = {
    list(
      # objects
      polish_method = "none",
      polish_info = list(),
      polish_gap = list(),
      polish_weights = list(),
      polish_cache = NULL,
      reason_run = list(),
      phase1_cert = list(fw_gap = NA_real_, divergence = NA_real_),
      args_set = "logical",
      converged_run = "list",
      sinkhorn_floor_run = list(),
      sinkhorn_evals_run = list(),
      final_loss = "list",
      iterations_run = "list",
      lbfgs_reset = 0L,
      lbfgs_count = 0L,
      # @field measures An an environment of measure objects named by address
      measures = "env", # environment of measure objects, named by address
      measure_order = "character", # measure addresses in the order they were added
      # @field objective An [rlang::expr()] giving the objective function
      objective = "rlang",
      opt_calls = "list", #saves arguments for the optimizers to reset
      opt = "R6", # store optimizer so easier to reset for LBFGS
      osqp_args = "list",
      ot_niter = "integer",
      ot_objects = "env", # environment with ot R6 classes
      ot_tol = "numeric",
      parameters = "list", # list of the parameters of model
      # @field problems An environment giving the object addresses for each measure in the OT problems
      problems = "env", # character vector of object addresses crossed
      hyper_list = "list", # list of epsilon and delta values to try
      hyper_input_list = "list", # user supplied values before internal transforms
      sched = "R6", # store scheduler
      target_objects = "env", # balance target objects
      weights_metrics = "list", # list of bootstrap metric for each penalty
      weights = "weightEnv", # holder of transformed parameters that are weights
      weights_list = "list", # list of estimated weights for each penalty
      optimizer_name = "character",

      state_run = NULL,
      rbf_support_snapshot = NULL,
      rbf_snapshot = NULL,
      rbf_prepared = NULL,
      rbf_context_error = NULL,
      rbf_hard_error = NULL,
      rbf_dimension = NULL,
      rbf_cache = NULL,
      rbf_cost = NULL,
      rbf_cost_reason = NULL,
      rbf_adaptive = NULL,
      rbf_input_order = NULL,
      # NULL when the RBF rule can score this problem, otherwise the reason
      rbf_unavailable = function() {
        if (!is.null(private$rbf_hard_error)) {
          return(private$rbf_hard_error)
        }
        if (!is.null(private$rbf_context_error)) {
          return(private$rbf_context_error)
        }
        if (is.null(private$rbf_snapshot)) {
          return("RBF selection requires treatment data.")
        }
        if (
          is.null(private$rbf_cost$cost_function) &&
            !isTRUE(private$rbf_cost$p <= 2)
        ) {
          return(
            "RBF selection requires a conditionally negative definite cost; p > 2 is not generally conditionally negative definite."
          )
        }
        if (
          !is.null(private$rbf_cost$cost_function) &&
            is.null(private$rbf_prepared) &&
            is.null(private$rbf_cost_reason)
        ) {
          private$rbf_prepared <- tryCatch(
            cot_trt_rbf_prepare(
              private$rbf_snapshot,
              p = private$rbf_cost$p,
              cost_function = private$rbf_cost$cost_function
            ),
            causalOT_noncnd_cost = function(e) {
              private$rbf_cost_reason <- conditionMessage(e)
              NULL
            }
          )
        }
        private$rbf_cost_reason
      },
      prepare_rbf = function() {
        reason <- private$rbf_unavailable()
        if (!is.null(reason)) {
          stop(reason)
        }
        for (key in names(private$rbf_support_snapshot)) {
          current <- cot_to_numeric_matrix(private$measures[[key]]$x$detach())
          if (!identical(current, private$rbf_support_snapshot[[key]])) {
            stop(
              "The fitted support changed after setup; run setup_arguments and solve again before lambda selection."
            )
          }
        }
        if (is.null(private$rbf_prepared)) {
          private$rbf_prepared <- cot_trt_rbf_prepare(
            private$rbf_snapshot,
            p = private$rbf_cost$p,
            cost_function = private$rbf_cost$cost_function
          )
        }
      },
      capture_fit_state = function(delta) {
        potentials <- lapply(as.list(private$ot_objects), function(ot) {
          lapply(ot$potentials, function(v) {
            if (inherits(v, "torch_tensor")) v$detach()$clone() else v
          })
        })
        dual <- inherits(self, "cotDualLegacyTrain")
        params <- if (dual) {
          lapply(private$nn_holder$parameters, function(v) v$detach()$clone())
        } else {
          NULL
        }
        a_log <- if (inherits(self, "cotDualTrain")) {
          private$a_log_param$detach()$clone()
        } else {
          NULL
        }
        fixed <- inherits(self, "cotDualEntropyFixedPointTrain")
        ot_key <- as.character(
          private$ot_objects[[ls(private$ot_objects)[[1L]]]]$epsilon
        )
        dkey <- paste(delta)
        list(
          potentials = potentials,
          params = params,
          a_log = a_log,
          polish = private$polish_info[[ot_key]][[dkey]],
          gap = private$polish_gap[[ot_key]][[dkey]],
          polished = private$polish_weights[[ot_key]][[dkey]],
          accepted = if (fixed && !is.null(private$accepted_weights)) {
            private$accepted_weights$detach()$clone()
          } else {
            NULL
          },
          pending = if (fixed && !is.null(private$pending_weights)) {
            private$pending_weights$detach()$clone()
          } else {
            NULL
          }
        )
      },
      restore_fit_state = function(i, d, weights) {
        state <- private$state_run[[i]][[d]]
        dual <- inherits(self, "cotDualLegacyTrain")
        if (!dual) {
          private$parameters_get_set(value = weights)
        } else {
          torch::with_no_grad({
            for (name in names(state$params)) {
              private$nn_holder$parameters[[name]]$copy_(state$params[[name]])
            }
            if (!is.null(state$a_log)) {
              private$a_log_param$copy_(state$a_log)
            }
            for (key in ls(weights)) {
              private$measures[[key]]$weights <- weights[[key]]
            }
          })
          if (inherits(self, "cotDualEntropyFixedPointTrain")) {
            private$accepted_weights <- state$accepted
            private$pending_weights <- state$pending
          }
        }
        for (key in names(state$potentials)) {
          ot <- private$ot_objects[[key]]
          sides <- private$problems[[key]]
          ot$a <- private$measures[[sides[[1L]]]]$weights$detach()
          ot$b <- private$measures[[sides[[2L]]]]$weights$detach()
          pot <- state$potentials[[key]]
          if (length(pot)) ot$potentials <- pot else ot$potentials <- NULL
        }
        invisible(NULL)
      },
      # functions
      # adds new element to specified environment
      append = function(o, env_name) {
        listE1 <- ls(private[[env_name]])
        listE2 <- ls(o$.__enclos_env__$private[[env_name]])
        for (v in listE2) {
          if (v %in% listE1) {
            next
          } else {
            private[[env_name]][[v]] <- o$.__enclos_env__$private[[env_name]][[
              v
            ]]
          }
        }
        if (env_name == "measures") {
          private$measure_order <- union(
            private$measure_order,
            o$.__enclos_env__$private$measure_order
          )
        }
      },

      # names of an environment keyed by measure address, in the order the
      # measures were added. ls() sorts by memory address, which changes
      # between sessions, so don't use it where the order matters (e.g. RNG)
      measure_keys = function(env) {
        intersect(private$measure_order, ls(env))
      },

      # update balance constraint parameters
      bal_param_update = function(osqp_args = NULL, tol = 1e-7) {
        # update balance constraint parameters and then returns
        # the langrangian terms to add to the loss

        # save weights incase not already done
        private$weights <- private$get_weights()

        l_to <- length(private$target_objects)

        loss <- torch::torch_tensor(
          0.0,
          dtype = self$dtype,
          device = self$device
        )
        # calc_deriv <- FALSE

        machine_tol <- .Machine$double.xmin
        coef <- torch::torch_tensor(
          10000.0,
          dtype = self$dtype,
          device = self$device
        )

        if (length(l_to) > 0) {
          # variables in for loop
          delta <- bal <- ng_bal <- n <- d <- v <- w <- NULL
          problem <- q <- res <- l <- u <- A <- gamma <- NULL
          abs_bal <- const.viol <- which.max <- which.sign <- NULL

          # addresses of objects
          target_addresses <- ls(private$target_objects)

          # don't print everything by default
          # if(missing(osqp_args) || is.null(osqp_args)) osqp_args <- list(verbose = FALSE)

          # run through target means
          for (adds in target_addresses) {
            # get objects
            v <- private$target_objects[[adds]]
            w <- private$weights[[adds]]

            # setup values
            delta <- v$delta
            # n   <- nrow(v$bf)
            # d   <- ncol(v$bf)
            bal <- v$bf$transpose(2, 1)$matmul(w) - v$bt
            if (v$bf$requires_grad) {
              # center v$bf
              d <- ncol(v$bf)
              torch::with_no_grad(
                v$bf$subtract_(bal$view(c(1L, d)))
              )
              next
            }

            # #Linear program variables
            # q  <- c(-as.numeric(bal), delta * rep(1, 2 * d)) #linear terms
            # A  <- rbind(cbind(matrix(0,d * 2,d), Matrix::Diagonal(d*2, 1)), cbind(Matrix::Diagonal(d,1),Matrix::Diagonal(d,-1),Matrix::Diagonal(d,1)) ) #constraints
            # l  <- rep(0, 3 * d) #constraint lower bounds
            # u  <- c(rep(Inf, 2 * d), rep(0,d)) #constraint upper bounds
            #
            # # Linear program
            # problem <- osqp::osqp(q = q, A = A, l = l, u = u, pars = osqp_args)
            # res <- problem@Solve()
            #
            # # dual variables for targets
            # gamma <- res$x[1:d]

            # approx answer if infeasible
            # if (res$info$status_val == -3 || res$info$status_val == -4) {
            ng_bal <- bal$detach()
            abs_bal <- ng_bal$abs()
            const.viol <- abs_bal > delta
            which.max <- abs_bal$argmax()
            which.sign <- ng_bal[which.max]$sign()
            gamma <- torch::torch_zeros_like(ng_bal)
            #   if ( length(which.max) == 0 ) {
            #   browser()
            #   torch::torch_zeros_like(bal[1L], dtype = bal$dtype)
            # } else {
            #   bal$detach()[which.max]$sign()
            # }
            gamma[which.max] <- which.sign * const.viol[which.max]
            # }

            # update loss
            # cur_loss <- bal$dot(gamma) -  sum(abs(gamma)) * delta
            # loss <- loss + cur_loss * 10000.0
            cur_loss <- bal$dot(gamma) - sum(abs(gamma)) * delta
            if (cur_loss$item() / (machine_tol + delta) > tol) {
              loss <- loss + cur_loss * coef
            }
          }
        }
        return(loss)
        # return(list(loss = loss, calc_grad = calc_deriv))
      },

      # check balance constraints
      balance_check = function() {
        l_to <- length(private$target_objects)

        ret <- NULL

        if (length(l_to) > 0) {
          delta <- bal <- n <- d <- v <- w <- NULL

          # addresses of objects
          target_addresses <- ls(private$target_objects)
          ret <- rlang::env()

          # don't print everything by default
          # if(missing(osqp_args) || is.null(osqp_args)) osqp_args <- list(verbose = FALSE)

          # run through target means
          for (adds in target_addresses) {
            # get objects
            v <- private$target_objects[[adds]]
            w <- private$measures[[adds]]$weights

            # setup values
            delta <- v$delta
            # n   <- nrow(v$bf)
            # d   <- ncol(v$bf)
            bal <- v$bf$transpose(2, 1)$matmul(w) - v$bt
            if (v$bf$requires_grad) {
              bal <- bal / v$bf$std(1)
            }

            ret[[adds]] <- list(balance = bal, delta = delta)
          }
        }
        return(ret)
      },

      # deep clone function
      deep_clone = function(name, value) {
        if (
          name %in% c("problems", "target_objects", "measures", "ot_objects")
        ) {
          list2env(
            as.list.environment(value, all.names = TRUE),
            parent = emptyenv()
          )
        } else {
          value
        }
      },

      delta_values_setup = function(run.quick = TRUE, osqp_args = NULL) {
        # check if any target_objects
        n_tf <- length(private$target_objects)

        # check if ndelta>1
        n_delta <- length(private$hyper_list$delta)

        # default to not verbose
        if (is.null(osqp_args)) {
          osqp_args <- list(verbose = FALSE)
        }

        # run if are target_objects
        if (n_tf > 0 && n_delta > 1) {
          w <- vector("list", n_delta)

          # if check all deltas for all lambdas
          if (isFALSE(run.quick)) {
            names_d <- as.character(private$hyper_list$delta)
            d <- bf <- w <- v <- m <- NULL

            target_addresses <- private$measure_keys(private$target_objects)
            successful.deltas <- NULL

            for (addy in target_addresses) {
              v <- private$target_objects[[addy]]
              m <- private$measures[[addy]]

              if (v$bf$requires_grad) {
                next
              }

              bf <- SBW_4_oop$new(
                source = v$bf,
                target = v$bt,
                # a      = m$weights,
                prob.measure = m$probability_measure,
                osqp_opts = osqp_args
              )

              for (nd in names_d) {
                d <- eval(rlang::parse_expr(nd))
                check <- bf$solve(d)
                if (!is.null(check)) {
                  successful.deltas <- c(successful.deltas, d)
                } else {
                  next
                }
              }
              successful.deltas <- sort(
                unique(successful.deltas),
                decreasing = TRUE
              )
              names_d <- as.character(successful.deltas)
            }

            # set feasible deltas
            private$hyper_list$delta <- successful.deltas
          } else {
            # quick run

            # selects best delta for each target
            names_d <- as.character(private$hyper_list$delta)
            d <- bf <- w <- v <- m <- NULL
            means <- NULL
            w_star <- a_star <- means <- NULL

            target_addresses <- private$measure_keys(private$target_objects)

            nboot <- 1000L

            # check for each target
            for (addy in target_addresses) {
              w <- vector("list", n_delta)
              names(w) <- names_d

              v <- private$target_objects[[addy]]
              m <- private$measures[[addy]]

              if (v$bf$requires_grad) {
                next
              }

              bf <- SBW_4_oop$new(
                source = v$bf$to(device = "cpu"),
                target = v$bt$to(device = "cpu"),
                # a      = m$weights,
                prob.measure = m$probability_measure,
                osqp_opts = osqp_args
              )

              # w  <- lapply(names_d, function(nd) {
              #   d <- eval(rlang::parse_expr(nd))
              #   bf$solve(d)
              #   }) |>
              #   setNames(names_d)
              for (nd in names_d) {
                d <- eval(rlang::parse_expr(nd))
                w[[nd]] <- bf$solve(d)
              }

              means <- sbw_oop_bs_(
                w,
                nboot,
                as.matrix(bf$source_scale$to(device = "cpu")),
                as.numeric(bf$target_scale$to(device = "cpu")),
                as.numeric(m$init_weights$to(device = "cpu"))
              )

              # means <- rep(0.0, length(w))
              # for (i in 1L:1000L) {
              #   a_star <- rmultinom(1L, bf$n, as.numeric(m$init_weights))
              #   w_star <- lapply(w, function(ww) ww * a_star)
              #   means  <- means + vapply(w_star, bf$evalBoot, FUN.VALUE = 0.0)/1000.0
              # }

              private$target_objects[[addy]]$delta <- as.numeric(names(
                w
              )[which.min(means)[1L]])
            }

            # set global delta to NA, which will keep the individualized ones
            private$hyper_list$delta <- NA_real_
          }
        }
      },

      # make sure no barycenters!!
      frankwolfe_setup = function() {
        addresses <- ls(private$parameters)
        meas <- NULL

        for (a in addresses) {
          meas <- private$measures[[a]]
          if (meas$adapt == "x") {
            stop(
              "Our Frank-Wolfe algorithm can't handle barycenters. Depending on your problem, you can optimize the barycenter and then optimize the weights with Frank-Wolfe. Alternatively, you can use the torch optimizers directly."
            )
          }
        }
      },

      # frankwolfe optimization algorithm
      frankwolfe_step = function(opt, osqp_args, tol) {
        # get weights and retain grad
        # can probably be deleted
        weight_setup <- function() {
          private$weights <- private$get_weights()
          pw <- NULL
          for (w in ls(private$weights)) {
            pw <- private$weights[[w]]
            if (pw$requires_grad) pw$retain_grad()
          }
        }

        # retain grad
        weight_retain_grad <- function() {
          pw <- NULL
          for (w in ls(private$weights)) {
            pw <- private$weights[[w]]
            if (pw$requires_grad) pw$retain_grad()
          }
        }

        # get grad of weights
        weight_grad <- function() {
          w_names <- ls(private$weights)
          out_grad <- rlang::env()
          class(out_grad) <- c("weightEnv", class(out_grad))
          pw <- NULL
          for (w in w_names) {
            pw <- private$weights[[w]]
            if (pw$requires_grad) out_grad[[w]] <- pw$grad
          }

          return(out_grad)
        }

        # get addresses
        bf_address <- ls(private$target_objects) # measures with balance functions
        param_address <- ls(private$parameters) # all parameters/ meas with grads

        # setup holders
        old_weights <- private$parameters_get_set(clone = TRUE)
        # class(old_weights) <- c("weightEnv", class(old_weights))

        new_weights <- rlang::env()
        class(new_weights) <- c("weightEnv", class(new_weights))

        ## Run functions ##

        # zero out gradients
        private$zero_grad()

        # eval loss and get gradients
        # weight_setup()
        # private$ot_update() # now in loss fun
        init_loss <- self$loss
        weight_retain_grad()
        init_loss$backward()

        # setup osqp args
        osqp_arg_call <- rlang::call2(osqp::osqpSettings, !!!osqp_args)
        osqp_args <- eval(osqp_arg_call)

        res <- cur_env <- meas <- osqp_opt <- n <- prob.measure <- sums <- sum_bounds <- bt_cpu <- NULL

        # get solutions most correlated with the gradients
        for (addy in param_address) {
          meas <- private$measures[[addy]]
          n <- meas$n
          prob.measure <- meas$probability_measure
          sums <- switch(
            1L + prob.measure,
            Matrix::Matrix(data = 0, nrow = 1, ncol = n),
            Matrix::Matrix(data = 1, nrow = 1, ncol = n)
          )
          sum_bounds <- switch(1L + prob.measure, c(0, Inf), c(1, 1))
          if (addy %in% bf_address) {
            cur_env <- private$target_objects[[addy]]
            bt_cpu <- as.numeric(cur_env$bt$to(device = "cpu"))
            osqp_opt <- osqp::osqp(
              q = as.numeric(private$weights[[addy]]$grad$to(device = "cpu")),
              A = rbind(
                t(as.matrix(cur_env$bf$to(device = "cpu"))),
                Matrix::Diagonal(n, x = 1),
                sums
              ),
              l = c(-cur_env$delta + bt_cpu, rep(0, n), sum_bounds[1]),
              u = c(cur_env$delta + bt_cpu, rep(Inf, n), sum_bounds[2]),
              pars = osqp_args
            )
          } else {
            osqp_opt <- osqp::osqp(
              q = as.numeric(private$weights[[addy]]$grad$to(device = "cpu")),
              A = rbind(
                Matrix::Diagonal(n, x = 1),
                sums
              ),
              l = c(rep(0, n), sum_bounds[1]),
              u = c(rep(Inf, n), sum_bounds[2]),
              pars = osqp_args
            )
          }

          res <- osqp_opt@Solve()
          res$x[res$x < 0] <- 0

          #save into env of weights
          new_weights[[addy]] <- switch(
            1L + prob.measure,
            res$x,
            renormalize(res$x)
          )
        }

        deriv <- weight_grad()
        # class(deriv) <- c("weightEnv", class(deriv))

        deltaG <- new_weights - old_weights
        derphi0 <- sum(deltaG * deriv)

        # need function to update weights and run update on OT
        armijo_loss_fun <- function(x, dx, alpha, ...) {
          if (inherits(alpha, "torch_tensor")) {
            alpha <- as.numeric(alpha$item())
          }
          # assign linearly shifted weights
          private$weights <- x + dx * alpha

          # update OT problems
          # private$ot_update()

          # evaluate loss (which updates ot problems)
          loss <- self$loss$detach()

          # return value
          return(loss)
        }

        if (-derphi0$item() > tol) {
          search_res <- scalar_search_armijo(
            phi = armijo_loss_fun,
            phi0 = init_loss$detach()$item(),
            derphi0 = derphi0$item(),
            x = old_weights,
            dx = deltaG,
            c1 = 1e-4,
            alpha0 = 1.0,
            amin = 0
          )
          if (!is.null(search_res$alpha)) {
            if (inherits(search_res$alpha, "torch_tensor")) {
              search_res$alpha <- as.numeric(search_res$alpha$item())
            }
            search_res$alpha <- min(max(search_res$alpha, 0), 1)
            new_weights <- old_weights + deltaG * search_res$alpha
            private$parameters_get_set(new_weights)
            loss <- search_res$phi1$detach()
          } else {
            private$parameters_get_set(old_weights)
            loss <- init_loss$detach()
          }
        } else {
          private$parameters_get_set(old_weights)
          loss <- init_loss$detach()
        }

        return(loss)
      },

      get_weights = function(clone = FALSE) {
        out <- rlang::env()
        class(out) <- c("weightEnv", class(out))

        addresses <- ls(private$measures)
        for (v in addresses) {
          out[[v]] <-
            private$measures[[v]]$weights
        }
        return(out)
      },

      # returns curent gradient value for parameters
      grad = function() {
        param_address <- ls(private$parameters)
        out <- rlang::env()
        for (p in param_address) {
          out[[p]] <- private$parameters[[p]]$grad
        }
        return(out)
      },

      polish_eligible = function() {
        if (
          inherits(self, "cotDualLegacyTrain") &&
            !inherits(self, "cotDualEntropyFixedPointTrain")
        ) {
          return("dual solvers are outside gap convergence scope")
        }
        eligible <- private$solver_eligibility("certificate")
        if (!isTRUE(eligible)) {
          return(eligible)
        }
        if (!private$optimality_check_eligible()) {
          return(
            "requires one debiased primal source-weight problem without balance constraints"
          )
        }
        ot <- private$ot_objects[[ls(private$ot_objects)[[1L]]]]
        # if (ot$n > cot_polish_ctl$max_free) {
        #   return(sprintf(
        #     "source sample larger than %d points",
        #     cot_polish_ctl$max_free
        #   ))
        # }
        if (
          !ot$tensorized &&
            (identical(ot$C_xy$algorithm, "user") ||
              identical(ot$C_xx$algorithm, "user"))
        ) {
          return("custom online costs are unsupported")
        }
        TRUE
      },

      polish_set_weights = function(ot, w) {
        address <- private$problems[[ls(private$ot_objects)[[1L]]]][[1L]]
        weights <- rlang::env()
        class(weights) <- c("weightEnv", class(weights))
        weights[[address]] <- w
        if (inherits(self, "cotDualEntropyFixedPointTrain")) {
          # save weights; rebuild the potential for the next fixed-point fit
          private$accepted_weights <- w$detach()$clone()
          private$pending_weights <- w$detach()$clone()
        } else {
          private$parameters_get_set(weights)
        }
        private$weights <- weights
        ot$a <- w
      },

      polish_mix_start = function() {
        ot <- private$ot_objects[[ls(private$ot_objects)[[1L]]]]
        torch::with_no_grad({
          private$polish_set_weights(
            ot,
            (1 - 1e-3) * ot$a + 1e-3 / length(ot$a)
          )
        })
        private$torch_optim_reset()
      },

      check_fit_path = function() {
        reasons <- unlist(private$reason_run)
        if (length(reasons) && all(startsWith(reasons, "error"))) {
          stop(
            "All lambda fits failed: ",
            paste(unique(reasons), collapse = "; ")
          )
        }
      },

      polish_result = function(res, tol, delta) {
        name <- ls(private$ot_objects)[[1L]]
        ot <- private$ot_objects[[name]]
        key <- as.character(ot$epsilon)
        dkey <- paste(delta)
        save <- function(
          status,
          iterations = 0L,
          gap = NA_real_,
          D = NA_real_,
          floor_hit = FALSE
        ) {
          private$polish_info[[key]][[dkey]] <- list(
            status = status,
            iterations = iterations,
            sinkhorn_floor_hit = floor_hit
          )
          private$polish_gap[[key]][[dkey]] <- c(gap = gap, D = D)
        }
        if (!is.null(private$polish_weights[[key]])) {
          private$polish_weights[[key]][[dkey]] <- NULL
        }
        self$polished_weights <- NULL
        if (
          inherits(self, "cotDualEntropyFixedPointTrain") &&
            !is.null(res$reason) &&
            startsWith(res$reason, "error:")
        ) {
          save("failed")
          return(res)
        }
        private$ot_update(use_grad = FALSE)
        weights <- private$parameters_get_set(clone = TRUE)
        valid <- is.finite(as.numeric(res$loss)) &&
          all(vapply(
            ls(weights),
            function(k) {
              if (private$measures[[k]]$adapt == "x") {
                all(is.finite(as.numeric(weights[[k]]$to(device = "cpu"))))
              } else {
                cot_fit_valid(weights[[k]], res$loss)
              }
            },
            logical(1)
          ))
        if (!valid) {
          res$reason <- "error: Phase-1 weights or loss are non-finite or invalid"
          res$converged <- FALSE
          save("failed")
          return(res)
        }
        eligibility <- private$polish_eligible()
        if (!isTRUE(eligibility)) {
          res$reason <- "gap unavailable"
          res$converged <- isTRUE(res$converged)
          save(paste("skipped:", eligibility))
          return(res)
        }
        # Unpolished fits are judged on phase 1's own gap and divergence.
        phase1 <- function(status, error = NULL) {
          gap <- if (is.null(res$fw_gap)) NA_real_ else res$fw_gap
          D <- if (is.null(res$divergence)) NA_real_ else res$divergence
          if (inherits(self, "cotDualEntropyFixedPointTrain")) {
            if (!is.null(error) && !isTRUE(res$converged)) {
              res$reason <- paste0("polish error: ", error)
            }
            save(status, gap = gap, D = D)
            return(res)
          }
          stopped <- isTRUE(res$stopped_by_rule)
          res$converged <- stopped && cot_converged(gap, D, private$ot_tol, tol)
          res$reason <- if (res$converged) {
            "ok"
          } else if (!is.null(error)) {
            paste0("polish error: ", error)
          } else if (!stopped) {
            "niter"
          } else if (!is.finite(gap) || !is.finite(D)) {
            "gap unavailable"
          } else {
            "gap above tolerance"
          }
          save(status, gap = gap, D = D)
          res
        }
        if (private$polish_method == "none") {
          return(phase1("none"))
        }
        result <- tryCatch(
          torch::with_no_grad({
            cache <- private$polish_cache
            if (is.null(cache$twin)) {
              measures <- lapply(private$problems[[name]], function(k) {
                private$measures[[k]]
              })
              cache$twin <- cot_polish_twin(
                ot,
                measures[[1L]]$x,
                measures[[2L]]$x
              )
            }
            # one twin per path: new lambda, same float64 costs
            twin <- cache$twin
            twin$epsilon <- ot$epsilon
            # warm start from the main fit, which just solved at these weights
            pot <- ot$potentials
            if (length(pot) == 4L) {
              twin$potentials <- lapply(pot, function(p) {
                as_cpu_double_tensor(p)$clone()
              })
            } else {
              twin$potentials <- NULL
            }
            twin$a <- as_cpu_double_tensor(ot$a)
            cot_newton_polish(twin)
          }),
          error = identity
        )
        if (inherits(result, "error")) {
          return(phase1("error", conditionMessage(result)))
        }
        # a skipped polish left the weights alone; judge them on phase 1's test
        if (!result$changed && startsWith(result$status, "skipped")) {
          return(phase1(result$status))
        }
        if (result$changed) {
          # warm start in model dtype; return float64 weights
          torch::with_no_grad({
            private$polish_set_weights(
              ot,
              torch::torch_tensor(
                result$weights,
                dtype = self$dtype,
                device = self$device
              )
            )
            if (ot$tensorized) {
              ev <- ot$sinkhorn_ccp_eval(
                niter = private$ot_niter,
                tol = private$ot_tol
              )
              if (inherits(self, "cotCCPTrain")) {
                private$ccp_capture_state(ot, ev)
                private$ccp_compute_kkt(ot)
              }
            }
          })
          private$polish_weights[[key]][[
            dkey
          ]] <- self$polished_weights <- result$weights
          res$loss <- if (inherits(self, "cotCCPTrain")) {
            result$loss
          } else {
            # back to the scale of the objective
            lt <- private$linear_terms()
            lt$terms[[1L]]$coef * result$divergence + lt$const
          }
          res$polished <- TRUE
        }
        res$converged <- cot_converged(
          result$gap,
          result$divergence,
          result$atol,
          tol
        )
        res$reason <- if (res$converged) {
          "ok"
        } else if (!is.finite(result$gap) || !is.finite(result$divergence)) {
          "gap unavailable"
        } else {
          "gap above tolerance"
        }
        save(
          result$status,
          result$iterations,
          result$gap,
          result$divergence,
          isTRUE(private$polish_cache$twin$sinkhorn_floor_hit)
        )
        res
      },

      iterate_over_delta = function(niter, tol) {
        # counter for delta
        n_delta <- length(private$hyper_list$delta)
        names_delta <- paste(private$hyper_list$delta)

        # set weights_delta holder
        weights_delta <- vector("list", n_delta)
        states_delta <- vector("list", n_delta)
        names(weights_delta) <- names_delta

        iter_delta <- vector("numeric", n_delta) |> setNames(names_delta)
        losses_delta <- vector("numeric", n_delta) |> setNames(names_delta)
        reason_delta <- setNames(rep("gap unavailable", n_delta), names_delta)
        converged_delta <- vector("logical", n_delta) |> setNames(names_delta)
        floor_delta <- vector("logical", n_delta) |> setNames(names_delta)
        evals_delta <- vector("list", n_delta) |> setNames(names_delta)
        # Sinkhorn solves so far on the main OT objects and on the polish twin
        fit_calls <- function() {
          sum(vapply(
            ls(private$ot_objects),
            function(k) as.numeric(private$ot_objects[[k]]$sinkhorn_calls),
            numeric(1)
          ))
        }
        polish_calls <- function() {
          twin <- private$polish_cache$twin
          if (is.null(twin)) 0 else as.numeric(twin$sinkhorn_calls)
        }

        # run loop over delta values
        for (d_index in seq_along(private$hyper_list$delta)) {
          d <- private$hyper_list$delta[[d_index]]
          # set bf constraint if needed
          private$set_delta(d)

          # run inner loop that actually optimizes
          phase_start <- private$parameters_get_set(clone = TRUE)
          fit_start <- fit_calls()
          polish_start <- polish_calls()
          res <- private$optimization_loop(niter, tol)
          res <- private$polish_result(res, tol, d)
          evals_delta[[paste(d)]] <- c(
            fit = fit_calls() - fit_start,
            polish = polish_calls() - polish_start
          )

          # copy estimated weights to weights_delta holder
          weights_delta[[paste(d)]] <- private$parameters_get_set(clone = TRUE)
          if (isTRUE(res$polished)) {
            ot <- private$ot_objects[[ls(private$ot_objects)[[1L]]]]
            address <- private$problems[[ls(private$ot_objects)[[1L]]]][[1L]]
            weights_delta[[paste(d)]][[address]] <- ot$a$detach()$clone()
          }

          reason_delta[[paste(d)]] <- if (is.null(res$reason)) {
            "gap unavailable"
          } else {
            res$reason
          }
          if (startsWith(reason_delta[[paste(d)]], "error")) {
            w <- weights_delta[[paste(d)]]
            for (k in ls(w)) {
              w[[k]] <- torch::torch_full_like(w[[k]], NA_real_)
            }
            # restore the last usable warm start after a failed fit
            private$parameters_get_set(value = phase_start)
            private$ot_update(use_grad = FALSE)
            if (inherits(private$opt, "optim_optimizer")) {
              private$torch_optim_reset()
            }
          }

          states_delta[[d_index]] <- private$capture_fit_state(d)
          # save iterations and final losses
          losses_delta[[paste(d)]] <- res$loss
          iter_delta[[paste(d)]] <- res$iter
          converged_delta[[paste(d)]] <- res$converged
          # last Sinkhorn solve of this fit stopped at the rounding floor
          floor_delta[[paste(d)]] <- any(vapply(
            ls(private$ot_objects),
            function(k) isTRUE(private$ot_objects[[k]]$sinkhorn_floor_hit),
            logical(1)
          ))

          # Store exact zeros above; interiorize only the next warm start.
          if (
            isTRUE(res$polished) &&
              (!identical(d, utils::tail(private$hyper_list$delta, 1L)) ||
                private$ot_objects[[ls(private$ot_objects)[[1L]]]]$epsilon !=
                  utils::tail(private$hyper_list$epsilon, 1L))
          ) {
            private$polish_mix_start()
          }
        }

        return(list(
          loss = losses_delta,
          iter = iter_delta,
          reason = reason_delta,
          converged = converged_delta,
          sinkhorn_floor_hit = floor_delta,
          sinkhorn_evals = evals_delta,
          weights = weights_delta,
          states = states_delta
        ))
      },

      iterate_over_lambda = function(niter, tol) {
        for (l_index in seq_along(private$hyper_list$epsilon)) {
          l <- private$hyper_list$epsilon[[l_index]]
          # lambda = 0 is nearest-neighbour matching: no Sinkhorn needed
          if (private$nnm_lambda(l_index)) {
            private$fit_nnm(l_index)
            next
          }
          # set epsilon for OT problems
          private$set_epsilon(l)

          # initialize ot dual
          private$ot_update(
            only_params = FALSE,
            get_weights = TRUE,
            use_grad = FALSE
          )

          # optimize over delta values
          res <- private$iterate_over_delta(niter, tol) # calls main workhorse functions

          # assign weights_delta to weights_list permanent object
          private$weights_list[[l_index]] <- res$weights
          private$state_run[[l_index]] <- res$states

          # save diagnostic values
          # save iterations run
          private$iterations_run[[l_index]] <- res$iter

          # save final loss
          private$final_loss[[l_index]] <- res$loss

          private$reason_run[[l_index]] <- res$reason
          private$converged_run[[l_index]] <- res$converged
          private$sinkhorn_floor_run[[l_index]] <- res$sinkhorn_floor_hit
          private$sinkhorn_evals_run[[l_index]] <- res$sinkhorn_evals
        }
      },

      # lambda = 0 on a single OT problem that adapts the source weights and
      # has no balance functions: the exact optimum is nearest-neighbour matching
      nnm_lambda = function(l_index) {
        if (
          private$hyper_input_list$epsilon[[l_index]] != 0 ||
            length(private$target_objects) != 0L ||
            length(private$ot_objects) != 1L
        ) {
          return(FALSE)
        }
        sides <- private$problems[[ls(private$ot_objects)[[1L]]]]
        private$measures[[sides[[1L]]]]$adapt == "weights" &&
          private$measures[[sides[[2L]]]]$adapt == "none"
      },

      # store the NNM weights like a polished fit, so selection and
      # restore_fit_state() treat lambda = 0 like any other lambda
      fit_nnm = function(l_index) {
        name <- ls(private$ot_objects)[[1L]]
        ot <- private$ot_objects[[name]]
        address <- private$problems[[name]][[1L]]
        nn <- cot_nnm_fit(ot$C_xy, ot$b$detach(), ot$n, ot$tensorized)
        w <- nn$weights$to(dtype = self$dtype, device = self$device)
        key <- as.character(private$hyper_list$epsilon[[l_index]])
        names_delta <- paste(private$hyper_list$delta)
        n_delta <- length(names_delta)
        weights_delta <- vector("list", n_delta)
        states_delta <- vector("list", n_delta)
        names(weights_delta) <- names_delta
        for (d_index in seq_len(n_delta)) {
          dkey <- names_delta[[d_index]]
          weights <- rlang::env()
          class(weights) <- c("weightEnv", class(weights))
          weights[[address]] <- w$clone()
          weights_delta[[dkey]] <- weights
          private$polish_info[[key]][[dkey]] <- list(
            status = "nnm",
            iterations = 0L,
            sinkhorn_floor_hit = FALSE
          )
          private$polish_gap[[key]][[dkey]] <- c(gap = 0, D = nn$loss)
          private$polish_weights[[key]][[dkey]] <- as.numeric(
            nn$weights$to(device = "cpu")
          )
          states_delta[[d_index]] <- list(
            # empty potentials: restore_fit_state() then resets this OT problem
            potentials = stats::setNames(list(list()), name),
            params = NULL,
            a_log = NULL,
            polish = private$polish_info[[key]][[dkey]],
            gap = private$polish_gap[[key]][[dkey]],
            polished = private$polish_weights[[key]][[dkey]],
            accepted = if (inherits(self, "cotDualEntropyFixedPointTrain")) {
              w$clone()
            } else {
              NULL
            },
            pending = NULL
          )
        }
        private$weights_list[[l_index]] <- weights_delta
        private$state_run[[l_index]] <- states_delta
        private$iterations_run[[l_index]] <- stats::setNames(
          rep(0, n_delta),
          names_delta
        )
        private$final_loss[[l_index]] <- stats::setNames(
          rep(nn$loss, n_delta),
          names_delta
        )
        private$reason_run[[l_index]] <- stats::setNames(
          rep("ok", n_delta),
          names_delta
        )
        private$converged_run[[l_index]] <- stats::setNames(
          rep(TRUE, n_delta),
          names_delta
        )
        private$sinkhorn_floor_run[[l_index]] <- stats::setNames(
          rep(FALSE, n_delta),
          names_delta
        )
        private$sinkhorn_evals_run[[l_index]] <- stats::setNames(
          rep(list(c(fit = 0, polish = 0)), n_delta),
          names_delta
        )
        invisible(NULL)
      },

      lr_reduce = function(loss) {
        #complicatd lr reduce to fix bugs in torch
        sched <- private$sched
        if (is.null(sched)) {
          return(TRUE)
        }

        check <- TRUE

        if (inherits(sched, "lr_reduce_on_plateau")) {
          get_lr <- function() {
            tryCatch(
              sched$get_lr(),
              error = function(e) {
                sapply(sched$optimizer$state_dict()$param_groups, function(p) {
                  p[["lr"]]
                })
              }
            )
          }
          check <- FALSE

          old_mode <- sched$threshold_mode
          if (as.logical(loss == sched$best)) {
            sched$threshold_mode <- "abs"
          }

          init_lr <- sched$optimizer$defaults$lr
          lr <- get_lr()
          min_lr <- sched$min_lrs[[1]]

          improved <- as.logical(sched$.is_better(loss, sched$best))
          sched$step(loss)

          if (
            inherits(private$opt, "optim_lbfgs") &&
              isTRUE(private$opt$defaults$line_search_fn == "strong_wolfe")
          ) {
            if (private$lbfgs_count == sched$patience) {
              if (private$lbfgs_reset > 0) {
                check <- TRUE
              }
              best <- sched$best
              private$torch_optim_reset()
              private$lbfgs_count <- 0L
              private$lbfgs_reset <- private$lbfgs_reset + 1L
              private$sched$best <- best
            } else if (!improved) {
              private$lbfgs_count <- private$lbfgs_count + 1L
            } else if (improved) {
              private$lbfgs_count <- 0L
              private$lbfgs_reset <- 0L
            }
          } else {
            # if ( sched$num_bad_epochs == sched$patience && init_lr != lr) {
            if (abs(lr - min_lr) / (lr + .Machine$double.eps) < 1e-3) {
              check <- TRUE
            } else {
              check <- FALSE
            }
          }

          sched$threshold_mode <- old_mode
        } else {
          sched$step()
        }

        return(check)
      },
      # holder variable for selected optimization method
      optimization_step = "function",

      # absolute floor for the convergence tests, so a loss near zero is not
      # held to a change below floating point resolution
      convergence_scale = function() {
        max(vapply(
          as.list(private$ot_objects),
          cot_conv_scale,
          numeric(1L)
        ))
      },

      # split the objective into a weighted sum of terms plus a constant.
      # Returns NULL if the objective is not linear in its terms
      linear_terms = function(expr = private$objective) {
        if (is.numeric(expr)) {
          if (length(expr) != 1L || !is.finite(expr)) {
            return(NULL)
          }
          return(list(terms = list(), const = as.numeric(expr)))
        }
        if (!is.call(expr) || !is.symbol(expr[[1L]])) {
          return(NULL)
        }
        fun <- as.character(expr[[1L]])
        args <- as.list(expr)[-1L]

        # a term looks like oop_loss_select(private$ot_objects[["key"]])
        kind <- switch(
          fun,
          oop_loss_select = "sinkhorn",
          oop_penalty_select = "penalty",
          NULL
        )
        if (!is.null(kind)) {
          registry <- switch(
            kind,
            sinkhorn = quote(private$ot_objects),
            penalty = quote(private$measure_penalties)
          )
          if (
            length(args) != 1L ||
              !rlang::is_call(args[[1L]], "[[", n = 2L) ||
              !identical(args[[1L]][[2L]], registry) ||
              !rlang::is_string(args[[1L]][[3L]])
          ) {
            return(NULL)
          }
          term <- list(kind = kind, key = args[[1L]][[3L]], coef = 1)
          return(list(terms = list(term), const = 0))
        }

        if (
          !(fun %in% c("(", "+", "-", "*", "/")) ||
            !(length(args) %in% 1:2)
        ) {
          return(NULL)
        }
        lhs <- private$linear_terms(args[[1L]])
        if (is.null(lhs)) {
          return(NULL)
        }

        # apply f to the coefficients and the constant
        rescale <- function(x, f) {
          x$terms <- lapply(x$terms, function(term) {
            term$coef <- f(term$coef)
            term
          })
          x$terms <- Filter(function(term) term$coef != 0, x$terms)
          x$const <- f(x$const)
          x
        }

        if (length(args) == 1L) {
          return(switch(
            fun,
            "(" = ,
            "+" = lhs,
            "-" = rescale(lhs, function(v) -v),
            NULL
          ))
        }

        rhs <- private$linear_terms(args[[2L]])
        if (is.null(rhs)) {
          return(NULL)
        }
        if (fun == "*") {
          if (length(rhs$terms) == 0L) {
            return(rescale(lhs, function(v) v * rhs$const))
          }
          if (length(lhs$terms) == 0L) {
            return(rescale(rhs, function(v) lhs$const * v))
          }
          return(NULL)
        }
        if (fun == "/") {
          if (length(rhs$terms) != 0L || rhs$const == 0) {
            return(NULL)
          }
          return(rescale(lhs, function(v) v / rhs$const))
        }
        if (fun == "-") {
          rhs <- rescale(rhs, function(v) -v)
        }

        # add the two sides, summing the coefficients of repeated terms
        terms <- lhs$terms
        for (term in rhs$terms) {
          same <- vapply(
            terms,
            function(old) old$kind == term$kind && old$key == term$key,
            logical(1L)
          )
          if (any(same)) {
            i <- which(same)
            terms[[i]]$coef <- terms[[i]]$coef + term$coef
          } else {
            terms <- c(terms, list(term))
          }
        }
        terms <- Filter(function(term) term$coef != 0, terms)
        list(terms = terms, const = lhs$const + rhs$const)
      },

      # TRUE when the objective is one Sinkhorn term with a positive
      # coefficient, plus any constant
      single_sinkhorn_term = function() {
        lt <- private$linear_terms()
        !is.null(lt) &&
          length(lt$terms) == 1L &&
          identical(lt$terms[[1L]]$kind, "sinkhorn") &&
          lt$terms[[1L]]$coef > 0
      },

      # TRUE when an OT-layer solver can run on this problem, or a string saying
      # what blocks it. Uses the current epsilon of the OT objects. The COT
      # solvers add their own checks on top
      solver_eligibility = function(
        solver = c("lbfgs", "frankwolfe", "mirror", "certificate")
      ) {
        solver <- match.arg(solver)
        # the autograd solvers only need a value
        if (solver %in% c("lbfgs", "frankwolfe")) {
          return(TRUE)
        }

        if (length(private$target_objects) != 0L) {
          return(paste(solver, "does not support balance constraints"))
        }

        # shape of the objective
        lt <- private$linear_terms()
        if (is.null(lt)) {
          obj <- paste(deparse(private$objective), collapse = " ")
          obj <- gsub(
            'oop_loss_select\\(private\\$ot_objects\\[\\["([^"]*)"\\]\\]\\)',
            "OT(\\1)",
            gsub(" +", " ", obj)
          )
          if (nchar(obj) > 120L) {
            obj <- paste0(substr(obj, 1L, 117L), "...")
          }
          return(sprintf(
            "%s requires a linear objective; found `%s`",
            solver,
            obj
          ))
        }
        if (length(lt$terms) == 0L) {
          return(paste(solver, "requires an objective with at least one term"))
        }

        # name the term only when there is more than one
        term_label <- function(term) {
          if (length(lt$terms) == 1L) {
            return("")
          }
          sprintf(" (%s term %s)", term$kind, term$key)
        }
        for (term in lt$terms) {
          if (term$coef <= 0) {
            return(sprintf(
              "%s does not support non-positive coefficients; found %s%s",
              solver,
              format(term$coef),
              term_label(term)
            ))
          }
        }

        # adapted measures
        addresses <- private$measure_keys(private$measures)
        adapt <- vapply(
          addresses,
          function(add) private$measures[[add]]$adapt,
          character(1L)
        )
        adapted <- addresses[adapt != "none"]
        if (length(adapted) == 0L) {
          return(sprintf(
            "%s requires a measure with adapt = \"weights\"; no measure is adapted",
            solver
          ))
        }
        other <- setdiff(adapt, c("none", "weights"))
        if (length(other) != 0L) {
          return(sprintf(
            "%s requires adapt = \"weights\" for every adapted measure; found adapt = \"%s\"",
            solver,
            other[[1L]]
          ))
        }

        # what each term can provide
        for (term in lt$terms) {
          if (term$kind != "sinkhorn") {
            return(sprintf(
              "%s does not support %s term %s",
              solver,
              term$kind,
              term$key
            ))
          }
          adds <- private$problems[[term$key]]
          ot <- private$ot_objects[[term$key]]
          if (!any(adds %in% adapted)) {
            next # constant term
          }
          if (identical(adds[[1L]], adds[[2L]])) {
            return(paste0(
              solver,
              " does not support the same adapted measure on both sides",
              term_label(term)
            ))
          }
          if (is.null(ot)) {
            return(paste(solver, "requires setup_arguments() to be run first"))
          }
          if (!isTRUE(ot$debias)) {
            return(paste(solver, "requires a debiased problem (debias = TRUE)"))
          }
          if (!is.finite(ot$epsilon) || ot$epsilon <= 0) {
            return(sprintf(
              "%s requires a finite positive epsilon; found %s",
              solver,
              format(ot$epsilon)
            ))
          }
          # the certificate also runs on online costs
          if (solver == "mirror" && !isTRUE(ot$tensorized)) {
            return(paste0(
              solver,
              " requires tensorized costs",
              term_label(term)
            ))
          }
        }
        TRUE
      },

      # value of one Sinkhorn term, and its gradient in the weights of each
      # measure in `adapted` (a list named by measure address)
      sinkhorn_term_eval = function(key, adapted, niter, tol) {
        ot <- private$ot_objects[[key]]
        adds <- private$problems[[key]] # sides a and b
        is_adapted <- adds %in% adapted
        if (all(is_adapted) && identical(adds[[1L]], adds[[2L]])) {
          stop(
            "An OTProblem with the same adapted measure on both sides has no oracle gradient. Use an autograd solver."
          )
        }

        # constant term
        if (!any(is_adapted)) {
          eps <- as.numeric(ot$epsilon)
          if (
            is.finite(eps) &&
              eps > 0 &&
              !identical(ot$.__enclos_env__$private$pot_eps, eps)
          ) {
            ot$sinkhorn_opt(niter = niter, tol = tol)
          }
          return(list(value = oop_loss_select(ot)$detach(), grad = list()))
        }

        # evaluate at the current weights of the measures
        if (is_adapted[[1L]]) {
          ot$a <- private$measures[[adds[[1L]]]]$weights$detach()
        }
        if (is_adapted[[2L]]) {
          ot$b <- private$measures[[adds[[2L]]]]$weights$detach()
        }
        side <- c("a", "b")[is_adapted]
        ev <- ot$value_grad(side = side, niter = niter, tol = tol)
        list(
          value = ev$value,
          grad = stats::setNames(ev$grad[side], adds[is_adapted])
        )
      },

      # value of a linear objective and its gradient in the weights (not the log
      # weights) of each adapted measure, without autograd.
      # hess is a placeholder for the polish and isn't used yet
      objective_eval = function(
        niter = private$ot_niter,
        tol = private$ot_tol,
        hess = NULL
      ) {
        lt <- private$linear_terms()
        if (is.null(lt)) {
          stop(
            "objective_eval requires a linear objective: a weighted sum of OTProblems plus a constant."
          )
        }
        kinds <- vapply(lt$terms, function(term) term$kind, character(1L))
        if (any(kinds != "sinkhorn")) {
          stop("objective_eval only supports Sinkhorn terms.")
        }
        addresses <- private$measure_keys(private$measures)
        adapt <- vapply(
          addresses,
          function(add) private$measures[[add]]$adapt,
          character(1L)
        )
        if (!all(adapt %in% c("none", "weights"))) {
          stop(
            "objective_eval requires every adapted measure to have adapt = 'weights'."
          )
        }
        adapted <- addresses[adapt == "weights"]

        grad <- rlang::env()
        class(grad) <- c("weightEnv", class(grad))

        torch::with_no_grad({
          evals <- lapply(lt$terms, function(term) {
            private$sinkhorn_term_eval(term$key, adapted, niter, tol)
          })

          if (
            length(evals) == 1L && lt$terms[[1L]]$coef == 1 && lt$const == 0
          ) {
            # a single plain term is returned as is
            value <- evals[[1L]]$value
            for (m in names(evals[[1L]]$grad)) {
              grad[[m]] <- evals[[1L]]$grad[[m]]
            }
          } else {
            # numbers go on the right: torch rounds left ones to float32
            value <- torch::torch_zeros(
              1L,
              dtype = self$dtype,
              device = self$device
            )$squeeze()
            for (k in seq_along(evals)) {
              coef <- lt$terms[[k]]$coef
              value <- value + evals[[k]]$value * coef
              for (m in names(evals[[k]]$grad)) {
                g <- evals[[k]]$grad[[m]] * coef
                grad[[m]] <- if (is.null(grad[[m]])) g else grad[[m]] + g
              }
            }
            value <- value + lt$const
          }
        })

        list(value = value, grad = grad, hess = NULL)
      },

      # Frank-Wolfe gap of the objective, summed over the adapted measures.
      # eval is the output of objective_eval at the current weights
      objective_kkt = function(eval = NULL, support.tol = 1e-10) {
        if (is.null(eval)) {
          eval <- private$objective_eval()
        }
        addresses <- private$measure_keys(eval$grad)
        per_measure <- lapply(addresses, function(m) {
          weight_kkt(
            private$measures[[m]]$weights$detach(),
            eval$grad[[m]]$detach(),
            support.tol = support.tol
          )
        })
        names(per_measure) <- addresses
        gaps <- vapply(per_measure, function(kkt) kkt$fw_gap, numeric(1L))
        list(fw_gap = sum(gaps), per_measure = per_measure, value = eval$value)
      },

      # the optimality test applies when the objective is a single debiased
      # Sinkhorn divergence in the weights of its first measure
      optimality_check_eligible = function() {
        if (
          !isTRUE(private$solver_eligibility("certificate")) ||
            length(private$ot_objects) != 1L ||
            !private$single_sinkhorn_term()
        ) {
          return(FALSE)
        }
        ot_name <- ls(private$ot_objects)[[1L]]
        adapt <- vapply(
          private$problems[[ot_name]],
          function(add) private$measures[[add]]$adapt,
          character(1L)
        )
        identical(unname(adapt), c("weights", "none"))
      },

      # legacy CCP stall test; polish_result checks convergence
      optimality_ok = function(tol, scale) {
        ot <- private$ot_objects[[ls(private$ot_objects)[[1L]]]]
        kkt_tol <- max(tol, 1e-6)
        torch::with_no_grad({
          # refreshes the potentials at the current weights. Not self$loss:
          # a scale or constant in the objective would change the relative gap
          private$ot_update()
          divergence <- oop_loss_select(ot)$detach()$to(device = "cpu")$item()
          fw_gap <- cot_ccp_kkt(ot)$fw_gap
        })
        private$phase1_cert <- list(fw_gap = fw_gap, divergence = divergence)
        resid <- fw_gap / max(abs(divergence), scale)
        (is.finite(resid) && resid <= kkt_tol) ||
          divergence <= kkt_tol * scale
      },

      # optimization inner loop
      optimization_loop = function(niter, tol) {
        # set initial loss
        loss_old <- self$loss$detach()$item()

        # check convergence variable initialization
        check <- TRUE
        converged_flag <- FALSE
        stopped_by_rule <- FALSE
        private$phase1_cert <- list(fw_gap = NA_real_, divergence = NA_real_)
        scale <- private$convergence_scale()
        check_optimality <- private$optimality_check_eligible()

        # run optimization steps for given penalties
        for (i in 1:niter) {
          # take opt step and return loss
          loss <- private$optimization_step(
            private$opt,
            private$osqp_args,
            tol = tol
          )$detach()$to(device = "cpu")$item()

          # reduce lr
          check <- private$lr_reduce(loss)
          # check <- lr_reduce(opt_sched, loss$detach())

          # stop on loss stall; polish_result checks convergence
          if (
            check &&
              (i > 1) &&
              converged(loss, loss_old, tol, scale = scale)
          ) {
            converged_flag <- !check_optimality ||
              private$optimality_ok(tol, scale)
            stopped_by_rule <- TRUE
            break
          }

          # if not converged, save old loss
          loss_old <- loss
        }

        #reset torch optimizer if present
        private$torch_optim_reset()
        private$lbfgs_count <- private$lbfgs_reset <- 0L

        return(list(
          loss = loss,
          iter = i,
          converged = converged_flag,
          stopped_by_rule = stopped_by_rule,
          fw_gap = private$phase1_cert$fw_gap,
          divergence = private$phase1_cert$divergence
        ))
      },

      #update ot problems
      ot_update = function(
        only_params = TRUE,
        get_weights = TRUE,
        use_grad = TRUE
      ) {
        ot_adds <- ls(private$ot_objects)
        param_adds <- ls(private$parameters)

        # set weights
        if (isTRUE(get_weights)) {
          private$weights <- private$get_weights()
        }

        # variables for the loop
        has_grad <- weight_grad <- cost_grad <- FALSE
        problem_addy <- NULL
        measure_1 <- measure_2 <- NULL

        cost_forward <- function(add_1, add_2, ot) {
          measure_1 <- private$measures[[add_1]]
          measure_2 <- private$measures[[add_2]]
          a_1 <- measure_1$adapt
          a_2 <- measure_2$adapt

          if (a_1 == "x" || a_2 == "x") {
            x <- measure_1$.__enclos_env__$private$data_
            y <- measure_2$.__enclos_env__$private$data_

            moved <- c(
              if (a_1 == "x" || x$requires_grad) "x",
              if (a_2 == "x" || y$requires_grad) "y"
            )
            ot$update_points(x, y, moved = moved)
            has_grad <- TRUE
          } else {
            has_grad <- FALSE
          }

          return(has_grad)
        }

        weights_forward <- function(add_1, add_2, ot) {
          has_grad <- FALSE
          if (private$measures[[add_1]]$adapt == "weights") {
            ot$a <- private$weights[[add_1]]
            has_grad <- TRUE
          }
          if (private$measures[[add_2]]$adapt == "weights") {
            ot$b <- private$weights[[add_2]]
            has_grad <- TRUE
          }
          return(has_grad)
        }

        # loop over OT problems
        ot_prob_loop <- function() {
          cur_ot <- NULL
          for (addy in ot_adds) {
            cur_ot <- private$ot_objects[[addy]]

            # need to update weights used
            problem_addy <- private$problems[[addy]]

            # update cost if needed
            cost_grad <- cost_forward(
              problem_addy[[1L]],
              problem_addy[[2L]],
              cur_ot
            )

            # update weights if needed
            wt_grad <- weights_forward(
              problem_addy[[1L]],
              problem_addy[[2L]],
              cur_ot
            )

            has_grad <- (cost_grad || wt_grad)

            # run sinkhorn if needed
            if (is.finite(cur_ot$epsilon) && (has_grad || !only_params)) {
              cur_ot$sinkhorn_opt(
                niter = private$ot_niter,
                tol = private$ot_tol
              )
            }
          }
        }
        # differential run with/without grad
        if (use_grad) {
          ot_prob_loop() # grad, if needed
        } else {
          torch::with_no_grad(ot_prob_loop) # no grad
        }
      },
      # return or set parameter weights
      parameters_get_set = function(value, clone = FALSE) {
        # return a clone of the weights
        if (missing(value)) {
          out <- rlang::env()
          class(out) <- c("weightEnv", class(out))

          param_addresses <- ls(private$parameters)
          for (v in param_addresses) {
            out[[v]] <- if (isTRUE(clone)) {
              if (private$measures[[v]]$adapt == "weights") {
                private$measures[[v]]$weights$detach()$clone()
              } else if (private$measures[[v]]$adapt == "x") {
                private$measures[[v]]$x$detach()$clone()
              }
            } else {
              if (private$measures[[v]]$adapt == "weights") {
                private$measures[[v]]$weights
              } else if (private$measures[[v]]$adapt == "x") {
                private$measures[[v]]$x
              }
            }
          }
          return(out)
        }

        # set weights
        param_addresses <- ls(private$parameters)

        if (!rlang::is_environment(value)) {
          names(value) <- value_addresses <- 1:length(value)
        } else {
          value_addresses <- ls(value)
        }

        if (length(value_addresses) == length(param_addresses)) {
          v <- NULL
          u <- NULL
          torch::with_no_grad(
            for (i in seq_along(param_addresses)) {
              v <- param_addresses[[i]]
              u <- value_addresses[[i]]
              if (private$measures[[v]]$adapt == "weights") {
                private$measures[[v]]$weights <- value[[u]]
              } else if (private$measures[[v]]$adapt == "x") {
                private$measures[[v]]$x <- value[[u]]
              } else {
                stop(
                  "Error in assignment. Tried to assign to a measure without any gradients."
                )
              }
            }
          )
        } else {
          stop("Input must have same number of groups as do the parameters.")
        }
      },

      torch_optim_step = function(opt, osqp_args = NULL, tol) {
        closure <- function() {
          opt$zero_grad()
          # self$forward()
          loss <- private$bal_param_update(osqp_args = osqp_args, tol) +
            self$loss

          # only run ot if no bal constraint violations
          # if (loss$item() == 0) {
          # private$ot_update()
          # loss <- self$loss + loss
          # }

          loss$backward()
          return(loss$to(device = "cpu"))
        }

        if (inherits(opt, "optim_lbfgs")) {
          loss <- opt$step(closure)
          if (self$device$type == "mps") {
            nms <- names(opt$param_groups[[1]]$params)
            for (i in nms) {
              opt$param_groups[[1]]$params[[i]]$requires_grad <- TRUE
            }
          }
        } else {
          loss <- closure()
          opt$step()
        }

        return(loss)
      },
      torch_optim_setup = function(torch_optim, torch_scheduler, torch_args) {
        names_args <- names(torch_args)
        optim_args_names <- names(formals(torch_optim))
        opt_args <- torch_args[match(
          optim_args_names,
          names_args,
          nomatch = 0L
        )]
        opt_call <- rlang::call2(
          torch_optim,
          params = private$parameters,
          !!!opt_args
        )
        private$opt <- eval(opt_call)

        torch_lbfgs_check(private$opt)

        private$optimization_step <- private$torch_optim_step

        if (!is.null(torch_scheduler)) {
          scheduler_args_names <- names(formals(torch_scheduler))
          sched_args <- torch_args[match(
            scheduler_args_names,
            names_args,
            nomatch = 0L
          )]
          if (
            inherits(torch_scheduler, "lr_reduce_on_plateau") &&
              is.null(sched_args$patience)
          ) {
            sched_args$patience <- 1L
          }
          if (
            inherits(torch_scheduler, "lr_reduce_on_plateau") &&
              is.null(sched_args$min_lr) &&
              inherits(private$opt, "optim_lbfgs")
          ) {
            sched_args$min_lr <- private$opt$defaults$lr * 1e-3
          }
          scheduler_call <- rlang::call2(
            torch_scheduler,
            optimizer = private$opt,
            !!!sched_args
          )
          opt_sched <- eval(scheduler_call)
        } else {
          opt_sched <- scheduler_call <- NULL
        }

        private$opt_calls <- list(opt = opt_call, sched = scheduler_call)

        private$sched <- opt_sched

        # return(list(opt = opt, opt_call = opt_call,
        #             sched = opt_sched, sched_call = scheduler_call))
      },
      torch_optim_reset = function(lr = NULL) {
        if (!is.null(private$opt)) {
          opt_call <- private$opt_calls$opt
          if (is.null(lr)) {
            private$opt <- eval(rlang::call_modify(
              opt_call,
              params = private$parameters
            ))
          } else {
            # browser()
            # def <- rlang::call_match(opt_call[[1]], opt_call, defaults = TRUE)
            private$opt <- eval(rlang::call_modify(
              opt_call,
              params = private$parameters,
              lr = lr
            ))
          }
        }

        if (!is.null(private$sched)) {
          private$sched <- eval(rlang::call_modify(
            private$opt_calls$sched,
            optimizer = private$opt
          ))
        }
      },
      set_epsilon = function(epsilon) {
        stopifnot("epsilon value must be >= 0" = (epsilon >= 0))
        ot_prob_names <- ls(private$ot_objects)
        for (v in ot_prob_names) {
          private$ot_objects[[v]]$epsilon <- epsilon
        }
      },
      set_delta = function(delta) {
        if (length(private$target_objects) > 0 && !is.na(delta)) {
          stopifnot("delta value must be >= 0" = (delta >= 0))
          target_names <- ls(private$target_objects)
          for (v in target_names) {
            if (!private$target_objects[[v]]$bf$requires_grad) {
              private$target_objects[[v]]$delta <- delta
            }
          }
        }
      },
      set_hyperparameters = function(epsilon, delta) {
        if (!missing(epsilon)) {
          private$set_epsilon(epsilon)
        }

        if (!missing(delta)) {
          private$set_delta(delta)
        }
      },
      setup_choose_hyperparameters = function() {
        return(
          list(
            delta = private$hyper_list$delta,
            lambda = private$hyper_list$epsilon,
            lambda_input = private$hyper_input_list$epsilon,
            converged = private$converged_run,
            weights_list = private$weights_list
          )
        )
      },
      select_lambda_metric = function(
        weights_list,
        weights_converged,
        lambda_values,
        lambda_input_values,
        lambda_selector,
        lambda_selector_control,
        n_boot_epsilon,
        epsilon_bootstrap,
        weights_failed = rep(FALSE, length(weights_list))
      ) {
        n_lambda <- length(lambda_values)
        failed <- weights_failed
        candidates <- which(!failed)
        if (!length(candidates)) {
          stop("All lambda fits failed: no usable weights")
        }
        lambda_input_values <- as.numeric(lambda_input_values)
        lambda_metrics <- rep(NA_real_, n_lambda)
        out <- list(
          metrics = lambda_metrics,
          note = NA_character_,
          loo = NA_character_,
          details = NULL,
          selected_index = 1L,
          selected_lambda = lambda_input_values[[1L]],
          selector = "fixed"
        )

        if (n_lambda == 1L) {
          out$note <- "Fixed lambda path; no lambda selection was applied."
          return(out)
        }

        if (lambda_selector == "auto") {
          reason <- private$rbf_unavailable()
          if (
            is.null(reason) &&
              !any(
                !failed &
                  is.finite(lambda_input_values) &
                  lambda_input_values >= 0
              )
          ) {
            reason <- "No finite nonnegative lambda candidates were available."
          }
          if (is.null(reason)) {
            private$prepare_rbf()
            grid <- cot_trt_rbf_grid(
              private$rbf_prepared,
              lambda_input_values,
              !failed,
              cache = private$rbf_cache
            )
            grid$original_index <- private$rbf_input_order
            out$metrics <- grid$scores
            out$selected_index <- grid$selected_index
            out$selected_lambda <- grid$lambda
            out$selector <- "auto"
            out$loo <- grid$criterion
            out$details <- grid
            out$note <- if (sum(grid$eligible) == 1L) {
              "One eligible candidate; no bandwidth choice."
            } else {
              NA_character_
            }
            return(out)
          }
          # "auto" is the default, so unsupported problems use the bootstrap
          out$note <- paste("auto used the bootstrap selector.", reason)
        }

        # Without bootstrap draws every score would be 0 and the first lambda wins
        if (n_boot_epsilon < 1L && length(candidates) > 1L) {
          out$selected_index <- candidates[[1L]]
          out$selected_lambda <- lambda_input_values[[out$selected_index]]
          msg <- sprintf(
            "No lambda selection was done because the bootstrap selector needs nboot >= 1; using the first lambda, %s.",
            format(out$selected_lambda)
          )
          out$note <- if (is.na(out$note)) msg else paste(out$note, msg)
          warning(out$note, call. = FALSE)
          return(out)
        }

        private$set_epsilon(epsilon_bootstrap)
        lambda_metrics <- rep(Inf, n_lambda)
        lambda_metrics[candidates] <- 0
        for (i in seq_len(n_boot_epsilon)) {
          boot_measure <- private$draw_boot_measure()
          lambda_metrics[candidates] <- lambda_metrics[candidates] +
            vapply(
              X = weights_list[candidates],
              FUN = private$eval_lambda,
              FUN.VALUE = 0.0,
              boot = boot_measure
            ) /
              max(n_boot_epsilon, 1L)
        }

        out$metrics <- lambda_metrics
        finite_scores <- candidates[is.finite(lambda_metrics[candidates])]
        out$selected_index <- if (length(finite_scores)) {
          finite_scores[which.min(lambda_metrics[finite_scores])]
        } else {
          candidates[[1L]]
        }
        out$selected_lambda <- lambda_input_values[[out$selected_index]]
        out$selector <- "bootstrap"
        out
      },

      # combine the objective with a number or another OTProblem.
      # left = TRUE puts `o` on the left of the operator
      unaryop = function(o, fun, left = FALSE) {
        if (!is_ot_problem(o)) {
          stopifnot(
            "argument must be a single number or an OTProblem" = is.numeric(o) &&
              length(o) == 1L
          )
          other <- o
        } else {
          stopifnot(self$device == o$device)
          stopifnot(self$dtype == o$dtype)
          private$append(o, "measures")
          private$append(o, "problems")
          other <- o$.__enclos_env__$private$objective
        }
        private$objective <- if (left) {
          rlang::call2(fun, other, private$objective)
        } else {
          rlang::call2(fun, private$objective, other)
        }
      },

      negate = function() {
        private$objective <- rlang::call2("-", private$objective)
      },

      zero_grad = function() {
        for (p in private$parameters) {
          if (torch::is_undefined_tensor(p$grad)) {
            next
          }
          if (!p$requires_grad) {
            warning(
              "One of the objects in parameters doesn't require a grad. Report this bug!"
            )
            next
          }
          torch::with_no_grad(p$grad$copy_(0.0))
        }
      }
    )
  }
)

#' @name OTProblem
#' @param measure_1 An object of class [Measure]
#' @param measure_2 An object of class [Measure]
#' @param ... Not used at this time
#' @return An R6 object of class `OTProblem`.
#' @export
OTProblem <- function(measure_1, measure_2, ...) {
  OTProblem_$new(measure_1 = measure_1, measure_2 = measure_2)
}

is_ot_problem <- function(obj) {
  isTRUE(inherits(obj, "OTProblem"))
}

binaryop <- function(e1, e2, fun) {
  UseMethod("binaryop")
}

#' @export
binaryop.OTProblem <- function(e1, e2, fun) {
  if (!is_ot_problem(e1)) {
    stopifnot("LHS must be numeric or OTProblem" = is.numeric(e1))
    o_new <- e2$clone(deep = TRUE)
    o_old <- e1
  } else if (!is_ot_problem(e2)) {
    stopifnot("RHS must be numeric or OTProblem" = is.numeric(e2))
    o_new <- e1$clone(deep = TRUE)
    o_old <- e2
  } else if (is_ot_problem(e1) && is_ot_problem(e2)) {
    o_new <- e1$clone(deep = TRUE)
    o_old <- e2
  } else {
    stop("error in basic operation on 'OTProblem' objects")
  }

  o_new$.__enclos_env__$private$unaryop(o_old, fun, left = !is_ot_problem(e1))

  return(o_new)
}

#' @export
`+.OTProblem` <- function(e1, e2) {
  if (missing(e2)) {
    return(invisible(e1$clone(deep = TRUE)))
  }
  o_new <- binaryop.OTProblem(e1, e2, "+")
  return(invisible(o_new))
}

#' @export
`-.OTProblem` <- function(e1, e2) {
  if (missing(e2)) {
    o_new <- e1$clone(deep = TRUE)
    o_new$.__enclos_env__$private$negate()
    return(invisible(o_new))
  }
  o_new <- binaryop.OTProblem(e1, e2, "-")
  return(invisible(o_new))
}

#' @export
`*.OTProblem` <- function(e1, e2) {
  o_new <- binaryop.OTProblem(e1, e2, "*")
  return(invisible(o_new))
}

#' @export
`/.OTProblem` <- function(e1, e2) {
  o_new <- binaryop.OTProblem(e1, e2, "/")
  return(invisible(o_new))
}


OTProblem_$set("private", "draw_boot_measure", function() {
  addresses <- private$measure_keys(private$measures)

  out <- rlang::env()
  n <- NULL
  prob <- NULL
  meas <- NULL

  for (add in addresses) {
    meas <- private$measures[[add]]
    n <- meas$n
    prob <- meas$init_weights
    out[[add]] <- prob$multinomial(n, replacement = TRUE)$add(1L)$bincount(
      minlength = n
    )
  }

  return(out)
})

OTProblem_$set("private", "eval_delta", function(wts, boot) {
  addresses <- private$measure_keys(private$target_objects)
  means <- rep(0.0, length(addresses)) |> setNames(addresses)
  ns <- rep(0.0, length(addresses)) |> setNames(addresses)
  n <- NULL
  w <- NULL
  b <- NULL
  m <- NULL
  s <- NULL
  w_star <- NULL
  target_obj <- NULL

  for (add in addresses) {
    if (private$measures[[add]]$adapt == "weights") {
      w <- wts[[add]]
    } else {
      w <- self$measure[[add]]$init_weights
    }
    b <- boot[[add]]

    target_obj <- private$target_objects[[add]]
    n <- nrow(target_obj$bf)

    w_star <- renormalize(w * b)
    if (!target_obj$bf$requires_grad) {
      m <- target_obj$bf$transpose(2, 1)$matmul(w_star)
      targ <- target_obj$bt
    } else {
      s <- target_obj$bf$detach()$std(1)
      m <- target_obj$bf$detach()$mean(1) / s
      targ <- target_obj$bt / s
    }

    means[[add]] <- (m - targ)$abs()$mean()$item()
    ns[[add]] <- n
  }

  return(weighted.mean(means, ns))
})

OTProblem_$set("private", "eval_lambda", function(wts, boot) {
  addresses <- private$measure_keys(private$measures)
  prob_adds <- ls(private$ot_objects)
  wt_adds <- ls(wts)
  sel_probs <- NULL
  prob_hold <- NULL
  p1_add <- p2_add <- NULL

  n <- NULL
  w <- NULL
  b <- NULL
  m <- NULL
  w_star <- NULL
  ot_obj <- NULL
  meas <- NULL

  for (add in addresses) {
    b <- boot[[add]]
    meas <- private$measures[[add]]

    w <- if (add %in% wt_adds) {
      wts[[add]]$detach()
    } else {
      meas$init_weights$detach()
    }

    # renormalize so the bootstrap measure has mass 1; otherwise the random
    # total mass of w * b rewards concentrated weights
    if (meas$adapt == "weights" || meas$adapt == "none") {
      w_star <- renormalize(w * b)
    } else if (meas$adapt == "x") {
      w_star <- renormalize(meas$init_weights * b)
    } else {
      stop("Bug in this if else statement!")
    }

    sel_probs <- prob_adds[grep(add, prob_adds)]
    for (i in sel_probs) {
      prob_hold <- private$problems[[i]]
      p1_add <- prob_hold[[1]]
      p2_add <- prob_hold[[2]]
      if (p1_add == add) {
        private$ot_objects[[i]]$a <- w_star
      } else if (p2_add == add) {
        private$ot_objects[[i]]$b <- w_star
      } else {
        stop("Problem address not found. You found a bug!")
      }
    }
  }

  # costs of the candidate points. By problem, not by measure, so that with two
  # adapted sides both are at their candidate values
  points <- function(add) {
    if (private$measures[[add]]$adapt == "x" && add %in% wt_adds) {
      wts[[add]]$detach() # the data values in this case, not weights
    } else {
      private$measures[[add]]$x$detach()
    }
  }
  for (p in prob_adds) {
    prob_hold <- private$problems[[p]]
    p1_add <- prob_hold[[1]]
    p2_add <- prob_hold[[2]]
    moved <- c(
      if (private$measures[[p1_add]]$adapt == "x") "x",
      if (private$measures[[p2_add]]$adapt == "x") "y"
    )
    if (length(moved) > 0) {
      private$ot_objects[[p]]$update_points(
        points(p1_add),
        points(p2_add),
        moved = moved
      )
    }
  }

  if (is.finite(private$ot_objects[[i]]$epsilon)) {
    for (o in ls(private$ot_objects)) {
      private$ot_objects[[o]]$sinkhorn_opt(20, 1e-3)
    }
  }
  # Not self$loss: its ot_update() puts the fitted weights back in place of
  # the bootstrapped candidate weights set above
  # penalties count as 0, so candidates are scored on the divergence alone
  mask <- new.env(parent = environment())
  mask$oop_penalty_select <- function(...) 0
  val <- eval(private$objective, mask)
  dists <- if (inherits(val, "torch_tensor")) {
    val$detach()$item()
  } else {
    as.numeric(val)
  }
  return(dists)
})


# operators to add weight environments for OTProblems
setOldClass("weightEnv")
binaryop.weightEnv <- function(e1, e2, fun) {
  we1 <- inherits(e1, "weightEnv")
  we2 <- inherits(e2, "weightEnv")

  if (isFALSE(we1) || isFALSE(we2)) {
    if (we1 && !we2) {
      w1 <- e1
      w2 <- e2
    } else if (!we1 && we2) {
      w1 <- e2
      w2 <- e1
    } else {
      stop("You found a bug!")
    }
    return(unaryop.weightEnv(w1, w2, fun))
  }

  listE1 <- ls(e1)
  listE2 <- ls(e2)

  stopifnot(
    "weightEnv objects must have the same length." = length(listE1) ==
      length(listE2)
  )

  out <- rlang::env()
  class(out) <- c("weightEnv", class(out))
  for (i in seq_along(e1)) {
    v <- listE1[[i]]
    u <- listE2[[i]]
    out[[v]] <- fun(e1[[u]], e2[[v]])
  }

  return(out)
}

unaryop.weightEnv <- function(e1, e2, fun) {
  listE1 <- ls(e1)

  out <- rlang::env()
  class(out) <- c("weightEnv", class(out))
  for (e in listE1) {
    out[[e]] <- fun(e1[[e]], e2)
  }

  return(out)
}

#' @export
`+.weightEnv` <- function(e1, e2) {
  binaryop(e1, e2, `+`)
}

#' @export
`-.weightEnv` <- function(e1, e2) {
  binaryop(e1, e2, `-`)
}

#' @export
`*.weightEnv` <- function(e1, e2) {
  binaryop(e1, e2, `*`)
}

#' @export
`/.weightEnv` <- function(e1, e2) {
  binaryop(e1, e2, `/`)
}


#' @export
sum.weightEnv <- function(..., na.rm = FALSE) {
  out <- 0.0
  l <- list(...)
  if (length(l) == 1) {
    e1 <- l[[1]]
    listE1 <- ls(e1)
    for (e in listE1) {
      out <- sum(e1[[e]]) + out
    }
  } else {
    for (i in seq_along(l)) {
      out <- sum(l[[i]]) + out
    }
  }

  return(out)
}


#### Optimizers relying on OTProblem class ####
# Nearest-neighbour matching with replacement: each target's mass goes to its
# closest source. This is the lambda -> 0 limit of the COT problem; the loss is
# the matched cost sum_j b_j min_i C_ij, the unregularized OT distance at w.
cot_nnm_fit <- function(C_xy, b, n, tensorized) {
  if (tensorized) {
    mins <- C_xy$data$argmin(1)
    cost <- C_xy$data$min(dim = 1L)[[1L]]
  } else {
    x <- C_xy$data$x
    y <- C_xy$data$y
    mins <- online_by_rows(C_xy, y, x, function(Cb, i) Cb$argmin(2))
    cost <- online_by_rows(C_xy, y, x, function(Cb, i) Cb$min(dim = 2L)[[1L]])
  }
  w <- torch::torch_bincount(self = mins, weights = b, minlength = n)
  list(weights = w, loss = (cost * b)$sum()$item())
}

#### NNM class ####
# maybe make a part of OTProblem...unclear how to unite several problems though...
NNM <- R6::R6Class(
  classname = "NNM",
  public = {
    list(
      setup_arguments = function(
        epsilon = NULL,
        delta = NULL,
        grid.length = 7L,
        cost.function = NULL,
        p = 2,
        cost.online = "auto",
        debias = TRUE,
        diameter = NULL,
        ot_niter = 1000L,
        ot_tol = 1e-5,
        polish = c("none", "auto")
      ) {
        super$setup_arguments(
          epsilon = 0,
          delta = NULL,
          grid.length = 1,
          cost.function = cost.function,
          p = p,
          cost.online = cost.online,
          debias = FALSE,
          diameter = diameter,
          ot_niter = ot_niter,
          ot_tol = ot_tol,
          polish = polish
        )
        ot <- private$ot_objects[[ls(private$ot_objects)[[1]]]]
        # private$device <- ot$device
        private$C_xy <- ot$C_xy
        private$tensorized <- ot$tensorized
        private$b <- ot$b
        private$n <- as.integer(ot$n)
      },
      solve = function(...) {
        w_nnm <- cot_nnm_fit(
          private$C_xy,
          private$b,
          private$n,
          private$tensorized
        )$weights

        for (m in ls(private$measures)) {
          if (private$measures[[m]]$adapt == "weights") {
            private$measures[[m]]$weights <- w_nnm
          }
        }
      },
      choose_hyperparameters = function(...) {
        self$selected_epsilon <- 0.0
      }
    )
  },
  private = list(
    b = "tensor",
    C_xy = "cost",
    device = "torch_device",
    n = "integer",
    tensorized = "logical"
  ),
  inherit = OTProblem_
)

#### Primal optimizer ####
# this uses the cotOOP paradigm, OTProblem
# therefore, no individual functions

#### Dual function optimizer ####

# forward functions in torchscript
dual_forward_code_tensorized <- "
def torch_log_weights(a: Tensor):
  a_log = a.detach().log() 
  return a_log

def center(x: Tensor) -> Tensor:
   return x - x.mean()
def calc_w1(
    u: Tensor,       # u = f / eps
    C_xy: Tensor,    # shape n x m
    a_log: Tensor,
    b_log: Tensor,   # log target weights, shape m
    eps: float,
    n: int
) -> Tensor:
  # score_ij = (f_i - C_ij) / eps
  score = u.view(n, 1) - C_xy / eps

  # log column scaling so columns sum to b_j
  v = b_log - score.logsumexp(dim=0)

  # row marginal of coupling
  log_pi = score + v.view(1, -1)
  w1 = log_pi.logsumexp(dim=1).exp()

  return w1
 
def calc_w2(u: Tensor, C_xx: Tensor, a_log: Tensor, eps: float, n: int) -> Tensor:
  # u = f / eps
  # log_raw_i = logsumexp_j(u_i + u_j - C_ij / eps)
  log_raw = (u.view(n, 1) + u.view(1, n) - C_xx / eps).logsumexp(dim=1)

  # normalize over i
  w2 = log_raw.log_softmax(dim=0).exp()
  return w2
  
def cot_dual(gamma: Tensor, C_xy: Tensor, C_xx: Tensor, a_log: Tensor, b_log: Tensor, eps: float, n: int):
  u = gamma.detach() - gamma.detach().max()
  score = u.view(n, 1) - C_xy / eps
  g = b_log - score.logsumexp(dim=0)
  cross_lse = (g.view(1, -1) - C_xy / eps).logsumexp(dim=1)
  self_lse = (u.view(1, n) - C_xx / eps).logsumexp(dim=1)
  log_raw = u + self_lse
  log_z = log_raw.logsumexp(dim=0)
  log_w1 = u + cross_lse
  log_w2 = log_raw - log_z
  w1 = log_w1.exp()
  w2 = log_w2.exp()
  # Cancel u analytically: even underflowed weights have a finite residual.
  d = cross_lse - self_lse + log_z
  measure_diff = (w1 - w2).detach()
  loss = -(gamma - gamma.mean()).dot(measure_diff)
  return {'loss': loss, 'avg_diff': measure_diff.norm(),
          'bf_diff': torch.zeros(1, dtype=loss.dtype), 'w1': w1,
          'w2': w2, 'log_w1': log_w1, 'log_w2': log_w2, 'd': d}
  
def cot_bf_dual(gamma: Tensor, C_xy: Tensor, C_xx: Tensor, a_log: Tensor, b_log: Tensor, eps: float, n: int, beta: Tensor, bf: Tensor, bt: Tensor, delta: float):
  gamma_centered = gamma - gamma.mean()
  f_star = gamma_centered.detach()
  w1 = calc_w1(f_star, C_xy, a_log, b_log, eps, n)
  w2 = calc_w2(f_star, C_xx, a_log, eps, n)
  
  measure_diff = (w1-w2).detach()
  loss_gamma = gamma_centered.dot(measure_diff) 
  
  bf_diff = bf.transpose(0,1).matmul(w1) - bt
  
  beta_check = bf_diff * beta.detach() - delta * beta.detach().abs()
  
  loss_beta = bf_diff.dot(beta) - beta.abs().sum() * delta
  
  loss = (loss_gamma + loss_beta) * -1.0 # mult by neg 1 because is a maximization
                                  
  return {'loss' : loss, 'avg_diff' : measure_diff.detach().norm(), 'bf_diff' :  bf_diff.detach().abs().max(), 'beta_check' : beta_check, 'w1' : w1.detach()}

"

# Stabilized-kernel version of cot_dual above (dev/sinkhorn_speedup_plan.md, forward pass).
# The kernels are built around a reference u0 and reused while u stays near u0, so each
# forward call is three matvecs instead of three log-sum-exps over C / eps.
# Each kernel is normalized along the direction it is summed over, so a row with a very
# negative u_i (an underflowed weight) still gets a finite cross_lse and self_lse, as in cot_dual.
dual_kernel_compiled <- local({
  compiled <- NULL
  function() {
    if (is.null(compiled)) {
      compiled <<- torch::jit_compile(
        "
def dual_sums_ok(s: Tensor, s_tiny: float) -> bool:
  # NaN fails as well
  return float(s.min()) > s_tiny and float(s.max()) < 1.0 / s_tiny

def dual_kernel_build(u0: Tensor, C_xy: Tensor, C_xx: Tensor, b_log: Tensor, eps: float, n: int):
  # Ks_ij = exp(u0_i + h0_j - C_ij / eps), columns sum to 1      (for g)
  score = u0.view(n, 1) - C_xy / eps
  h0 = -score.logsumexp(dim=0)
  Ks = score.add_(h0.view(1, -1)).exp_()
  # Kc_ij = exp(k0_i + g0_j - C_ij / eps), rows sum to 1         (for cross_lse)
  g0 = b_log + h0
  cross = C_xy.div(-eps).add_(g0.view(1, -1))
  k0 = -cross.logsumexp(dim=1)
  Kc = cross.add_(k0.view(n, 1)).exp_()
  # Kx_ij = exp(r0_i + u0_j - Cxx_ij / eps), rows sum to 1       (for self_lse)
  self_score = C_xx.div(-eps).add_(u0.view(1, n))
  r0 = -self_score.logsumexp(dim=1)
  Kx = self_score.add_(r0.view(n, 1)).exp_()
  return {'Ks': Ks, 'Kc': Kc, 'Kx': Kx, 'k0': k0, 'r0': r0}

def cot_dual_kernel(gamma: Tensor, u0: Tensor, Ks: Tensor, Kc: Tensor, Kx: Tensor,
                    k0: Tensor, r0: Tensor, s_tiny: float):
  u = gamma.detach() - gamma.detach().max()
  eu = (u - u0).exp()
  s = Ks.t().mv(eu)            # g = g0 - log s
  t = Kc.mv(s.reciprocal())    # cross_lse = log t - k0
  q = Kx.mv(eu)                # self_lse = log q - r0
  ok = dual_sums_ok(s, s_tiny) and dual_sums_ok(t, s_tiny) and dual_sums_ok(q, s_tiny)
  cross_lse = t.log() - k0
  self_lse = q.log() - r0
  # from here on, the same as cot_dual
  log_raw = u + self_lse
  log_z = log_raw.logsumexp(dim=0)
  log_w1 = u + cross_lse
  log_w2 = log_raw - log_z
  w1 = log_w1.exp()
  w2 = log_w2.exp()
  d = cross_lse - self_lse + log_z
  measure_diff = (w1 - w2).detach()
  loss = -(gamma - gamma.mean()).dot(measure_diff)
  return {'loss': loss, 'avg_diff': measure_diff.norm(),
          'bf_diff': torch.zeros(1, dtype=loss.dtype), 'w1': w1,
          'w2': w2, 'log_w1': log_w1, 'log_w2': log_w2, 'd': d,
          'ok': torch.tensor(ok)}
"
      )
    }
    compiled
  }
})

dual_joint_forward_code_tensorized <- "
def torch_log_weights(a: Tensor):
  a_log = a.detach().log() 
  return a_log

def center(x: Tensor) -> Tensor:
  return x - x.mean()
def calc_w1(
  u: Tensor,
  C_xy: Tensor,
  a_log: Tensor,
  b_log: Tensor,
  eps: float,
  n: int
) -> Tensor:
  # u = f / eps
  # score_ij = log a_i + f_i / eps - C_ij / eps
  score = u.view([n, 1]) + a_log.view([n, 1]) - C_xy / eps
  #score = u.view([n, 1]) - C_xy / eps
  # column normalization to target b
  v = b_log - score.logsumexp(0)

  # row marginal
  w1 = (score + v.view([1, -1])).logsumexp(1).exp()
  return w1

def calc_w1_frozen_base(
    u: Tensor,
    C_xy: Tensor,
    w_ref_log: Tensor,
    b_log: Tensor,
    eps: float,
    n: int
) -> Tensor:
    score = u.view([n, 1]) + w_ref_log.view([n, 1]) - C_xy / eps
    v = b_log - score.logsumexp(0)
    w1 = (score + v.view([1, -1])).logsumexp(1).exp()
    return w1

def calc_w2_tilde(
  u: Tensor,
  C_xx: Tensor,
  w_ref_log: Tensor,
  eps: float,
  n: int
) -> Tensor:
  # u = f / eps
  # reference self measure is w_ref, not original a
  #
  # log_sum_i = log sum_j w_ref_j exp(u_j - C_ij / eps)
  log_sum = (
      w_ref_log.view([1, n])
      + u.view([1, n])
      - C_xx / eps
  ).logsumexp(1)

  # log unnormalized:
  # log w_ref_i + u_i + log_sum_i
  log_w2 = w_ref_log + u + log_sum

  w2_tilde = log_w2.log_softmax(0).exp()
  return w2_tilde
 
def calc_w2(u: Tensor, C_xx: Tensor, a_log: Tensor, eps: float, n: int):
  # u = f / eps
  u_plus_a_log = u + a_log
  log_w2 = ( u_plus_a_log.view([n,1]) + u_plus_a_log  - C_xx / eps).logsumexp(1)
  w2 = log_w2.log_softmax(0).exp()
  return w2

def calc_w2_lazy_same_sweep(
  u: Tensor,
  C_xx: Tensor,
  w1: Tensor,
  eps: float,
  n: int,
  theta: float = 0.5
) -> Tensor:
  # Clamp only for log safety. w1 should be positive from calc_w1.
  w1_safe = w1.clamp_min(1e-30)
  w1_log = w1_safe.log()
  w2_tilde = calc_w2_tilde(u, C_xx, w1_log, eps, n)

  # Lazy self step
  w2 = (1.0 - theta) * w1 + theta * w2_tilde

  # Optional renormalization against roundoff
  w2 = w2 / w2.sum()
  return w2
  
def cot_dual(gamma: Tensor, C_xy: Tensor, C_xx: Tensor, a_log: Tensor, b_log: Tensor, eps: float, n: int):
  gamma_centered = gamma - gamma.mean()
  f_star = gamma_centered.detach()

  w1 = calc_w1(f_star, C_xy, a_log, b_log, eps, n)
  w2 = calc_w2_lazy_same_sweep(
      f_star,
      C_xx,
      w1,
      eps,
      n,
      theta=0.5
  )
  
  measure_diff = w1 - w2
  loss =  -1.0 * gamma_centered.dot(measure_diff) 
  # mult by -1 because is a maximization and are turning into minimization
  # print(-loss.item())
  return {'loss' : loss, 'avg_diff' : measure_diff.detach().norm(), 'bf_diff' : torch.zeros(1,dtype=loss.dtype),
          'w1' : w1.detach()}
  
def cot_bf_dual(gamma: Tensor, C_xy: Tensor, C_xx: Tensor, a_log: Tensor, b_log: Tensor, lambda: float, n: int, beta: Tensor, bf: Tensor, bt: Tensor, delta: float):
  gamma_centered = gamma - gamma.mean()
  f_star = gamma_centered.detach()
  w1 = calc_w1(f_star, C_xy, a_log, b_log, lambda, n)
  w2 = calc_w2_lazy_same_sweep(
      f_star,
      C_xx,
      w1,
      lambda,
      n,
      theta=0.5
  )
  
  measure_diff = w1 - w2
  loss_gamma = gamma_centered.dot(measure_diff) 
  
  bf_diff = bf.transpose(0,1).matmul(w1) - bt
  
  beta_check = bf_diff * beta.detach() - delta * beta.detach().abs()
  
  loss_beta = bf_diff.dot(beta) - beta.abs().sum() * delta
  
  loss = (loss_gamma + loss_beta) * -1.0 # mult by neg 1 because is a maximization
                                  
  return {'loss' : loss, 'avg_diff' : measure_diff.detach().norm(), 'bf_diff' :  bf_diff.detach().abs().max(), 'beta_check' : beta_check, 'w1' : w1.detach()}
  
"

# rkeops forward functions
dual_forwards_online <- list(
  calc_w1 = function(f, C_xy, a_log, b_log, lambda, n) {
    lambda <- as.numeric(lambda)
    f_lambda <- f
    g_lambda <- b_log -
      online_lse_rows(C_xy, C_xy$data$y, C_xy$data$x, f_lambda, 1 / lambda)
    a1_log <- online_lse_rows(
      C_xy,
      C_xy$data$x,
      C_xy$data$y,
      g_lambda,
      1 / lambda
    ) +
      f_lambda
    a1_log$log_softmax(1)$exp()$view(-1)
  },
  calc_w2 = function(f, C_xx, a_log, lambda, n) {
    lambda <- as.numeric(lambda)
    f_lambda <- f
    a2_log <- online_lse_rows(
      C_xx,
      C_xx$data$x,
      C_xx$data$y,
      f_lambda,
      1 / lambda
    ) +
      f_lambda
    a2_log$log_softmax(1)$exp()$view(-1)
  },
  cot_dual = function(gamma, C_xy, C_xx, a_log, b_log, lambda, n) {
    lambda <- as.numeric(lambda)
    u <- gamma$detach() - gamma$detach()$max()
    g <- b_log - online_lse_rows(C_xy, C_xy$data$y, C_xy$data$x, u, 1 / lambda)
    cross_lse <- online_lse_rows(C_xy, C_xy$data$x, C_xy$data$y, g, 1 / lambda)
    self_lse <- online_lse_rows(C_xx, C_xx$data$x, C_xx$data$y, u, 1 / lambda)
    log_raw <- u + self_lse
    log_z <- log_raw$logsumexp(1)
    log_w1 <- u + cross_lse
    log_w2 <- log_raw - log_z
    w1 <- log_w1$exp()
    w2 <- log_w2$exp()
    measure_diff <- w1 - w2
    loss <- -gamma$dot(measure_diff)
    list(
      loss = loss,
      avg_diff = measure_diff$norm(),
      bf_diff = torch::torch_zeros(1, dtype = loss$dtype, device = loss$device),
      w1 = w1,
      w2 = w2,
      log_w1 = log_w1,
      log_w2 = log_w2,
      d = cross_lse - self_lse + log_z
    )
  },
  cot_bf_dual = function(
    gamma,
    C_xy,
    C_xx,
    a_log,
    b_log,
    lambda,
    n,
    beta,
    bf,
    bt,
    delta
  ) {
    f_star <- gamma$detach() #+ a_log
    beta_d <- beta$detach()
    # f_star1 = f_star2 - bf$matmul(beta$detach())

    w1 <- dual_forwards_online$calc_w1(
      f_star,
      C_xy,
      a_log,
      b_log,
      lambda,
      n
    )$detach()$to(device = gamma$device)
    w2 <- dual_forwards_online$calc_w2(
      f_star,
      C_xx,
      a_log,
      lambda,
      n
    )$detach()$to(device = gamma$device)

    measure_diff <- w1 - w2
    loss_gamma <- gamma$dot(measure_diff) # mult by neg 1 because is a maximization

    bf_diff <- bf$transpose(1, 2)$matmul(w1) - bt

    beta_check <- bf_diff * beta_d - delta * beta_d$abs()

    loss_beta <- bf_diff$dot(beta) - delta * beta$abs()$sum()

    loss <- (loss_gamma + loss_beta) * -1.0

    return(list(
      loss = loss,
      avg_diff = measure_diff$abs()$mean(),
      bf_diff = bf_diff$abs()$max(),
      beta_check = beta_check,
      w1 = w1$detach()
    ))
  }
)


# optimizer without bf
cotDualOpt <- torch::nn_module(
  classname = "cotDualOpt",
  initialize = function(n, d = NULL, device = NULL, dtype = NULL) {
    self$device <- cuda_device_check(device)
    self$dtype <- cuda_dtype_check(dtype, self$device)

    self$n <- torch::jit_scalar(as.integer(n))
    self$gamma <- torch::nn_parameter(
      torch::torch_zeros(self$n, dtype = self$dtype, device = self$device),
      requires_grad = TRUE
    )
    # stabilized-kernel forward; switched on by the fixed-point trainer
    self$use_kernel <- FALSE
    self$kernel_cache <- new.env()
    private$set_forward(bf = FALSE)
  },
  forward = function(
    C_xy,
    C_xx,
    a_log,
    b_log,
    lambda,
    bf = NULL,
    bt = NULL,
    delta = NULL
  ) {
    if (isTRUE(self$use_kernel)) {
      out <- self$kernel_forward(C_xy, C_xx, b_log, lambda)
      # NULL means the kernel sums under- or overflowed: use the log-domain forward once
      if (!is.null(out)) {
        return(out)
      }
    }
    private$ts_forward(
      self$gamma,
      C_xy$data,
      C_xx$data,
      a_log,
      b_log,
      torch::jit_scalar(lambda),
      self$n
    )
  },
  kernel_forward = function(C_xy, C_xx, b_log, lambda) {
    k <- self$kernel_cache
    eps <- as.numeric(lambda)
    u <- self$gamma$detach() - self$gamma$detach()$max()
    # rebuild when the problem changed, after a fallback, or when u has moved far from u0
    stale <- is.null(k$u0) ||
      !identical(k$eps, eps) ||
      !identical(k$C_xy, C_xy$data) ||
      !identical(k$C_xx, C_xx$data) ||
      (u - k$u0)$abs()$max()$item() > k$T_abs
    if (stale) {
      # only T_abs and s_tiny are used here; n only enters the Sinkhorn floor
      prec <- sinkhorn_precision(self$dtype, 1L)
      built <- dual_kernel_compiled()$dual_kernel_build(
        u,
        C_xy$data,
        C_xx$data,
        b_log,
        torch::jit_scalar(eps),
        self$n
      )
      k$u0 <- u
      k$Ks <- built$Ks
      k$Kc <- built$Kc
      k$Kx <- built$Kx
      k$k0 <- built$k0
      k$r0 <- built$r0
      k$eps <- eps
      k$C_xy <- C_xy$data
      k$C_xx <- C_xx$data
      k$T_abs <- prec$T_abs
      k$s_tiny <- prec$s_tiny
    }
    out <- dual_kernel_compiled()$cot_dual_kernel(
      self$gamma,
      k$u0,
      k$Ks,
      k$Kc,
      k$Kx,
      k$k0,
      k$r0,
      torch::jit_scalar(k$s_tiny)
    )
    if (!as.logical(out$ok$item())) {
      k$u0 <- NULL
      return(NULL)
    }
    out$ok <- NULL
    out
  },
  backward = function(res) {
    res$loss$backward()
  },
  clone_param = function(requires_grad = FALSE) {
    if (isTRUE(requires_grad)) {
      return(self$parameters)
    } else {
      param <- self$parameters
      out_param <- vector("list", length(param))
      names(out_param) <- names(param)

      for (i in seq_along(param)) {
        out_param[[i]] <- param[[i]]$detach()$clone()
      }
      return(out_param)
    }
  },
  converged = function(
    res,
    avg_diff_old,
    loss_old,
    old_param,
    tol = 1e-5,
    lambda,
    delta
  ) {
    machine_tol <- .Machine$double.eps
    if (is.na(delta) || is.null(delta)) {
      delta <- 0
    }

    avg_diff <- res$avg_diff$item()
    loss <- res$loss$detach()$item()
    param <- self$parameters
    bf_diff <- res$bf_diff$item()

    rel_param_sq_sum <- abs_param_sq_sum <- NULL
    rel_param_sq_check <- abs_param_sq_check <- FALSE
    if (!is.null(old_param)) {
      rel_param_sq_sum <- torch::torch_zeros(1, dtype = torch::torch_double())
      abs_param_sq_sum <- torch::torch_zeros(1, dtype = torch::torch_double())
      for (i in seq_along(param)) {
        cur_param <- param[[i]]$detach()
        old_i <- old_param[[i]]
        rel_param_sq_sum$add_(
          ((cur_param - old_i) / (old_i$abs() + machine_tol))$norm()$square()
        )
        abs_param_sq_sum$add_((cur_param - old_i)$norm()$square())
      }
    }

    sq_tol <- tol * tol

    abs_avg_diff <- abs(avg_diff - avg_diff_old)
    abs_loss <- abs(loss - loss_old)

    abs_loss_check <- abs_loss < sq_tol
    abs_avg_diff_check <- abs_avg_diff < sq_tol

    abs_bf_diff <- (bf_diff - delta)
    rel_bf_diff <- abs_bf_diff / (delta + machine_tol)

    rel_avg_diff_check <- abs_avg_diff / (avg_diff + machine_tol) < tol
    rel_loss_check <- abs_loss / (abs(loss) + machine_tol) < tol
    if (!is.null(old_param)) {
      rel_param_sq_check <- rel_param_sq_sum$item() < tol
      abs_param_sq_check <- abs_param_sq_sum$item() < sq_tol
    }

    bf_check <- rel_bf_diff <= tol || abs_bf_diff <= min(sq_tol, delta / 1e4)
    residual_check <- avg_diff < sqrt(tol) ||
      rel_avg_diff_check ||
      abs_avg_diff_check
    stability_check <- rel_loss_check ||
      abs_loss_check ||
      rel_param_sq_check ||
      abs_param_sq_check

    return(bf_check && residual_check && stability_check)
  },
  calc_w1 = "torch_jit",
  calc_w2 = "torch_jit",
  dtype = "torch_dtype",
  device = "torch_dtype",
  private = list(
    ts_forward = "function",
    set_forward = function(bf = FALSE) {
      dual_forwards <- private$dual_forwards()
      private$ts_forward <- switch(
        bf + 1L,
        dual_forwards$cot_dual,
        dual_forwards$cot_bf_dual
      )
      self$calc_w1 <- dual_forwards$calc_w1
      self$calc_w2 <- dual_forwards$calc_w2
    },
    dual_forwards = function() {
      torch::jit_compile(dual_forward_code_tensorized)
    }
  )
)

cotDualOpt_online <- torch::nn_module(
  classname = "cotDualOpt_online",
  inherit = cotDualOpt,
  forward = function(C_xy, C_xx, a_log, b_log, lambda, bf, bt, delta) {
    private$ts_forward(
      self$gamma,
      C_xy,
      C_xx,
      a_log,
      b_log,
      torch::jit_scalar(lambda),
      self$n
    )
  },
  private = list(
    set_forward = function(...) {
      private$ts_forward <- dual_forwards_online$cot_dual
      self$calc_w1 <- dual_forwards_online$calc_w1
      self$calc_w2 <- dual_forwards_online$calc_w2
    }
  )
)

# optimizer with bf
cotDualBfOpt <- torch::nn_module(
  classname = "cotDualBfOpt",
  inherit = cotDualOpt,
  initialize = function(n, d, device = NULL, dtype = NULL) {
    self$device <- cuda_device_check(device)
    self$dtype <- cuda_dtype_check(dtype, self$device)

    self$n <- torch::jit_scalar(as.integer(n))
    self$d <- torch::jit_scalar(as.integer(d))
    self$gamma <- torch::nn_parameter(
      torch::torch_zeros(self$n, dtype = self$dtype, device = self$device),
      requires_grad = TRUE
    )
    self$beta <- torch::nn_parameter(
      torch::torch_zeros(self$d, dtype = self$dtype, device = self$device),
      requires_grad = TRUE
    )
    private$set_forward(bf = TRUE)
  },
  forward = function(C_xy, C_xx, a_log, b_log, lambda, bf, bt, delta) {
    torch::with_no_grad(self$gamma$sub_(bf$matmul(self$beta)))
    res <- private$ts_forward(
      self$gamma,
      C_xy$data,
      C_xx$data,
      a_log,
      b_log,
      torch::jit_scalar(lambda),
      self$n,
      self$beta,
      bf,
      bt,
      torch::jit_scalar(delta)
    )
    return(res)
  },
  backward = function(res) {
    res$loss$backward()
    torch::with_no_grad(self$beta$mul_(res$beta_check > 0))
  }
)

cotDualBfOpt_online <- torch::nn_module(
  classname = "cotDualBfOpt_online",
  inherit = cotDualBfOpt,
  forward = function(C_xy, C_xx, a_log, b_log, lambda, bf, bt, delta) {
    torch::with_no_grad(self$gamma$sub_(bf$matmul(self$beta)))
    res <- private$ts_forward(
      self$gamma,
      C_xy,
      C_xx,
      a_log,
      b_log,
      torch::jit_scalar(lambda),
      self$n,
      self$beta,
      bf,
      bt,
      torch::jit_scalar(delta)
    )
    return(res)
  },
  private = list(
    set_forward = function(...) {
      private$ts_forward <- dual_forwards_online$cot_bf_dual
      self$calc_w1 <- dual_forwards_online$calc_w1
      self$calc_w2 <- dual_forwards_online$calc_w2
    }
  )
)

cotDualJointOpt <- torch::nn_module(
  classname = "cotDualJointOpt",
  inherit = cotDualOpt,
  forward = function(
    C_xy,
    C_xx,
    a_log,
    b_log,
    lambda,
    bf = NULL,
    bt = NULL,
    delta = NULL,
    gamma_override = NULL
  ) {
    gamma <- if (is.null(gamma_override)) {
      self$gamma
    } else {
      gamma_override
    }

    private$ts_forward(
      gamma,
      C_xy$data,
      C_xx$data,
      a_log,
      b_log,
      torch::jit_scalar(lambda),
      self$n
    )
  },
  private = list(
    dual_forwards = function() {
      torch::jit_compile(dual_joint_forward_code_tensorized)
    }
  )
)

cotDualJointBfOpt <- torch::nn_module(
  classname = "cotDualJointBfOpt",
  inherit = cotDualBfOpt,
  forward = function(
    C_xy,
    C_xx,
    a_log,
    b_log,
    lambda,
    bf,
    bt,
    delta,
    gamma_override = NULL
  ) {
    gamma <- if (is.null(gamma_override)) {
      self$gamma
    } else {
      gamma_override
    }
    beta <- self$beta
    gamma_eff <- gamma - bf$matmul(beta)

    private$ts_forward(
      gamma_eff,
      C_xy$data,
      C_xx$data,
      a_log,
      b_log,
      torch::jit_scalar(lambda),
      self$n,
      beta,
      bf,
      bt,
      torch::jit_scalar(delta)
    )
  },
  private = list(
    dual_forwards = function() {
      torch::jit_compile(dual_joint_forward_code_tensorized)
    }
  )
)

# main object to do training, inherit from OTproblem and makes changes where needed
cotDualLegacyTrain <- R6::R6Class(
  classname = "cotDualLegacyTrain",
  public = {
    list(
      ot = "OT",
      setup_arguments = function(
        epsilon = NULL,
        delta = NULL,
        grid.length = 7L,
        cost.function = NULL,
        p = 2,
        cost.online = "auto",
        debias = TRUE,
        diameter = NULL,
        ot_niter = 1000L,
        ot_tol = 1e-5,
        polish = c("none", "auto"),
        lambda.selection.data = NULL,
        lambda.selector.control = list()
      ) {
        super$setup_arguments(
          epsilon,
          delta,
          grid.length,
          cost.function,
          p,
          cost.online,
          debias,
          diameter,
          ot_niter,
          ot_tol,
          polish = polish,
          lambda.selection.data = lambda.selection.data,
          lambda.selector.control = lambda.selector.control
        )

        m_add <- ls(private$measures)
        p_add <- ls(private$problems)
        adapt_m <- private$problems[[p_add[[1]]]][1]
        targ_m <- private$problems[[p_add[[1]]]][2]

        self$ot <- private$ot_objects[[p_add[1]]]

        private$C_xy <- self$ot$C_xy
        private$C_xx <- self$ot$C_xx
        # private$a_log <- log_weights(self$ot$a$detach())
        # private$b_log <- log_weights(self$ot$b$detach())
        # makes sure the non- changing weights are used...
        stopifnot(
          "Wrong measure is being fed for adapatation. Report this bug please!" = private$measures[[
            adapt_m
          ]]$requires_grad
        )
        private$a_log <- log_weights(private$measures[[
          adapt_m
        ]]$init_weights$detach())
        private$b_log <- log_weights(private$measures[[
          targ_m
        ]]$init_weights$detach())

        runbf <- length(private$target_objects) >= 1
        if (runbf) {
          t_add <- ls(private$target_objects)
          targ <- private$target_objects[[t_add[1]]]

          private$bf <- targ$bf
          private$bt <- targ$bt
        } else {
          private$bf <- private$bt <- NULL
        }

        tensorized <- self$ot$tensorized
        nn_fun <- switch(
          tensorized * 2 + runbf + 1L,
          cotDualOpt_online,
          cotDualBfOpt_online,
          cotDualOpt,
          cotDualBfOpt
        )
        private$nn_holder <- nn_fun$new(
          n = self$ot$n,
          d = length(private$bt),
          device = private$measures[[m_add[1L]]]$device,
          dtype = private$measures[[m_add[1L]]]$dtype
        )
        private$parameters <- private$nn_holder$parameters

        lambda_raw <- private$hyper_input_list$epsilon
        lambda_fit <- lambda_raw
        lambda_fit[is.infinite(lambda_fit)] <- self$ot$diameter * 1e5
        lambda_fit[lambda_raw == 0] <- self$ot$diameter / 1e9

        # runs faster and more accurately when reversed (small -> large)
        lambda_order <- order(lambda_fit, decreasing = FALSE)
        private$hyper_list$epsilon <- lambda_fit[lambda_order]
        private$rbf_input_order <- private$rbf_input_order[lambda_order]
        private$hyper_input_list$epsilon <- lambda_raw[lambda_order]

        # start from the first lambda that needs Sinkhorn; lambda = 0 may be NNM
        first <- which(private$hyper_input_list$epsilon != 0)[1L]
        if (is.na(first)) {
          first <- 1L
        }
        private$lambda <- private$hyper_list$epsilon[first]

        # private$niter <- private$ot_niter
        # private$tol <- private$ot_tol
        private$prev_lambda <- private$lambda
        if (is.finite(private$lambda) && private$lambda > 0) {
          self$ot$sinkhorn_opt(
            niter = max(20L, as.integer(min(ot_niter, 100L))),
            tol = max(as.numeric(ot_tol), 1e-5)
          )
          pot <- self$ot$potentials
          f_xy <- pot$f_xy
          f_xx <- pot$f_xx
          if (!is.null(f_xy) && !is.null(f_xx)) {
            gamma_init <- (f_xy + f_xx) / (2 * private$lambda)
          } else if (!is.null(f_xy)) {
            gamma_init <- f_xy / private$lambda
          } else {
            gamma_init <- NULL
          }
          if (!is.null(gamma_init)) {
            gamma_init <- gamma_init$to(
              device = private$nn_holder$gamma$device,
              dtype = private$nn_holder$gamma$dtype
            )
            gamma_init <- gamma_init - gamma_init$mean()
            gamma_init <- torch::torch_zeros_like(gamma_init)
            torch::with_no_grad(private$nn_holder$gamma$copy_(gamma_init))
          }
        }
        return(invisible(self))
      },
      solve = function(
        niter = 1000L,
        tol = 1e-5,
        optimizer = c("torch", "frank-wolfe"),
        torch_optim = torch::optim_lbfgs,
        torch_scheduler = torch::lr_reduce_on_plateau,
        torch_args = NULL,
        osqp_args = NULL,
        quick.balance.function = TRUE
      ) {
        super$solve(
          niter = niter,
          tol = tol,
          optimizer = optimizer,
          torch_optim = torch_optim,
          torch_scheduler = torch_scheduler,
          torch_args = torch_args,
          osqp_args = osqp_args,
          quick.balance.function = quick.balance.function
        )
      }
    )
  },
  active = {
    list(
      weights = function(value) {
        # browser()
        f1 <- private$nn_holder$gamma$detach()$clone() #+ private$a_log
        f1 <- f1 - f1$mean()
        # f2 <- private$nn_holder$gamma$detach()
        if (!is.null(private$bf)) {
          f1$sub_(private$bf$matmul(private$nn_holder$beta$detach()))
        }
        if (inherits(private$C_xy, "costTensor")) {
          C_xy <- private$C_xy$data
          C_xx <- private$C_xx$data
        } else {
          C_xy <- private$C_xy
          C_xx <- private$C_xx
        }
        w1 <- private$nn_holder$calc_w1(
          f1,
          C_xy,
          private$a_log,
          private$b_log,
          torch::jit_scalar(private$lambda),
          torch::jit_scalar(private$nn_holder$n)
        )
        w2 <- private$nn_holder$calc_w2(
          f1,
          C_xx,
          log_weights(w1),
          torch::jit_scalar(private$lambda),
          torch::jit_scalar(private$nn_holder$n)
        )
        w <- (w1 + w2) * 0.5
        # return(list(a = a, a1 = a1, a2 = a2))
        return(w)
      }
    )
  },
  private = {
    list(
      set_epsilon = function(l) {
        stopifnot(l >= 0.0)
        stopifnot(l <= Inf)
        if (l == 0.0) {
          l <- self$ot$diameter / 1e9
        }
        super$set_epsilon(l)
        if (is.infinite(l)) {
          l <- self$ot$diameter * 1e4
        }

        private$lambda <- torch::jit_scalar(l)
      },
      set_delta = function(d) {
        stopifnot(d >= 0.0 || is.na(d))
        private$delta <- if (!is.na(d)) {
          torch::jit_scalar(d)
        } else if (length(private$target_objects) >= 1L) {
          private$target_objects[[ls(private$target_objects)]]$delta
        } else {
          NA_real_
        }
      },
      set_hyperparameters = function(value) {
        if (is.list(value)) {
          if (!all(names(value) %in% c("epsilon", "delta"))) {
            stop(
              "If hyperparameters are provided as a list, must be with names in c('epsilon', 'delta')"
            )
          }
          epsilon <- value$epsilon
          delta <- value$delta
        } else {
          if (any(!is.null(names(value)))) {
            if (!all(names(value) %in% c("epsilon", "delta"))) {
              stop(
                "If hyperparameters are provided as a named vector, must be with names in c('epsilon', 'delta')"
              )
            }
            epsilon <- value["epsilon"]
            delta <- value["delta"]
            names(epsilon) <- NULL
            names(delta) <- NULL
          } else {
            epsilon <- value[1]
            delta <- NA_real_
            if (length(value) > 1) {
              warning(
                "For unnamed vectors, only the first number is used to set epsilon. Other values are ignored."
              )
            }
          }
        }
        private$set_epsilon(epsilon)
        private$set_delta(delta)
      },
      dual_eval_obj = function(w, sinkhorn_niter = 20L, sinkhorn_tol = 1e-3) {
        problem_name <- ls(private$problems)[[1L]]
        adapt_add <- private$problems[[problem_name]][[1L]]

        private$measures[[adapt_add]]$weights <- w$detach()
        self$ot$a <- w$detach()

        if (is.finite(self$ot$epsilon)) {
          self$ot$sinkhorn_opt(
            niter = as.integer(sinkhorn_niter),
            tol = as.numeric(sinkhorn_tol)
          )
        }

        oop_loss_select(self$ot)$detach()$item()
      },
      dual_line_search = function(
        w_current,
        w_prop,
        max_line_search = 10L,
        weight_floor = sqrt(.Machine$double.eps),
        sinkhorn_niter = 20L,
        sinkhorn_tol = 1e-3
      ) {
        alpha <- 1.0
        accepted <- FALSE
        w_best <- w_current$detach()$clone()
        obj_old <- private$dual_eval_obj(
          w_best,
          sinkhorn_niter = sinkhorn_niter,
          sinkhorn_tol = sinkhorn_tol
        )

        for (ls_i in seq_len(max_line_search)) {
          w_try <- (1 - alpha) * w_current + alpha * w_prop
          w_try <- w_try$clamp_min(weight_floor)
          w_try <- w_try / w_try$sum()

          obj_try <- private$dual_eval_obj(
            w_try,
            sinkhorn_niter = sinkhorn_niter,
            sinkhorn_tol = sinkhorn_tol
          )

          if (is.finite(obj_try) && obj_try <= obj_old) {
            w_best <- w_try$detach()$clone()
            obj_old <- obj_try
            accepted <- TRUE
            break
          }

          alpha <- alpha / 2
        }

        private$dual_eval_obj(
          w_best,
          sinkhorn_niter = sinkhorn_niter,
          sinkhorn_tol = sinkhorn_tol
        )

        list(
          accepted = accepted,
          alpha = alpha,
          obj = obj_old,
          weights = w_best
        )
      },
      optimization_loop = function(niter, tol) {
        #reset torch optimizer if present
        private$torch_optim_reset()

        # reset the parameters to 0, speeds up estimation for lower lambdas
        # torch::with_no_grad(private$nn_holder$gamma$mul_(private$lambda/private$prev_lambda))
        # torch::with_no_grad(private$nn_holder$gamma$copy_(0.0))
        if (!is.null(private$nn_holder$beta)) {
          torch::with_no_grad(private$nn_holder$beta$copy_(0.0))
        }

        avg_diff_old <- loss_old <- 10.0
        old_param <- NULL
        converged_flag <- FALSE
        w_old <- NULL
        # outer_eta <- 2
        # outer_beta <- 0.48
        # v_log <- NULL
        for (o in 1:niter) {
          private$opt$zero_grad()

          res <- private$nn_holder$forward(
            private$C_xy,
            private$C_xx,
            private$a_log,
            private$b_log,
            private$lambda,
            private$bf,
            private$bt,
            private$delta
          )
          f1 <- private$nn_holder$gamma$detach()$clone()
          f1 <- f1 - f1$mean()
          if (!is.null(private$bf) && !is.null(private$nn_holder$beta)) {
            f1$sub_(private$bf$matmul(private$nn_holder$beta$detach()))
          }
          if (inherits(private$C_xx, "costTensor")) {
            C_xx <- private$C_xx$data
          } else {
            C_xx <- private$C_xx
          }
          w1_now <- res$w1$detach()
          w2_now <- private$nn_holder$calc_w2(
            f1,
            C_xx,
            log_weights(w1_now),
            torch::jit_scalar(private$lambda),
            torch::jit_scalar(private$nn_holder$n)
          )$detach()
          w_now <- ((w1_now + w2_now) * 0.5)$detach()
          fp_resid <- if (is.null(w_old)) {
            NA_real_
          } else {
            (w_now - w_old)$abs()$max()$item()
          }
          # cat(
          #   "outer=",
          #   o,
          #   " avg_diff=",
          #   signif(res$avg_diff$item(), 4),
          #   " loss=",
          #   signif(res$loss$detach()$item(), 4),
          #   " weight_diff=",
          #   if (is.na(fp_resid)) "NA" else signif(fp_resid, 4),
          #   " w1_min=",
          #   signif(w1_now$min()$item(), 4),
          #   " w1_max=",
          #   signif(w1_now$max()$item(), 4),
          #   " w2_min=",
          #   signif(w2_now$min()$item(), 4),
          #   " w2_max=",
          #   signif(w2_now$max()$item(), 4),
          #   " min_w=",
          #   signif(w_now$min()$item(), 4),
          #   " max_w=",
          #   signif(w_now$max()$item(), 4),
          #   "\n"
          # )
          w_old <- w_now$clone()
          if (
            (o > 2L) &&
              private$nn_holder$converged(
                res,
                avg_diff_old,
                loss_old,
                old_param,
                tol,
                private$lambda,
                private$delta
              )
          ) {
            converged_flag <- TRUE
            break
          } else {
            avg_diff_old <- res$avg_diff$item()
            loss_old <- res$loss$detach()$item()
          }

          old_param <- private$nn_holder$clone_param()
          private$nn_holder$backward(res)
          private$opt$step()
          check <- private$lr_reduce(avg_diff_old)
          # private$sched$step()

          # w_current <- private$a_log$exp()
          # w_prop <- res$w1$detach()
          # a_log_current <- private$a_log$detach()
          # a_log_prop <- log_weights(w_prop)
          # d_log <- a_log_prop - a_log_current
          # if (is.null(v_log)) {
          #   v_log <- torch::torch_zeros_like(d_log)
          # }
          # v_log <- outer_beta * v_log + d_log
          # a_log_new <- a_log_current + outer_eta * v_log
          # w_new <- a_log_new$log_softmax(1)$exp()
          # private$a_log <- log_weights(w_new)
          # fp_resid <- (w_new - w_current)$abs()$max()$item()
          #
          # if (fp_resid < tol) {
          #   converged_flag <- TRUE
          #   break
          # }
        }
        private$prev_lambda <- private$lambda
        return(list(
          loss = res$loss$detach()$item(),
          iter = o,
          converged = converged_flag
        ))
      }, # overwrite super function
      parameters_get_set = function(value, clone = FALSE) {
        ifthenfun <- function(v) {
          if (is.list(private$parameters[[v]])) {
            private$parameters[[v]]$params
          } else {
            private$parameters[[v]]
          }
        }

        # return a clone of the weights
        if (missing(value)) {
          out <- rlang::env()
          class(out) <- c("weightEnv", class(out))

          param_addresses <- ls(private$measures)
          for (v in param_addresses) {
            # out[[v]] <- if (isTRUE(clone)) {
            #   ifthenfun(v)$detach()$clone()
            # } else {
            #   ifthenfun(v)
            # }
            if (private$measures[[v]]$adapt == "weights") {
              out[[v]] <- self$weights
            }
          }
          return(out)
        }

        # set weights
        param_addresses <- ls(private$measures)

        if (!rlang::is_environment(value)) {
          stopifnot("value must be a list or environment" = is.list(value))
          names(value) <- value_addresses <- 1:length(value)
        } else {
          value_addresses <- ls(value)
        }

        if (length(value_addresses) == 1) {
          v <- NULL
          u <- NULL
          torch::with_no_grad(
            for (i in seq_along(param_addresses)) {
              v <- param_addresses[[i]]
              u <- value_addresses[[1L]]
              if (private$measures[[v]]$adapt == "weights") {
                private$measures[[v]]$weights <- value[[u]]
              }
            }
          )
        } else {
          stop("Input must have same number of groups as do the parameters.")
        }
      }, #overwrite super
      torch_optim_setup = function(torch_optim, torch_scheduler, torch_args) {
        names_args <- names(torch_args)
        optim_args_names <- names(formals(torch_optim))
        opt_args <- torch_args[match(
          optim_args_names,
          names_args,
          nomatch = 0L
        )]
        param <- private$parameters
        gamma_lr <- if (!is.null(opt_args$lr)) {
          opt_args$lr
        } else {
          1e-2 #private$lambda/100
        }
        beta_lr <- min(private$delta, gamma_lr)
        param$gamma <- if (!is.list(param$gamma)) {
          list(params = param$gamma, lr = gamma_lr)
        } else {
          list(params = param$gamma$params, lr = gamma_lr)
        }
        if (!is.null(param$beta)) {
          param$beta <- if (!is.list(param$beta)) {
            list(
              params = param$beta,
              lr = beta_lr
            )
          } else {
            list(
              params = param$beta$params,
              lr = beta_lr
            )
          }
        }
        private$parameters <- param
        opt_args$lr <- NULL
        opt_call <- rlang::call2(
          torch_optim,
          params = private$parameters,
          !!!opt_args
        )
        private$opt <- eval(opt_call)

        torch_lbfgs_check(private$opt)
        if (inherits(private$opt, "optim_lbfgs")) {
          warning(
            "Torch's LBFGS optimizer does not work well on the dual problem. Please use another optimizer."
          )
        }

        if (!is.null(torch_scheduler)) {
          scheduler_args_names <- names(formals(torch_scheduler))
          sched_args <- torch_args[match(
            scheduler_args_names,
            names_args,
            nomatch = 0L
          )]
          if (
            inherits(torch_scheduler, "lr_reduce_on_plateau") &&
              is.null(sched_args$patience) &&
              inherits(private$opt, "optim_lbfgs")
          ) {
            sched_args$patience <- 1L
          }
          if (
            inherits(torch_scheduler, "lr_reduce_on_plateau") &&
              is.null(sched_args$min_lr) &&
              inherits(private$opt, "optim_lbfgs")
          ) {
            sched_args$min_lr <- private$opt$defaults$lr * 1e-3
          }
          if (
            inherits(torch_scheduler, "lr_multiplicative") &&
              is.null(sched_args$lr_lambda)
          ) {
            sched_args$lr_lambda <- function(epoch) {
              0.99
            }
          }
          scheduler_call <- rlang::call2(
            torch_scheduler,
            optimizer = private$opt,
            !!!sched_args
          )
          opt_sched <- eval(scheduler_call)
        } else {
          opt_sched <- scheduler_call <- NULL
        }

        private$opt_calls <- list(opt = opt_call, sched = scheduler_call)

        private$sched <- opt_sched

        # return(list(opt = opt, opt_call = opt_call,
        #             sched = opt_sched, sched_call = scheduler_call))
      },
      torch_optim_reset = function(lr = NULL) {
        # browser()
        if (!is.null(private$opt)) {
          default_lr <- private$opt$defaults$lr
          opt_call <- private$opt_calls$opt

          if (!is.null(lr)) {
            private$parameters$gamma$lr <- lr
            # } else if(is.null(opt_call$lr)) {
            #   private$parameters$gamma$lr <- private$lambda/100
          } else if (!is.null(opt_call$lr)) {
            private$parameters$gamma$lr <- opt_call$lr
          } else {
            private$parameters$gamma$lr <- default_lr
          }

          if (is.null(lr)) {
            lr <- default_lr
          }

          if (!is.null(private$parameters$beta)) {
            if (!is.na(private$delta)) {
              lr_new <- min(private$delta, lr)
            } else {
              lr_new <- lr
            }
            private$parameters$beta$lr <- lr_new
          }

          if (is.null(lr)) {
            private$opt <- eval(rlang::call_modify(
              opt_call,
              params = private$parameters
            ))
          } else {
            # browser()
            # def <- rlang::call_match(opt_call[[1]], opt_call, defaults = TRUE)
            private$opt <- eval(rlang::call_modify(
              opt_call,
              params = private$parameters,
              lr = lr
            ))
          }
        }

        if (!is.null(private$sched)) {
          private$sched <- eval(rlang::call_modify(
            private$opt_calls$sched,
            optimizer = private$opt
          ))
        }
      },
      ot_update = function(...) {
        NULL
      },
      lambda = "numeric",
      delta = "numeric",
      # tol = "numeric",
      nn_holder = "dualCotOpt",
      # niter = "integer",
      optim = "optim",
      prev_lambda = "numeric",
      sched = "scheduler",
      C_xy = "torch_tensor",
      C_xx = "torch_tensor",
      a_log = "torch_tensor",
      b_log = "torch_tensor",
      bf = "torch_tensor",
      bt = "torch_tensor"
    )
  },
  inherit = OTProblem_
)

cotDualTrain <- R6::R6Class(
  classname = "cotDualTrain",
  public = {
    list(
      setup_arguments = function(
        epsilon = NULL,
        delta = NULL,
        grid.length = 7L,
        cost.function = NULL,
        p = 2,
        cost.online = "auto",
        debias = TRUE,
        diameter = NULL,
        ot_niter = 1000L,
        ot_tol = 1e-5,
        polish = c("none", "auto"),
        lambda.selection.data = NULL,
        lambda.selector.control = list()
      ) {
        super$setup_arguments(
          epsilon,
          delta,
          grid.length,
          cost.function,
          p,
          cost.online,
          debias,
          diameter,
          ot_niter,
          ot_tol,
          polish = polish,
          lambda.selection.data = lambda.selection.data,
          lambda.selector.control = lambda.selector.control
        )

        m_add <- ls(private$measures)
        runbf <- length(private$target_objects) >= 1
        tensorized <- self$ot$tensorized
        nn_fun <- switch(
          tensorized * 2 + runbf + 1L,
          cotDualOpt_online,
          cotDualBfOpt_online,
          cotDualJointOpt,
          cotDualJointBfOpt
        )
        private$nn_holder <- nn_fun$new(
          n = self$ot$n,
          d = length(private$bt),
          device = private$measures[[m_add[1L]]]$device,
          dtype = private$measures[[m_add[1L]]]$dtype
        )
        private$parameters <- private$nn_holder$parameters
        private$a_log_param <- torch::nn_parameter(
          torch::torch_zeros_like(private$a_log),
          requires_grad = TRUE
        )
        invisible(self)
      },
      solve = function(
        niter = 1000L,
        tol = 1e-5,
        optimizer = c("torch", "frank-wolfe"),
        torch_optim = torch::optim_lbfgs,
        torch_scheduler = torch::lr_reduce_on_plateau,
        torch_args = NULL,
        osqp_args = NULL,
        quick.balance.function = TRUE,
        joint_optimize_weights = TRUE,
        n_potential_steps = 1L,
        n_weight_steps = 1L,
        a_log_lr_mult = 0.1,
        a_log_momentum = 0.5,
        weight_update_method = c("torch", "fixed_point"),
        fixed_point_eta = 2,
        fixed_point_beta = 0.5,
        fixed_point_weight_floor = 1e-6,
        fixed_point_objective_check_every = 0L,
        fixed_point_objective_bad_limit = 1L,
        fixed_point_objective_eta_decay = 0.7,
        fixed_point_eta_anneal_every = 0L,
        fixed_point_eta_anneal_factor = 0.9,
        fixed_point_eta_min = 1,
        fixed_point_eta_anneal_tol = NA_real_,
        debug_joint = FALSE
      ) {
        private$weight_update_method <- match.arg(weight_update_method)
        private$joint_optimize_weights <- isTRUE(joint_optimize_weights)
        private$n_potential_steps <- as.integer(n_potential_steps)
        private$n_weight_steps <- as.integer(n_weight_steps)
        private$a_log_lr_mult <- as.numeric(a_log_lr_mult)
        private$a_log_momentum <- as.numeric(a_log_momentum)
        private$fixed_point_eta <- as.numeric(fixed_point_eta)
        private$fixed_point_beta <- as.numeric(fixed_point_beta)
        private$fixed_point_weight_floor <- as.numeric(fixed_point_weight_floor)
        private$fixed_point_objective_check_every <-
          as.integer(fixed_point_objective_check_every)
        private$fixed_point_objective_bad_limit <-
          as.integer(fixed_point_objective_bad_limit)
        private$fixed_point_objective_eta_decay <-
          as.numeric(fixed_point_objective_eta_decay)
        private$fixed_point_eta_anneal_every <-
          as.integer(fixed_point_eta_anneal_every)
        private$fixed_point_eta_anneal_factor <-
          as.numeric(fixed_point_eta_anneal_factor)
        private$fixed_point_eta_min <- as.numeric(fixed_point_eta_min)
        private$fixed_point_eta_anneal_tol <-
          as.numeric(fixed_point_eta_anneal_tol)
        private$debug_joint <- isTRUE(debug_joint)

        stopifnot(
          "joint_optimize_weights requires optimizer = 'torch'" = identical(
            match.arg(optimizer),
            "torch"
          ),
          "`n_potential_steps` must be >= 1" = private$n_potential_steps >= 1L,
          "`n_weight_steps` must be >= 1" = private$n_weight_steps >= 1L,
          "`a_log_lr_mult` must be > 0" = private$a_log_lr_mult > 0,
          "`a_log_momentum` must be >= 0" = private$a_log_momentum >= 0,
          "`fixed_point_eta` must be > 0" = private$fixed_point_eta > 0,
          "`fixed_point_beta` must be >= 0" = private$fixed_point_beta >= 0,
          "`fixed_point_weight_floor` must be >= 0" = private$fixed_point_weight_floor >=
            0,
          "`fixed_point_weight_floor` must allow positive remaining mass" = private$fixed_point_weight_floor *
            private$nn_holder$n <
            1,
          "`fixed_point_objective_check_every` must be >= 0" = private$fixed_point_objective_check_every >=
            0L,
          "`fixed_point_objective_bad_limit` must be >= 1" = private$fixed_point_objective_bad_limit >=
            1L,
          "`fixed_point_objective_eta_decay` must be in (0, 1)" = private$fixed_point_objective_eta_decay >
            0 &&
            private$fixed_point_objective_eta_decay < 1,
          "`fixed_point_eta_anneal_every` must be >= 0" = private$fixed_point_eta_anneal_every >=
            0L,
          "`fixed_point_eta_anneal_factor` must be in (0, 1)" = private$fixed_point_eta_anneal_factor >
            0 &&
            private$fixed_point_eta_anneal_factor < 1,
          "`fixed_point_eta_min` must be > 0" = private$fixed_point_eta_min > 0,
          "`fixed_point_eta_anneal_tol` must be NA or > 0" = is.na(
            private$fixed_point_eta_anneal_tol
          ) ||
            private$fixed_point_eta_anneal_tol > 0
        )

        super$solve(
          niter = niter,
          tol = tol,
          optimizer = optimizer,
          torch_optim = torch_optim,
          torch_scheduler = torch_scheduler,
          torch_args = torch_args,
          osqp_args = osqp_args,
          quick.balance.function = quick.balance.function
        )
      }
    )
  },
  active = {
    list(
      weights = function(value) {
        a_log <- private$current_a_log(track_grad = FALSE)
        f1 <- private$nn_holder$gamma$detach()$clone()
        f1 <- f1 - f1$mean()
        if (!is.null(private$bf)) {
          f1$sub_(private$bf$matmul(private$nn_holder$beta$detach()))
        }
        if (inherits(private$C_xy, "costTensor")) {
          C_xy <- private$C_xy$data
          C_xx <- private$C_xx$data
        } else {
          C_xy <- private$C_xy
          C_xx <- private$C_xx
        }
        w1 <- private$nn_holder$calc_w1(
          f1,
          C_xy,
          a_log,
          private$b_log,
          torch::jit_scalar(private$lambda),
          torch::jit_scalar(private$nn_holder$n)
        )
        w2 <- private$nn_holder$calc_w2(
          f1,
          C_xx,
          log_weights(w1),
          torch::jit_scalar(private$lambda),
          torch::jit_scalar(private$nn_holder$n)
        )
        (w1 + w2) * 0.5
      }
    )
  },
  private = {
    list(
      current_a_log = function(track_grad = TRUE) {
        a_log <- if (isTRUE(track_grad)) {
          private$a_log_param$log_softmax(1)
        } else {
          private$a_log_param$detach()$log_softmax(1)
        }
        private$a_log <- a_log
        a_log
      },
      current_weights_joint = function(track_grad = TRUE) {
        private$current_a_log(track_grad = track_grad)$exp()
      },
      sync_joint_measure_weights = function() {
        problem_name <- ls(private$problems)[[1L]]
        adapt_add <- private$problems[[problem_name]][[1L]]
        w <- private$current_weights_joint(track_grad = FALSE)$detach()

        private$measures[[adapt_add]]$weights <- w
        self$ot$a <- w
        invisible(w)
      },
      set_joint_grad_mode = function(
        gamma = TRUE,
        beta = TRUE,
        a_log = TRUE
      ) {
        private$nn_holder$gamma$requires_grad <- gamma
        if (!is.null(private$nn_holder$beta)) {
          private$nn_holder$beta$requires_grad <- beta
        }
        private$a_log_param$requires_grad <- a_log
      },
      joint_weight_residual = function() {
        a_log_target <- private$current_a_log(track_grad = FALSE)
        target_res <- private$nn_holder$forward(
          private$C_xy,
          private$C_xx,
          a_log_target,
          private$b_log,
          private$lambda,
          private$bf,
          private$bt,
          private$delta,
          gamma_override = private$nn_holder$gamma$detach()
        )
        w_prop <- target_res$w1$detach()
        a_log_current <- private$a_log_param$detach()$log_softmax(1)
        d_log <- a_log_current - log_weights(w_prop)
        list(
          loss = target_res$loss$detach(),
          d_log = d_log$detach(),
          avg_diff = d_log$norm(),
          bf_diff = target_res$bf_diff,
          w1 = w_prop
        )
      },
      fixed_point_objective_checkpoint = function() {
        torch::with_no_grad({
          private$sync_joint_measure_weights()
          if (is.finite(self$ot$epsilon)) {
            self$ot$sinkhorn_opt(
              niter = private$ot_niter,
              tol = private$ot_tol
            )
          }
          oop_loss_select(self$ot)$detach()$item()
        })
      },
      optimization_loop = function(niter, tol) {
        private$torch_optim_reset()

        if (!is.null(private$nn_holder$beta)) {
          torch::with_no_grad(private$nn_holder$beta$copy_(0.0))
        }

        converged_flag <- FALSE
        res <- NULL
        w_old <- private$current_weights_joint(track_grad = FALSE)$detach()
        v_log <- NULL
        use_plateau <- tol <= 1e-6
        plateau_window <- 40L
        plateau_stride <- 10L
        plateau_activate_tol <- 20 * tol
        plateau_active <- FALSE
        fp_resid_history <- if (use_plateau) rep(NA_real_, niter) else NULL
        objective_check_every <- private$fixed_point_objective_check_every
        objective_check_active <- identical(
          private$weight_update_method,
          "fixed_point"
        ) &&
          objective_check_every > 0L
        objective_prev <- Inf
        objective_bad_count <- 0L
        objective_check_count <- 0L
        eta_anneal_every <- private$fixed_point_eta_anneal_every
        eta_anneal_tol <- if (is.na(private$fixed_point_eta_anneal_tol)) {
          sqrt(tol)
        } else {
          private$fixed_point_eta_anneal_tol
        }
        eta_anneal_active <- identical(
          private$weight_update_method,
          "fixed_point"
        ) &&
          eta_anneal_every > 0L

        for (o in seq_len(niter)) {
          a_log_detached <- private$current_a_log(track_grad = FALSE)
          for (i in seq_len(private$n_potential_steps)) {
            private$set_joint_grad_mode(
              gamma = TRUE,
              beta = TRUE,
              a_log = FALSE
            )
            private$opt$zero_grad()
            res <- private$nn_holder$forward(
              private$C_xy,
              private$C_xx,
              a_log_detached,
              private$b_log,
              private$lambda,
              private$bf,
              private$bt,
              private$delta
            )
            if (isTRUE(private$debug_joint)) {
              cat(
                "outer=",
                o,
                " phase=potential",
                " step=",
                i,
                " avg_diff=",
                signif(res$avg_diff$item(), 4),
                " loss=",
                signif(res$loss$detach()$item(), 4),
                "\n"
              )
            }
            private$nn_holder$backward(res)
            private$opt$step()
          }

          if (identical(private$weight_update_method, "torch")) {
            for (j in seq_len(private$n_weight_steps)) {
              private$set_joint_grad_mode(
                gamma = FALSE,
                beta = FALSE,
                a_log = TRUE
              )
              private$opt_weight$zero_grad()
              res <- private$joint_weight_residual()
              if (isTRUE(private$debug_joint)) {
                cat(
                  "outer=",
                  o,
                  " phase=weights_resid",
                  " step=",
                  j,
                  " avg_diff=",
                  signif(res$avg_diff$item(), 4),
                  "\n"
                )
              }
              private$a_log_param$grad <- res$d_log$clone()
              private$opt_weight$step()
              torch::with_no_grad(
                private$a_log_param$copy_(private$a_log_param$log_softmax(1))
              )
            }
          } else {
            private$set_joint_grad_mode(
              gamma = FALSE,
              beta = FALSE,
              a_log = FALSE
            )
            a_log_current <- a_log_detached$detach()
            w_prop <- res$w1$detach()
            a_log_prop <- log_weights(w_prop)
            d_log <- a_log_prop - a_log_current
            if (is.null(v_log)) {
              v_log <- torch::torch_zeros_like(d_log)
            }
            v_log <- private$fixed_point_beta * v_log + d_log
            eta <- private$fixed_point_eta
            a_log_new <- (a_log_current + eta * v_log)$log_softmax(1)
            if (private$fixed_point_weight_floor > 0) {
              w_floor <- a_log_new$exp()$clamp_min(
                private$fixed_point_weight_floor
              )
              w_floor <- w_floor / w_floor$sum()
              a_log_new <- log_weights(w_floor)
            }
            torch::with_no_grad(private$a_log_param$copy_(a_log_new))
            if (isTRUE(private$debug_joint)) {
              cat(
                "outer=",
                o,
                " phase=fixed_point",
                " avg_diff=",
                signif(res$avg_diff$item(), 4),
                " loss=",
                signif(res$loss$detach()$item(), 4),
                " eta=",
                signif(eta, 4),
                "\n"
              )
            }
          }

          private$set_joint_grad_mode(gamma = TRUE, beta = TRUE, a_log = TRUE)
          w_new <- private$current_weights_joint(track_grad = FALSE)$detach()
          abs_weight_diff <- (w_new - w_old)$abs()
          fp_resid <- abs_weight_diff$max()$item()
          fp_mean_resid <- abs_weight_diff$mean()$item()
          if (use_plateau) {
            if (!plateau_active && (fp_resid <= plateau_activate_tol)) {
              plateau_active <- TRUE
            }
            if (plateau_active && ((o %% plateau_stride) == 0L)) {
              fp_resid_history[[o]] <- fp_resid
            }
          }
          if (isTRUE(private$debug_joint)) {
            cat(
              "outer=",
              o,
              " phase=fp",
              " fp_resid=",
              signif(fp_resid, 4),
              " mean_fp_resid=",
              signif(fp_mean_resid, 4),
              "\n"
            )
          }

          eta_changed_this_iter <- FALSE
          if (objective_check_active && ((o %% objective_check_every) == 0L)) {
            objective_current <- private$fixed_point_objective_checkpoint()
            objective_check_count <- objective_check_count + 1L
            if (is.finite(objective_current) && is.finite(objective_prev)) {
              if (objective_current > objective_prev) {
                objective_bad_count <- objective_bad_count + 1L
              } else {
                objective_bad_count <- 0L
              }
              if (
                objective_bad_count >= private$fixed_point_objective_bad_limit
              ) {
                # browser()
                private$fixed_point_eta <- private$fixed_point_eta *
                  private$fixed_point_objective_eta_decay
                objective_bad_count <- 0L
                eta_changed_this_iter <- TRUE
              }
            }
            if (is.finite(objective_current)) {
              objective_prev <- objective_current
            }
            if (isTRUE(private$debug_joint)) {
              cat(
                "outer=",
                o,
                " phase=objective_check",
                " objective=",
                signif(objective_current, 4),
                " eta_base=",
                signif(private$fixed_point_eta, 4),
                " bad_count=",
                objective_bad_count,
                "\n"
              )
            }
          }

          if (
            eta_anneal_active &&
              (fp_resid <= eta_anneal_tol) &&
              ((o %% eta_anneal_every) == 0L) &&
              (private$fixed_point_eta > private$fixed_point_eta_min)
          ) {
            private$fixed_point_eta <- max(
              private$fixed_point_eta_min,
              private$fixed_point_eta * private$fixed_point_eta_anneal_factor
            )
            eta_changed_this_iter <- TRUE
            if (isTRUE(private$debug_joint)) {
              cat(
                "outer=",
                o,
                " phase=eta_anneal",
                " eta_base=",
                signif(private$fixed_point_eta, 4),
                " anneal_tol=",
                signif(eta_anneal_tol, 4),
                "\n"
              )
            }
          }

          w_old <- w_new$clone()
          plateau_check <- FALSE
          practical_tol <- 5 * tol
          plateau_span <- plateau_window * plateau_stride
          if (
            use_plateau &&
              plateau_active &&
              ((o %% plateau_stride) == 0L) &&
              (o >= (2L * plateau_span))
          ) {
            recent_idx <- seq.int(
              o - plateau_span + plateau_stride,
              o,
              by = plateau_stride
            )
            prev_idx <- seq.int(
              o - 2L * plateau_span + plateau_stride,
              o - plateau_span,
              by = plateau_stride
            )
            recent_best <- min(fp_resid_history[recent_idx], na.rm = TRUE)
            prev_best <- min(fp_resid_history[prev_idx], na.rm = TRUE)
            plateau_check <- is.finite(prev_best) &&
              (recent_best <= practical_tol) &&
              (recent_best >= 0.98 * prev_best)
          }
          if (
            !eta_changed_this_iter &&
              (!objective_check_active || objective_check_count >= 2L) &&
              ((fp_resid < tol) ||
                (fp_mean_resid < (0.1 * tol)) ||
                plateau_check)
          ) {
            converged_flag <- TRUE
            break
          }
        }

        private$prev_lambda <- private$lambda
        private$sync_joint_measure_weights()
        list(
          loss = res$loss$detach()$item(),
          iter = o,
          converged = converged_flag
        )
      },
      torch_optim_setup = function(torch_optim, torch_scheduler, torch_args) {
        names_args <- names(torch_args)
        optim_args_names <- names(formals(torch_optim))
        opt_args <- torch_args[match(
          optim_args_names,
          names_args,
          nomatch = 0L
        )]
        param <- private$parameters
        gamma_lr <- if (!is.null(opt_args$lr)) {
          opt_args$lr
        } else {
          1e-2
        }
        beta_lr <- min(private$delta, gamma_lr)
        param$gamma <- if (!is.list(param$gamma)) {
          list(params = param$gamma, lr = gamma_lr)
        } else {
          list(params = param$gamma$params, lr = gamma_lr)
        }
        if (!is.null(param$beta)) {
          param$beta <- if (!is.list(param$beta)) {
            list(
              params = param$beta,
              lr = beta_lr
            )
          } else {
            list(
              params = param$beta$params,
              lr = beta_lr
            )
          }
        }
        param$a_log <- list(
          params = private$a_log_param,
          lr = gamma_lr * private$a_log_lr_mult
        )
        private$parameters <- param
        opt_args$lr <- NULL

        potential_params <- Filter(
          Negate(is.null),
          unname(param[c("gamma", "beta")])
        )

        if (identical(torch_optim, torch::optim_lbfgs)) {
          flat_params <- list(private$parameters$gamma$params)
          if (!is.null(private$parameters$beta)) {
            flat_params <- c(flat_params, list(private$parameters$beta$params))
          }
          warning(
            paste(
              "LBFGS does not support per-parameter options in torch.",
              "A separate RMSprop optimizer is used for `a_log`, while LBFGS",
              "uses a single learning rate for gamma and beta."
            )
          )
          opt_params <- flat_params
        } else {
          opt_params <- potential_params
        }
        opt_call <- rlang::call2(
          torch_optim,
          params = opt_params,
          !!!opt_args
        )
        private$opt <- eval(opt_call)

        torch_lbfgs_check(private$opt)
        if (inherits(private$opt, "optim_lbfgs")) {
          warning(
            "Torch's LBFGS optimizer does not work well on the dual problem. Please use another optimizer."
          )
        }

        if (!is.null(torch_scheduler)) {
          scheduler_args_names <- names(formals(torch_scheduler))
          sched_args <- torch_args[match(
            scheduler_args_names,
            names_args,
            nomatch = 0L
          )]
          if (
            inherits(torch_scheduler, "lr_reduce_on_plateau") &&
              is.null(sched_args$patience) &&
              inherits(private$opt, "optim_lbfgs")
          ) {
            sched_args$patience <- 1L
          }
          if (
            inherits(torch_scheduler, "lr_reduce_on_plateau") &&
              is.null(sched_args$min_lr) &&
              inherits(private$opt, "optim_lbfgs")
          ) {
            sched_args$min_lr <- private$opt$defaults$lr * 1e-3
          }
          if (
            inherits(torch_scheduler, "lr_multiplicative") &&
              is.null(sched_args$lr_lambda)
          ) {
            sched_args$lr_lambda <- function(epoch) {
              0.99
            }
          }
          scheduler_call <- rlang::call2(
            torch_scheduler,
            optimizer = private$opt,
            !!!sched_args
          )
          opt_sched <- eval(scheduler_call)
        } else {
          opt_sched <- scheduler_call <- NULL
        }

        private$opt_calls <- list(opt = opt_call, sched = scheduler_call)
        private$sched <- opt_sched

        if (identical(private$weight_update_method, "torch")) {
          weight_opt_args_names <- names(formals(torch::optim_rmsprop))
          weight_opt_args <- torch_args[match(
            weight_opt_args_names,
            names_args,
            nomatch = 0L
          )]
          if (is.null(weight_opt_args$momentum)) {
            weight_opt_args$momentum <- 0.9
          }
          weight_opt_args$lr <- NULL
          private$opt_weight_call <- rlang::call2(
            torch::optim_rmsprop,
            params = list(list(params = private$a_log_param)),
            lr = param$a_log$lr,
            !!!weight_opt_args
          )
          private$opt_weight <- eval(private$opt_weight_call)
        } else {
          private$opt_weight_call <- NULL
          private$opt_weight <- NULL
        }
      },
      torch_optim_reset = function(lr = NULL) {
        if (!is.null(private$opt)) {
          default_lr <- private$opt$defaults$lr
          opt_call <- private$opt_calls$opt

          if (!is.null(lr)) {
            private$parameters$gamma$lr <- lr
          } else if (!is.null(opt_call$lr)) {
            private$parameters$gamma$lr <- opt_call$lr
          } else {
            private$parameters$gamma$lr <- default_lr
          }

          if (is.null(lr)) {
            lr <- default_lr
          }

          if (!is.null(private$parameters$beta)) {
            if (!is.na(private$delta)) {
              lr_new <- min(private$delta, lr)
            } else {
              lr_new <- lr
            }
            private$parameters$beta$lr <- lr_new
          }

          potential_params <- Filter(
            Negate(is.null),
            unname(private$parameters[c("gamma", "beta")])
          )
          if (inherits(private$opt, "optim_lbfgs")) {
            potential_params <- list(private$parameters$gamma$params)
            if (!is.null(private$parameters$beta)) {
              potential_params <- c(
                potential_params,
                list(private$parameters$beta$params)
              )
            }
          }

          if (is.null(lr)) {
            private$opt <- eval(rlang::call_modify(
              opt_call,
              params = potential_params
            ))
          } else {
            private$opt <- eval(rlang::call_modify(
              opt_call,
              params = potential_params,
              lr = lr
            ))
          }
        }

        if (!is.null(private$sched)) {
          private$sched <- eval(rlang::call_modify(
            private$opt_calls$sched,
            optimizer = private$opt
          ))
        }

        if (!is.null(private$parameters$a_log)) {
          gamma_lr <- private$parameters$gamma$lr
          private$parameters$a_log$lr <- gamma_lr * private$a_log_lr_mult
        }
        if (!is.null(private$opt_weight_call)) {
          private$opt_weight <- eval(rlang::call_modify(
            private$opt_weight_call,
            params = list(list(params = private$a_log_param)),
            lr = private$parameters$a_log$lr
          ))
        }
      },
      a_log_param = "torch_tensor",
      joint_optimize_weights = "logical",
      n_potential_steps = "integer",
      n_weight_steps = "integer",
      a_log_lr_mult = "numeric",
      a_log_momentum = "numeric",
      weight_update_method = "character",
      fixed_point_eta = "numeric",
      fixed_point_beta = "numeric",
      fixed_point_weight_floor = "numeric",
      fixed_point_objective_check_every = "integer",
      fixed_point_objective_bad_limit = "integer",
      fixed_point_objective_eta_decay = "numeric",
      fixed_point_eta_anneal_every = "integer",
      fixed_point_eta_anneal_factor = "numeric",
      fixed_point_eta_min = "numeric",
      fixed_point_eta_anneal_tol = "numeric",
      debug_joint = "logical",
      opt_weight = "optim",
      opt_weight_call = "call"
    )
  },
  inherit = cotDualLegacyTrain
)

cotDualJointTrain <- R6::R6Class(
  classname = "cotDualJointTrain",
  inherit = cotDualTrain
)

cotDualFixedPointJointTrain <- R6::R6Class(
  classname = "cotDualFixedPointJointTrain",
  public = list(
    solve = function(
      niter = 1000L,
      tol = 1e-5,
      optimizer = c("torch", "frank-wolfe"),
      torch_optim = torch::optim_lbfgs,
      torch_scheduler = torch::lr_reduce_on_plateau,
      torch_args = NULL,
      osqp_args = NULL,
      quick.balance.function = TRUE,
      joint_optimize_weights = FALSE,
      n_potential_steps = 1L,
      n_weight_steps = 1L,
      a_log_lr_mult = 0.1,
      a_log_momentum = 0.5,
      fixed_point_eta = 2,
      fixed_point_beta = 0.5,
      fixed_point_weight_floor = 1e-6,
      fixed_point_objective_check_every = 50L,
      fixed_point_objective_bad_limit = 1L,
      fixed_point_objective_eta_decay = 0.7,
      fixed_point_eta_anneal_every = 50L,
      fixed_point_eta_anneal_factor = 0.9,
      fixed_point_eta_min = 1,
      fixed_point_eta_anneal_tol = NA_real_,
      debug_joint = FALSE
    ) {
      super$solve(
        niter = niter,
        tol = tol,
        optimizer = optimizer,
        torch_optim = torch_optim,
        torch_scheduler = torch_scheduler,
        torch_args = torch_args,
        osqp_args = osqp_args,
        quick.balance.function = quick.balance.function,
        joint_optimize_weights = joint_optimize_weights,
        n_potential_steps = n_potential_steps,
        n_weight_steps = n_weight_steps,
        a_log_lr_mult = a_log_lr_mult,
        a_log_momentum = a_log_momentum,
        weight_update_method = "fixed_point",
        fixed_point_eta = fixed_point_eta,
        fixed_point_beta = fixed_point_beta,
        fixed_point_weight_floor = fixed_point_weight_floor,
        fixed_point_objective_check_every = fixed_point_objective_check_every,
        fixed_point_objective_bad_limit = fixed_point_objective_bad_limit,
        fixed_point_objective_eta_decay = fixed_point_objective_eta_decay,
        fixed_point_eta_anneal_every = fixed_point_eta_anneal_every,
        fixed_point_eta_anneal_factor = fixed_point_eta_anneal_factor,
        fixed_point_eta_min = fixed_point_eta_min,
        fixed_point_eta_anneal_tol = fixed_point_eta_anneal_tol,
        debug_joint = debug_joint
      )
    }
  ),
  inherit = cotDualTrain
)

# Entropy potential parameterization: weights are the symmetric self marginal.
cotDualEntropyFixedPointTrain <- R6::R6Class(
  classname = "cotDualEntropyFixedPointTrain",
  inherit = cotDualLegacyTrain,
  public = list(
    setup_arguments = function(
      epsilon = NULL,
      delta = NULL,
      grid.length = 7L,
      cost.function = NULL,
      p = 2,
      cost.online = "auto",
      debias = TRUE,
      diameter = NULL,
      ot_niter = 1000L,
      ot_tol = 1e-5,
      polish = c("none", "auto"),
      lambda.selection.data = NULL,
      lambda.selector.control = list()
    ) {
      if (!isTRUE(debias)) {
        stop("dual.solver = 'fixed_point' requires debias = TRUE.")
      }
      super$setup_arguments(
        epsilon,
        delta,
        grid.length,
        cost.function,
        p,
        cost.online,
        debias,
        diameter,
        ot_niter,
        ot_tol,
        polish = polish,
        lambda.selection.data = lambda.selection.data,
        lambda.selector.control = lambda.selector.control
      )
      if (length(private$target_objects)) {
        stop("dual.solver = 'fixed_point' does not support balance functions.")
      }
      # tensorized fits use the stabilized-kernel forward pass (cotDualOpt$kernel_forward)
      if (identical(class(private$nn_holder)[1L], "cotDualOpt")) {
        private$nn_holder$use_kernel <- TRUE
      }
      # initialize a finite potential and retain weights for the lambda path
      self$ot$epsilon <- as.numeric(private$lambda)
      private$pending_weights <- self$ot$a$detach()$clone()
      private$fp_build_potential(private$pending_weights)
      invisible(self)
    },
    solve = function(
      niter = 1000L,
      tol = 1e-5,
      optimizer = c("torch", "frank-wolfe"),
      torch_optim = torch::optim_lbfgs,
      torch_scheduler = torch::lr_reduce_on_plateau,
      torch_args = NULL,
      osqp_args = NULL,
      quick.balance.function = TRUE,
      fixed_point_eta = 1,
      fixed_point_beta = .9,
      fixed_point_update = c("anderson", "momentum"),
      anderson_m = 5L,
      check_every = 50L,
      fixed_point_lambda_order = c("ascending", "descending"),
      fixed_point_warm_start_mix = 0.5
    ) {
      stopifnot(
        "fixed_point_eta must be finite and positive" = length(
          fixed_point_eta
        ) ==
          1L &&
          is.finite(fixed_point_eta) &&
          fixed_point_eta > 0,
        "fixed_point_beta must be in [0, 1)" = length(fixed_point_beta) == 1L &&
          is.finite(fixed_point_beta) &&
          fixed_point_beta >= 0 &&
          fixed_point_beta < 1,
        "anderson_m must be a positive integer" = length(anderson_m) == 1L &&
          is.finite(anderson_m) &&
          anderson_m >= 1 &&
          anderson_m == as.integer(anderson_m),
        "check_every must be a positive integer" = length(check_every) == 1L &&
          is.finite(check_every) &&
          check_every >= 1 &&
          check_every == as.integer(check_every),
        "fixed_point_warm_start_mix must be in (0, 1]" = length(
          fixed_point_warm_start_mix
        ) ==
          1L &&
          is.finite(fixed_point_warm_start_mix) &&
          fixed_point_warm_start_mix > 0 &&
          fixed_point_warm_start_mix <= 1
      )
      private$fixed_point_eta <- as.numeric(fixed_point_eta)
      private$fixed_point_beta <- as.numeric(fixed_point_beta)
      private$fixed_point_update <- match.arg(fixed_point_update)
      private$anderson_m <- as.integer(anderson_m)
      private$check_every <- as.integer(check_every)
      private$lambda_order <- match.arg(fixed_point_lambda_order)
      private$warm_start_mix <- as.numeric(fixed_point_warm_start_mix)
      ord <- order(
        private$hyper_list$epsilon,
        decreasing = private$lambda_order == "descending"
      )
      private$hyper_list$epsilon <- private$hyper_list$epsilon[ord]
      private$rbf_input_order <- private$rbf_input_order[ord]
      private$hyper_input_list$epsilon <- private$hyper_input_list$epsilon[
        ord
      ]
      super$solve(
        niter,
        tol,
        optimizer = "torch",
        torch_optim = torch_optim,
        torch_scheduler = torch_scheduler,
        torch_args = torch_args,
        osqp_args = osqp_args,
        quick.balance.function = quick.balance.function
      )
    }
  ),
  active = list(
    weights = function(value) {
      # keep pending or iteration-zero weights exactly, including zeros
      # potential updates use w2(gamma)
      if (!is.null(private$accepted_weights)) {
        return(private$accepted_weights$detach()$clone())
      }
      C <- if (inherits(private$C_xx, "costTensor")) {
        private$C_xx$data
      } else {
        private$C_xx
      }
      private$nn_holder$calc_w2(
        private$nn_holder$gamma$detach(),
        C,
        private$a_log,
        torch::jit_scalar(private$lambda),
        torch::jit_scalar(private$nn_holder$n)
      )$detach()
    }
  ),
  private = list(
    fixed_point_eta = 1,
    fixed_point_beta = .9,
    fixed_point_update = "anderson",
    anderson_m = 5L,
    check_every = 50L,
    lambda_order = "ascending",
    warm_start_mix = 0.5,
    pending_weights = NULL,
    accepted_weights = NULL,
    fp_iteration = 0L,
    set_epsilon = function(l) {
      # save weights before changing the entropy scale
      warm <- if (is.null(private$pending_weights)) {
        self$weights
      } else {
        private$pending_weights
      }
      super$set_epsilon(l)
      private$pending_weights <- warm$detach()$clone()
      private$accepted_weights <- warm$detach()$clone()
    },
    parameters_get_set = function(value, clone = FALSE) {
      if (missing(value)) {
        out <- rlang::env()
        class(out) <- c("weightEnv", class(out))
        address <- private$problems[[ls(private$problems)[[1L]]]][[1L]]
        out[[address]] <- self$weights$detach()$clone()
        return(out)
      }
      if (!is.environment(value) && !is.list(value)) {
        stop("value must be a list or environment with one weight vector.")
      }
      keys <- if (is.environment(value)) ls(value) else seq_along(value)
      if (length(keys) != 1L) {
        stop("Expected one source weight vector.")
      }
      w <- value[[keys[[1L]]]]
      if (!inherits(w, "torch_tensor")) {
        w <- torch::torch_tensor(
          w,
          dtype = private$nn_holder$gamma$dtype,
          device = private$nn_holder$gamma$device
        )
      }
      w <- w$detach()$to(
        dtype = private$nn_holder$gamma$dtype,
        device = private$nn_holder$gamma$device
      )$view(-1)$clone()
      if (
        length(w) != self$ot$n ||
          !w$isfinite()$all()$item() ||
          (w < 0)$any()$item() ||
          abs(w$sum()$item() - 1) > 1e-6
      ) {
        stop(
          "Weights must be finite, nonnegative, sum to one, and match the source size."
        )
      }
      private$fp_build_potential(w)
      # keep unmixed weights for the iteration-zero check
      private$pending_weights <- w
      invisible(NULL)
    },
    fp_build_potential = function(w) {
      torch::with_no_grad({
        mixed <- (1 - private$warm_start_mix) *
          w +
          private$warm_start_mix / length(w)
        self$ot$a <- mixed
        # clear cached Sinkhorn potentials for a full cold restart
        if (private$warm_start_mix == 1) {
          self$ot$potentials <- NULL
        }
        self$ot$sinkhorn_opt(niter = private$ot_niter, tol = private$ot_tol)
        gamma <- self$ot$potentials$f_xx /
          as.numeric(private$lambda) +
          mixed$log()
        private$nn_holder$gamma$copy_(gamma - gamma$max())
        private$accepted_weights <- NULL
      })
      invisible(NULL)
    },
    check_history = NULL,
    memory_resets = 0L,
    reverts = 0L,
    # track gap progress when objective changes fall below slack
    stagnation_checks = 50L,
    stagnation_fraction = .01,
    safeguard_slack = 1,
    eta_min = .0625,
    eta_decay = .5,
    # reserve 1% of ot_tol for Sinkhorn check discrepancies
    convergence_margin = .01,
    # looser stop when the Newton polish will finish the fit
    polish_handoff = 10,
    fp_handoff = function(cert, tol) {
      k <- private$polish_handoff
      cot_converged(
        cert$fw_gap + private$convergence_margin * private$ot_tol,
        cert$divergence,
        private$ot_tol * k,
        tol * k
      )
    },
    fp_converged = function(cert, tol) {
      cot_converged(
        cert$fw_gap + private$convergence_margin * private$ot_tol,
        cert$divergence,
        private$ot_tol,
        tol
      )
    },
    torch_optim_setup = function(...) invisible(NULL),
    torch_optim_reset = function(...) invisible(NULL),
    fp_forward = function() {
      private$nn_holder$forward(
        private$C_xy,
        private$C_xx,
        private$a_log,
        private$b_log,
        private$lambda,
        private$bf,
        private$bt,
        private$delta
      )
    },
    fp_checkpoint = function(w) {
      self$ot$a <- w$detach()
      eps <- torch::torch_finfo(self$ot$dtype)$eps
      check_tol <- max(private$ot_tol * 1e-3, 64 * eps)
      self$ot$sinkhorn_opt(niter = private$ot_niter, tol = check_tol)
      list(
        divergence = oop_loss_select(self$ot)$detach()$item(),
        fw_gap = cot_ccp_kkt(self$ot)$fw_gap
      )
    },
    optimization_loop = function(niter, tol) {
      start <- self$weights$detach()$clone()
      private$fp_iteration <- 0L
      tryCatch(private$fp_optimization_loop(niter, tol), error = function(e) {
        # keep weights available after a failed proposal
        # iterate_over_delta restores the starting state for the next lambda
        private$accepted_weights <- start
        list(
          loss = NA_real_,
          iter = private$fp_iteration,
          converged = FALSE,
          stopped_by_rule = FALSE,
          fw_gap = NA_real_,
          divergence = NA_real_,
          reason = paste0("error: ", conditionMessage(e))
        )
      })
    },
    fp_optimization_loop = function(niter, tol) {
      torch::with_no_grad({
        warm <- if (is.null(private$pending_weights)) {
          self$weights
        } else {
          private$pending_weights
        }
        warm <- warm$detach()$clone()
        private$pending_weights <- NULL
        private$check_history <- list()
        private$memory_resets <- 0L
        private$reverts <- 0L
        initial <- private$fp_checkpoint(warm)
        private$check_history[[1L]] <- c(list(iter = 0L), initial)
        if (private$fp_converged(initial, tol)) {
          private$accepted_weights <- warm
          return(list(
            loss = initial$divergence,
            iter = 0L,
            converged = TRUE,
            stopped_by_rule = FALSE,
            fw_gap = initial$fw_gap,
            divergence = initial$divergence,
            reason = "ok"
          ))
        }
        private$fp_build_potential(warm)
        eta <- private$fixed_point_eta
        kappa <- eta / 2
        u <- private$nn_holder$gamma
        v <- torch::torch_zeros_like(u)
        U <- R <- list()
        # store incoming weights separately since zeros have no finite potential
        best <- c(initial, list(u = NULL, weights = warm))
        progress_gap <- max(initial$fw_gap, .Machine$double.xmin)
        stagnant_checks <- 0L
        reset_pending <- FALSE
        eta_floor <- min(eta, private$eta_min)
        stopped <- FALSE
        reason <- "niter"
        res <- private$fp_forward()
        last_ess <- 1 / res$w2$square()$sum()$item()
        # hand off early only when the polish will run
        use_handoff <- private$polish_handoff > 1 &&
          private$polish_method == "auto" &&
          isTRUE(private$polish_eligible()) &&
          self$ot$n <= cot_polish_ctl$max_free
        handed_off <- FALSE
        check <- function(iter) {
          cert <- private$fp_checkpoint(res$w2)
          if (!is.finite(cert$divergence) || !is.finite(cert$fw_gap)) {
            stop("Non-finite entropy fixed-point checkpoint.")
          }
          slack <- private$safeguard_slack *
            private$ot_tol *
            cot_conv_scale(self$ot)
          passed <- private$fp_converged(cert, tol)
          handed_off <<- !passed && use_handoff && private$fp_handoff(cert, tol)
          if (passed || handed_off || cert$divergence < best$divergence) {
            best <<- c(
              cert,
              list(u = u$detach()$clone(), weights = res$w2$detach()$clone())
            )
          }
          # track gap progress separately from the best objective
          if (cert$fw_gap < progress_gap * (1 - private$stagnation_fraction)) {
            progress_gap <<- max(cert$fw_gap, .Machine$double.xmin)
            stagnant_checks <<- 0L
          } else {
            stagnant_checks <<- stagnant_checks + 1L
          }
          action <- "none"
          if (!passed && cert$divergence > best$divergence + slack) {
            U <<- R <<- list()
            v$zero_()
            if (reset_pending) {
              action <- "revert"
              private$reverts <- private$reverts + 1L
              at_floor <- eta <= eta_floor
              eta <<- max(eta_floor, eta * private$eta_decay)
              kappa <<- eta / 2
              if (is.null(best$u)) {
                # rebuild for updates while retaining the exact best weights
                private$fp_build_potential(best$weights)
              } else {
                u$copy_(best$u)
              }
              res <<- private$fp_forward()
              reset_pending <<- FALSE
              if (at_floor) {
                stopped <<- TRUE
                reason <<- "no progress"
              }
            } else {
              action <- "reset"
              private$memory_resets <- private$memory_resets + 1L
              reset_pending <<- TRUE
            }
          } else {
            reset_pending <<- FALSE
          }
          private$check_history[[length(private$check_history) + 1L]] <-
            c(
              list(iter = iter),
              cert,
              list(
                best_divergence = best$divergence,
                slack = slack,
                eta = eta,
                action = action,
                stagnant_checks = stagnant_checks,
                progress_gap = progress_gap
              )
            )
          last_ess <<- 1 / res$w2$square()$sum()$item()
          if (
            !passed && !stopped && stagnant_checks >= private$stagnation_checks
          ) {
            stopped <<- TRUE
            reason <<- "stalled"
          }
          passed
        }
        for (i in seq_len(niter)) {
          private$fp_iteration <- i
          old_log_w2 <- res$log_w2
          if (private$fixed_point_update == "momentum") {
            v <- private$fixed_point_beta * v + res$d
            next_u <- u + kappa * v
          } else {
            T <- u + kappa * res$d
            U <- c(U, list(T))
            R <- c(R, list(res$w2$sqrt() * (kappa * res$d)))
            if (length(U) > private$anderson_m) {
              U <- U[-1L]
              R <- R[-1L]
            }
            next_u <- T
            k <- length(R)
            if (k > 1L) {
              residuals <- torch::torch_stack(R, dim = 2L)
              G <- residuals$t()$matmul(residuals)
              G <- G +
                1e-10 *
                  G$diag()$max() *
                  torch::torch_eye(k, dtype = u$dtype, device = u$device)
              alpha <- tryCatch(
                torch::linalg_solve(
                  G,
                  torch::torch_ones(k, dtype = u$dtype, device = u$device)
                ),
                error = function(e) NULL
              )
              if (
                !is.null(alpha) &&
                  alpha$isfinite()$all()$item() &&
                  is.finite(alpha$sum()$item()) &&
                  alpha$sum()$item() != 0
              ) {
                candidate <- torch::torch_stack(U, dim = 2L)$matmul(
                  alpha / alpha$sum()
                )
                if (candidate$isfinite()$all()$item()) next_u <- candidate
              }
            }
          }
          u$copy_(next_u - next_u$max())
          res <- private$fp_forward()
          if (!res$d$isfinite()$all()$item() || !u$isfinite()$all()$item()) {
            stop("Non-finite entropy fixed-point update.")
          }
          # use a tighter absolute step test for stalls; small steps need not be optimal
          stalled <- (res$log_w2 - old_log_w2)$abs()$max()$item() <= tol^2
          ess <- 1 / res$w2$square()$sum()$item()
          if (
            i %% private$check_every == 0L ||
              i == niter ||
              stalled ||
              ess < last_ess / 2
          ) {
            passed <- check(i)
            if (passed || handed_off || stalled || stopped) {
              if (passed) {
                reason <- "ok"
              } else if (handed_off) {
                reason <- "handoff"
              } else if (!stopped) {
                reason <- "stalled"
              }
              stopped <- !passed
              break
            }
          }
        }
        # restore the best checked weights and recompute the certificate
        if (!is.null(best$u)) {
          u$copy_(best$u)
        }
        private$accepted_weights <- best$weights
        final <- private$fp_checkpoint(best$weights)
        converged <- private$fp_converged(final, tol)
        if (converged) {
          reason <- "ok"
        } else if (reason == "ok") {
          reason <- "gap above tolerance"
        }
        list(
          loss = final$divergence,
          iter = i,
          converged = converged,
          stopped_by_rule = stopped && !converged,
          fw_gap = final$fw_gap,
          divergence = final$divergence,
          reason = reason
        )
      })
    }
  )
)
