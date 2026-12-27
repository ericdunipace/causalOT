# COT-specific Sinkhorn helpers and diagnostics (moved from R/OT.R in Step R4).

cot_init_semirelaxed <- function(C, b, lambda) {
  if (inherits(C, "costTensor")) {
    C <- C$data
  }
  if (!inherits(C, "torch_tensor")) {
    C <- torch::torch_tensor(C, dtype = torch::torch_double())
  }
  if (!inherits(b, "torch_tensor")) {
    b <- torch::torch_tensor(b, dtype = C$dtype, device = C$device)
  } else {
    b <- b$to(dtype = C$dtype, device = C$device)
  }
  stopifnot(
    "lambda must be a finite positive scalar." = length(lambda) == 1L &&
      is.finite(lambda) &&
      lambda > 0
  )
  stopifnot(
    "b must have one entry per target point." = length(b) == dim(C)[[2L]]
  )

  log_b <- log_weights(b$detach())
  eta <- -C / lambda
  log_col_norm <- eta$logsumexp(1)$view(c(1L, -1L))
  log_w_terms <- eta - log_col_norm + log_b$view(c(1L, -1L))
  log_w_terms$logsumexp(2)$exp()
}

# skip the b'g term of the self divergence if y is constant
cot_ccp_y_self_term <- function(ot, niter = 1000L, tol = 1e-10) {
  ot_private <- ot$.__enclos_env__$private
  # need to copy g_yy otherwise it's edited by reference
  g_yy_stored <- ot_private$pot$g_yy
  if (!is.null(g_yy_stored)) {
    ot_private$pot$g_yy <- g_yy_stored$detach()$clone()
    on.exit(ot_private$pot$g_yy <- g_yy_stored, add = TRUE)
  }
  torch::with_no_grad({
    g_yy <- ot_private$sinkhorn_self_loop("y", niter, tol)
    ot$b$detach()$dot(g_yy)$item()
  })
}

# scale for stopping tests of weight solvers
cot_conv_scale <- function(ot) {
  diameter <- suppressWarnings(as.numeric(ot$diameter))
  if (length(diameter) == 1L && is.finite(diameter) && diameter > 0) {
    return(diameter)
  }
  max(as.numeric(ot$epsilon), .Machine$double.eps)
}

# check final fit convergence
cot_converged <- function(gap, D, atol, tol) {
  values <- list(gap, D, atol, tol)
  if (any(lengths(values) != 1L) || any(!is.finite(unlist(values)))) {
    return(FALSE)
  }
  gap <= atol + tol * max(0, D)
}

cot_fit_valid <- function(weights, loss) {
  if (inherits(weights, "torch_tensor")) {
    weights <- as.numeric(weights$detach()$to(device = "cpu"))
  }
  length(weights) > 0L &&
    all(is.finite(weights)) &&
    all(weights >= -cot_polish_ctl$round_factor * .Machine$double.eps) &&
    sum(weights) > 0 &&
    length(loss) == 1L &&
    is.finite(as.numeric(loss))
}

cot_ccp_kkt <- function(ot, support.tol = 1e-10) {
  if (!inherits(ot, "OT")) {
    stop("Must provide an OT object.")
  }
  if (!ot$debias) {
    stop("CCP KKT diagnostics require debias = TRUE.")
  }
  pot <- ot$potentials
  if (is.null(pot) || length(pot) == 0) {
    stop("Must run Sinkhorn optimization first.")
  }
  w <- ot$a$detach()
  kkt <- (pot$f_xy - pot$f_xx)$detach()
  active <- as.logical((w > support.tol)$to(device = "cpu"))
  kappa <- if (any(active)) {
    (w[active]$dot(kkt[active]) / w[active]$sum())$item()
  } else {
    NA_real_
  }
  kkt_dev <- if (any(active)) {
    (kkt[active] - kappa)$abs()$max()$item()
  } else {
    NA_real_
  }
  fw_gap <- (w$dot(kkt) - kkt$min())$item()
  list(kkt_constant = kappa, kkt_max_deviation = kkt_dev, fw_gap = fw_gap)
}

cot_ccp_diagnostics <- function(ot, support.tol = 1e-10) {
  if (!inherits(ot, "OT")) {
    stop("Must provide an OT object.")
  }
  if (!ot$tensorized) {
    stop("CCP diagnostics require tensorized costs.")
  }
  if (!ot$debias) {
    stop("CCP diagnostics require debias = TRUE.")
  }
  pot <- ot$potentials
  if (is.null(pot) || length(pot) == 0) {
    stop("Must run Sinkhorn optimization first.")
  }
  kkt <- cot_ccp_kkt(ot, support.tol = support.tol)
  plan <- ot$primal()$xy$detach()
  objective <- (ot$a$dot(pot$f_xy) +
    ot$b$dot(pot$g_yx) -
    ot$a$dot(pot$f_xx))$detach()$item() -
    cot_ccp_y_self_term(ot)
  list(
    objective = objective,
    kkt_constant = kkt$kkt_constant,
    kkt_max_deviation = kkt$kkt_max_deviation,
    fw_gap = kkt$fw_gap,
    relative_fw_gap = kkt$fw_gap /
      max(abs(objective), cot_conv_scale(ot)),
    row_marginal_max_error = (plan$sum(2) - ot$a)$abs()$max()$item(),
    column_marginal_max_error = (plan$sum(1) - ot$b)$abs()$max()$item()
  )
}

transportationMatrix <- function(
  x = NULL,
  z = NULL,
  weights = NULL,
  lambda = NULL,
  p = 2,
  cost = NULL,
  debias = FALSE,
  diameter = NULL,
  niter = 1000,
  tol = 1e-7
) {
  #sets up the attribute names
  tm_attr_names <- c("dual", "lambda", "debias", "estimand", "p")
  # sets up a blank matrix to plug in if needed
  blank_mat <- list(
    xy = matrix(0, 0, 0),
    xx = matrix(0, 0, 0),
    yy = matrix(0, 0, 0)
  )
  attributes(blank_mat) <- list(
    dual = numeric(0),
    lambda = NA_real_,
    debias = logical(0),
    estimand = NULL,
    p = NA_real_
  )
  if (is.null(weights)) {
    #escape hatch

    tmat <- list(w0 = blank_mat, w1 = blank_mat)
    class(tmat) <- c("transportationMatix", class(tmat))
    return(tmat)
  }

  stopifnot(inherits(weights, "causalWeights"))

  cw <- weights
  dh <- dataHolder(x = x, z = z)
  n <- get_n(dh)

  if (is.null(lambda) || is.na(lambda)) {
    lambda <- 1 / log(n)
  }
  stopifnot(lambda > 0.0)

  if (cw@estimand == "ATE") {
    x0 <- get_x0(dh)
    x1 <- get_x1(dh)
    y <- get_x(dh)
    b <- dh@weights

    ot0 <- OT$new(
      x = x0,
      y = y,
      a = cw@w0,
      b = b,
      epsilon = lambda,
      cost = cost,
      p = p,
      debias = debias,
      tensorized = "tensorized",
      diameter = diameter
    )
    ot1 <- OT$new(
      x = x1,
      y = y,
      a = cw@w1,
      b = b,
      epsilon = lambda,
      cost = cost,
      p = p,
      debias = debias,
      tensorized = "tensorized",
      diameter = diameter
    )

    ot0$sinkhorn_opt(niter, tol)
    ot1$sinkhorn_opt(niter, tol)

    pot0 <- ot0$potentials
    f0 <- pot0$f_xy
    g0 <- pot0$g_yx

    pot1 <- ot1$potentials
    f1 <- pot1$f_xy
    g1 <- pot1$g_yx

    pi_0 <- ot0$primal()
    pi_1 <- ot1$primal()

    tmat <- list(w0 = pi_0, w1 = pi_1)

    attributes(tmat$w0$xy)[tm_attr_names] <-
      list(
        dual = list(f = as.numeric(f0), g = as.numeric(g0)),
        lambda = lambda,
        debias = debias,
        estimand = "ATE",
        p = p
      )

    attributes(tmat$w1$xy)[tm_attr_names] <-
      list(
        dual = list(f = as.numeric(f1), g = as.numeric(g1)),
        lambda = lambda,
        debias = debias,
        estimand = "ATE",
        p = p
      )

    if (debias) {
      p0 <- pot0$f_xx
      q0 <- pot0$g_yy

      p1 <- pot1$f_xx
      q1 <- pot1$g_yy

      attributes(tmat$w0$xx)[tm_attr_names] <-
        list(
          dual = list(f = as.numeric(p0), g = as.numeric(p0)),
          lambda = lambda,
          debias = debias,
          estimand = "ATE",
          p = p
        )

      attributes(tmat$w1$xx)[tm_attr_names] <-
        list(
          dual = list(f = as.numeric(p1), g = as.numeric(p1)),
          lambda = lambda,
          debias = debias,
          estimand = "ATE",
          p = p
        )

      attributes(tmat$w0$yy)[tm_attr_names] <-
        list(
          dual = list(f = as.numeric(q0), g = as.numeric(q0)),
          lambda = lambda,
          debias = debias,
          estimand = "ATE",
          p = p
        )

      attributes(tmat$w1$yy)[tm_attr_names] <-
        list(
          dual = list(f = as.numeric(q1), g = as.numeric(q1)),
          lambda = lambda,
          debias = debias,
          estimand = "ATE",
          p = p
        )
    }
  } else if (cw@estimand != "ATE") {
    if (cw@estimand == "ATT") {
      x <- get_x0(dh)
      y <- get_x1(dh)
      a <- cw@w0
      b <- cw@w1
    } else if (cw@estimand == "ATC") {
      x <- get_x1(dh)
      y <- get_x0(dh)
      a <- cw@w1
      b <- cw@w0
    } else {
      stop("Estimand not found!")
    }

    ot <- OT$new(
      x = x,
      y = y,
      a = a,
      b = b,
      epsilon = lambda,
      cost = cost,
      p = p,
      debias = debias,
      tensorized = "tensorized",
      diameter = diameter
    )
    ot$sinkhorn_opt(niter, tol)

    pot <- ot$potentials
    f <- pot$f_xy
    g <- pot$g_yx

    mat <- ot$primal()
    attributes(mat$xy)[tm_attr_names] <-
      list(
        dual = list(f = as.numeric(f), g = as.numeric(g)),
        lambda = lambda,
        debias = debias,
        estimand = cw@estimand,
        p = p
      )

    tmat <- switch(
      cw@estimand,
      "ATT" = list(w0 = mat, w1 = blank_mat),
      "ATC" = list(w0 = blank_mat, w1 = mat)
    )

    if (debias) {
      attributes(mat$xx)[tm_attr_names] <-
        list(
          dual = list(f = as.numeric(pot$f_xx), g = as.numeric(pot$f_xx)),
          lambda = lambda,
          debias = debias,
          estimand = cw@estimand,
          p = p
        )

      attributes(mat$yy)[tm_attr_names] <-
        list(
          dual = list(f = as.numeric(pot$g_yy), g = as.numeric(pot$g_yy)),
          lambda = lambda,
          debias = debias,
          estimand = cw@estimand,
          p = p
        )
    }
  }
  class(tmat) <- c("transportationMatrix", class(tmat))
  return(tmat)
}

