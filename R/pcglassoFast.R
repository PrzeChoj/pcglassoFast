#' Partial Correlation Graphical LASSO via Blockwise Coordinate Descent
#'
#' Estimate sparse precision matrices by maximizing the PCGLASSO objective using
#' blockwise coordinate descent. Decouples correlation (R) and variance (D) estimation
#' with independent sparsity penalties.
#'
#' @param S (p x p matrix) Empirical covariance matrix.
#' @param lambda (double >= 0) Sparsity penalty on off-diagonal elements of correlation matrix R.
#' @param alpha (double, \eqn{\alpha < 1}) Penalty on diagonal scaling (variance estimation).
#'   Must be strictly less than 1. Can be negative; typical value: \code{4/n} (n = sample size).
#' @param R0,R0_inv (p x p matrix) Initial correlation matrix and its inverse
#'   (unit diagonal). Leave at defaults unless providing warm-start solution.
#' @param D0 (numeric vector, length p) Initial diagonal scaling vector.
#'   Should be left at default unless providing a warm-start solution.
#' @param max_iter (integer) Maximum iterations of outer blockwise loop.
#' @param tolerance (double > 0) Outer loop convergence threshold; stops when
#'   objective improvement in a single iteration < tolerance.
#' @param solver_R (character) Optimization method for R-step: \code{"dual"} (Fortran,
#'   default), \code{"primal"}, \code{"primal_dual"}, or the experimental
#'   columnwise C++ solver \code{"Dual2"}. Solver names are case-insensitive.
#' @param tol_R (double > 0) Inner convergence tolerance for R-step optimization.
#' @param tol_QP (finite double > 0) Projected KKT tolerance for each box-constrained
#'   quadratic subproblem of \code{"primal_dual"} and \code{"Dual2"}. Default: \code{1e-10}.
#'   Dual2 may solve a column more accurately to meet its R-step residual tolerance.
#'   The outer fit uses \code{tolerance}.
#' @param max_iter_R (integer) Maximum R sweeps for the primal solver or QP
#'   iterations per column for the primal-dual and Dual2 solvers. The dual solver sets its per-column
#'   LASSO limit to the planned number of sweeps times the matrix dimension.
#' @param max_iter_R_outer (integer) Maximum iterations for R-step dual solver.
#' @param tol_D (double > 0) Inner convergence tolerance for D-step optimization.
#' @param max_iter_D_newton (integer) Maximum Newton-Raphson steps in D optimization.
#' @param max_iter_D_ls (integer) Maximum line search steps in D optimization.
#' @param diagonal_Newton (logical) Use full Hessian (TRUE, default) or diagonal
#'   approximation (FALSE) in D-step Newton method.
#' @param verbose (integer, 0--5) Logging detail. 0 = silent; 1 = termination reason;
#'   2 = objective; 3--4 = tolerance adaptation; 5 = detailed R-step diagnostics.
#' @param start_elapsed A reading of \code{proc.time()[["elapsed"]]} from the same
#'   R process. Defaults to the time at function entry. To include setup time,
#'   save this value before preparing the starting matrices and pass it here.
#'
#' @details
#' \strong{Objective Function:}
#'
#' Maximizes \eqn{f(R, D) = log(det(R)) + (1 - alpha) * log(det(D^2)) - trace(DSDR) - lambda ||R||_1}
#'
#' where \eqn{||R||_1} denotes the L1-norm of off-diagonal elements only, and
#' W = DRD is the resulting covariance estimate.
#'
#' The objective is bi-concave: f(R, D_fixed) is concave in R, and f(R_fixed, D) is concave in D.
#' This property justifies the blockwise coordinate descent algorithm.
#'
#' \strong{Blockwise coordinate descent algorithm:}
#'
#' Alternates between D-step (diagonal optimization via Newton-Raphson) and R-step
#' (correlation optimization via coordinate descent) until convergence or max iterations.
#' Adaptively tightens inner tolerances during outer loop for efficiency.
#' Dual2 uses a factorization of the standardized covariance and keeps the dual
#' correction separate to reduce cancellation on ill-conditioned inputs. It uses
#' inner residual tolerances of at most \code{1e-10} for R and \code{1e-9} for D.
#' A Dual2 fit uses the same objective-gain criterion for completing a fit and
#' recording tolerance checkpoints as the other solvers.
#'
#' @return List with elements:
#' \itemize{
#'   \item \code{Sinv}: Estimated precision matrix (inverse covariance).
#'   \item \code{S}: Estimated covariance matrix.
#'   \item \code{R}: Correlation matrix (unit diagonal).
#'   \item \code{D}: Diagonal scaling vector.
#'   \item \code{R_inv}: Inverse of R.
#'   \item \code{n_iters}: Number of outer loop iterations.
#'   \item \code{objective}: Objective value history.
#'   \item \code{optimization_time}: Elapsed time (\code{difftime} in seconds)
#'     from \code{start_elapsed} to the end of optimization for a scalar tolerance,
#'     or to the first full cycle reaching the corresponding threshold for a vector.
#'   \item \code{qp_diagnostics}: For \code{primal_dual}, cumulative QP diagnostics
#'     across all attempted R steps, including rejected proposals: \code{calls},
#'     \code{iterations}, \code{limit_hits}, \code{unconverged}, \code{tolerance},
#'     and \code{all_converged}. A limit hit also counts a QP that meets its
#'     criterion on its last allowed iteration; \code{unconverged} counts only
#'     QPs that did not meet the criterion. \code{all_converged} describes these
#'     inner solves, not convergence or global optimality of the full fit.
#'     \code{NULL} for the other solvers.
#' }
#'
#' @seealso \code{\link{pcglassoPath}} for regularization path computation.
#'
#' @export
#' @examples
#' # Simulate hub network: variable 1 connected to all others
#' p <- 7
#' n <- 40
#' R.true <- diag(1, p, p)
#' R.true[1, 2:p] <- -1/sqrt(p)
#' R.true[2:p, 1] <- -1/sqrt(p)
#' D.true <- sqrt(rchisq(p, 3))
#' S_inv.true <- diag(D.true) %*% R.true %*% diag(D.true)
#' Z <- MASS::mvrnorm(n, rep(0, p), solve(S_inv.true))
#' S <- cov(Z)
#'
#' # Fit PCGLASSO
#' result <- pcglassoFast(S, lambda = 0.6, alpha = 0, verbose = 1)
pcglassoFast <- function(
    S, lambda, alpha,
    R0 = .default_R0(S),
    R0_inv = solve(R0),
    D0 = rep(1, nrow(S))/sqrt(diag(S)),
    max_iter = 1000, tolerance = 1e-3,
    solver_R = c("dual", "primal", "primal_dual", "dual2"),
    tol_R = 1e-8,
    max_iter_R = 20, max_iter_R_outer = 5000,
    tol_D = 1e-8,
    max_iter_D_newton = 5000, max_iter_D_ls = 100,
    diagonal_Newton = TRUE,
    verbose = 0,
    tol_QP = 1e-10,
    start_elapsed = proc.time()[["elapsed"]]) {
  force(start_elapsed)
  if (!is.numeric(start_elapsed) || length(start_elapsed) != 1L ||
      !is.null(dim(start_elapsed)) || !is.finite(start_elapsed) ||
      start_elapsed > proc.time()[["elapsed"]]) {
    stop("start_elapsed must be a finite elapsed-time reading at or before function entry.", call. = FALSE)
  }
  solver_R <- .normalize_solver_name(solver_R)
  solver_R <- match.arg(solver_R)
  if (!is.numeric(tolerance) || !is.null(dim(tolerance)) || !length(tolerance) ||
      any(!is.finite(tolerance)) || any(tolerance <= 0) || any(diff(tolerance) >= 0)) {
    stop("tolerance must contain finite positive numbers in strictly decreasing order.", call. = FALSE)
  }
  thresholds <- tolerance
  multiple_thresholds <- length(thresholds) > 1L
  tolerance <- thresholds[[length(thresholds)]]
  if (multiple_thresholds) {
    next_threshold <- 1L
    checkpoints <- list()
    checkpoint_index <- rep(NA_integer_, length(thresholds))
    stop_reason <- "max_iter was reached"
  }
  if (!is.numeric(tol_QP) || length(tol_QP) != 1L ||
      !is.finite(tol_QP) || tol_QP <= 0) {
    stop("tol_QP must be a finite, positive number.", call. = FALSE)
  }
  stopifnot(
    is.matrix(S),
    nrow(S) == ncol(S),
    all(is.finite(S)),
    is.finite(mean(diag(S))),
    mean(diag(S)) > 0)
  R0 <- tryCatch(
    R0,  # call promise
    error = function(e) {
      stop("Failed to compute R0 (default_R0 / user-supplied). ",
           "Likely: S not invertible even after jitter, or invalid values. ",
           "Original error: ", conditionMessage(e),
           call. = FALSE)
    }
  )
  stopifnot(
    !is.null(R0),
    is.numeric(lambda), lambda >= 0,
    is.numeric(alpha), alpha < 1,
    max_iter >= 1,
    is.matrix(R0), is.matrix(R0_inv),
    length(diagonal_Newton) == 1, is.logical(diagonal_Newton), !is.na(diagonal_Newton),
    all(diag(R0) == 1),
    nrow(R0_inv) == nrow(S),
    all(is.finite(R0)), all(is.finite(R0_inv)),
    verbose %in% 0:5 # can be TRUE (1) or FALSE (0)
  )
  p <- ncol(S)
  eig_S <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  min_eig <- eig_S[p]  # Smallest eigenvalue
  max_eig <- eig_S[1]  # Largest eigenvalue

  # Check for severely ill-conditioned or invalid covariance
  threshold_eig <- -0.00001 * max_eig
  if (min_eig < threshold_eig) {
    stop(
      "Input covariance matrix S has severely negative eigenvalue: ",
      round(min_eig, 4), "\n",
      "Largest eigenvalue: ", round(max_eig, 4), "\n",
      "This suggests S is not a valid covariance matrix.\n",
      "Possible causes:\n",
      "  1. S is not symmetric or numerically symmetric (use (S + t(S))/2)\n",
      "  2. S was computed from very small or highly dependent data\n",
      "  3. S contains numerical errors or was improperly constructed\n",
      "  4. Data matrix was not properly centered\n",
      "Consider: (a) checking your input data, (b) using a different estimator,\n",
      "         (c) or increasing sample size if n is small relative to p.",
      call. = FALSE
    )
  }
  # Small regularization for mild numerical issues (rare in practice)
  if (min_eig < 0) {
    S <- S + (-min_eig + 1e-10 * max_eig) * diag(p)
  }
  D <- D0 * sqrt(diag(S))
  R <- R0
  R_inv <- R0_inv
  R_dual_box <- NULL
  qp_diagnostics <- if (solver_R == "primal_dual") {
    list(calls = 0, iterations = 0, limit_hits = 0, unconverged = 0)
  } else NULL
  C <- cov2cor(S)
  full_time_D_optim <- 0
  D_iterations <- integer(0)
  R_iterations <- integer(0)
  digits_to_print <- max(0, -floor(log10(tolerance)))

  R_symetric <- (R + t(R))/2

  stop_loop <- FALSE
  if (solver_R == "dual2") {
    dual2_state <- dual2_init_cpp(C, R_symetric, D)
    F <- dual2_state$F
    objective_history <- .dual2_objective(dual2_state, R_symetric, D, lambda, alpha)
  } else {
    objective_history <- function_to_optimize(R, D, C, lambda, alpha)
  }
  if (verbose >= 2) {
    print(paste0("Iteration 0. Objective: ", round(objective_history, digits_to_print)))
  }

  tol_D_curr <- 0.1
  tol_R_curr <- 0.1
  times_tol_D_decrease <- 10
  times_tol_R_decrease <- 2
  while (!stop_loop && (length(objective_history)/2) < max_iter) {
    # D step
    if (verbose >= 5) {
      print("=== D step ===")
    }
    if (solver_R != "dual2") A <- C * R_symetric
    D_start_time <- proc.time()[["elapsed"]]
    if (solver_R == "dual2") {
      D_result <- dual2_d_cpp(C, F, R_symetric, dual2_state$factor, dual2_state$qdiag,
                              D, alpha, min(tol_D, 1e-9), max_iter_D_newton,
                              diagonal_Newton, max_iter_D_ls)
    } else {
      D_result <- DOptim(
        A = A, d0 = D, tol = tol_D_curr,
        max_newton_iter = max_iter_D_newton, max_ls_steps = max_iter_D_ls,
        alpha = alpha, diagonal_Newton = diagonal_Newton
      )
    }
    full_time_D_optim <- full_time_D_optim + (proc.time()[["elapsed"]] - D_start_time)
    proposed_objective <- if (solver_R == "dual2") {
      .dual2_objective(dual2_state, R_symetric, D_result$D, lambda, alpha, D_result$trace)
    } else {
      function_to_optimize(R_symetric, D_result$D, C, lambda, alpha)
    }
    if (verbose >= 2) {
      print(paste0("Iteration ", (length(objective_history) + 1)/2, ". Objective: ", round(proposed_objective, digits_to_print), ". Objective diff: ", round(proposed_objective - objective_history[length(objective_history)], digits_to_print), ", after ", D_result$iter, " iters of D optim"))
    }
    improvement_D <- proposed_objective - objective_history[length(objective_history)]
    improvement_R <- if (length(objective_history) >= 2) {
      objective_history[length(objective_history)] - objective_history[length(objective_history) - 1]
    } else { 0 }
    if (improvement_D < -5e-12) {
      stop("D optimization worsen the objective; this should not occur")
    }

    if (solver_R != "dual2" && improvement_D < improvement_R) {
      new_tol_D_curr <- max(tol_D, tol_D_curr / times_tol_D_decrease)
      if ((verbose >= 3) & (tol_D < tol_D_curr)) {
        message(paste0("Decreasing tol_D_curr to ", new_tol_D_curr))
      }
      tol_D_curr <- new_tol_D_curr
    }

    if (proposed_objective <= objective_history[length(objective_history)] - (tol_D * 2)) {
      stop_reason <- "the D step was rejected"
      break
    }
    D <- D_result$D
    objective_history <- c(objective_history, proposed_objective)

    # R step
    R_step <- switch(
      solver_R,
      "dual" = R_step_dual,
      "primal" = R_step_primal,
      "primal_dual" = R_step_primalDual
    )
    if (solver_R == "dual2") {
      dual2_state <- dual2_r_cpp(F, D, lambda, min(tol_R, 1e-10),
                                 max_iter_R_outer, max_iter_R, tol_QP)
      if (!dual2_state$converged) {
        stop("Dual2 exhausted its R sweeps at cycle ", length(objective_history) / 2,
             " (KKT residual ", signif(dual2_state$kkt, 4), ").", call. = FALSE)
      }
      R_result <- list(
        R = dual2_state$R, R_symetric = dual2_state$R, R_inv = dual2_state$R_inv,
        proposed_objective = .dual2_objective(dual2_state, dual2_state$R, D, lambda, alpha),
        iterations_done = dual2_state$sweeps
      )
      if (verbose >= 2) {
        message("Dual2 R step: objective ", round(R_result$proposed_objective, digits_to_print),
                " after ", dual2_state$sweeps, " sweeps.")
      }
    } else if (solver_R == "primal_dual") {
      R_result <- R_step(
        C, D, lambda, alpha, R, R_inv, tolerance, times_tol_R_decrease,
        tol_R, tol_R_curr, max_iter_R, max_iter_R_outer,
        objective_history[length(objective_history)], verbose,
        length(objective_history) / 2,
        R_dual_box_curr = R_dual_box,
        tol_QP = tol_QP
      )
    } else {
      R_result <- R_step(
        C, D, lambda, alpha, R, R_inv, tolerance, times_tol_R_decrease,
        tol_R, tol_R_curr, max_iter_R, max_iter_R_outer,
        objective_history[length(objective_history)], verbose,
        length(objective_history) / 2
      )
    }

    if (solver_R == "primal_dual" && !is.null(R_result$qp_diagnostics)) {
      for (name in names(qp_diagnostics)) {
        qp_diagnostics[[name]] <- qp_diagnostics[[name]] + R_result$qp_diagnostics[[name]]
      }
    }
    R_optimizaiton_improved_objective <-
      R_result$proposed_objective -
        objective_history[length(objective_history)] > -2 * tolerance
    if (
      !is.logical(R_optimizaiton_improved_objective) ||
        length(R_optimizaiton_improved_objective) != 1L ||
        is.na(R_optimizaiton_improved_objective)
    ) {
      stop(
        "Could not determine whether the R optimization improved the objective.",
        call. = FALSE
      )
    }
    if (!R_optimizaiton_improved_objective) {
      stop_reason <- "the R step was rejected"
      stop_loop <- TRUE
      if (verbose >= 1) {
        message("Ending optimization as objective worsen after the R optimizaiton.")
      }
      break
    }

    R <- R_result$R
    R_symetric <- R_result$R_symetric
    R_inv <- R_result$R_inv
    R_dual_box <- if (solver_R == "primal_dual") R_result$dual_box else NULL
    improvement_R <- R_result$proposed_objective - objective_history[length(objective_history)]
    objective_history <- c(objective_history, R_result$proposed_objective)
    cycle <- length(D_iterations) + 1L
    D_iterations[cycle] <- as.integer(D_result[["iterations_done"]])
    R_iterations[cycle] <- as.integer(R_result[["iterations_done"]])

    # decrease tol_R_curr
    if (solver_R != "dual2" && (improvement_R * 10 < improvement_D || improvement_D < tolerance)) {
      new_tol_R_curr <- max(tol_R_curr / times_tol_R_decrease, tol_R)
      if ((verbose >= 3) & (new_tol_R_curr < tol_R_curr)){
        message(paste0("Decreasing tol_R_curr to ", new_tol_R_curr))
      }
      tol_R_curr <- new_tol_R_curr
    }

    # loop
    history_length <- length(objective_history)
    cycle_improvement <- objective_history[history_length] - objective_history[history_length - 2L]
    stop_loop <- cycle_improvement < tolerance
    if (multiple_thresholds && cycle_improvement < thresholds[next_threshold]) {
      elapsed <- proc.time()[["elapsed"]] - start_elapsed
      index <- length(checkpoints) + 1L
      checkpoints[[index]] <- list(
        R = R, D = D, R_inv = R_inv, qp_diagnostics = qp_diagnostics,
        history_length = history_length, full_time_D_optim = full_time_D_optim,
        optimization_time = as.difftime(elapsed, units = "secs")
      )
      while (next_threshold <= length(thresholds) && cycle_improvement < thresholds[next_threshold]) {
        checkpoint_index[next_threshold] <- index
        next_threshold <- next_threshold + 1L
      }
    }
    if ((verbose >= 1) && stop_loop) {
      message(paste0("Ending optimization after ", floor(length(objective_history)/2), " iterations as objective improved less than a tolerance (", tolerance, ")"))
    }

    if ((verbose >= 1) && (length(objective_history)/2) >= max_iter) {
      message(paste0("Ending optimization as number of iterations reached max_iter (", max_iter, ")"))
    }
  }

  optimization_time <- as.difftime(proc.time()[["elapsed"]] - start_elapsed, units = "secs")

  if (verbose >= 1) {
    print(paste0("Optimization took ", round(optimization_time, 3), " ", attr(optimization_time, "units")))
  }

  if (!is.null(qp_diagnostics) && verbose >= 1 && qp_diagnostics$unconverged > 0) {
    message(qp_diagnostics$unconverged, " of ", qp_diagnostics$calls,
            " QP solves reached their iteration limit without meeting tol_QP (",
            tol_QP, "). See qp_diagnostics.")
  }
  if (!multiple_thresholds) {
    return(.pcglasso_fit_result(R, D, R_inv, S, objective_history, optimization_time,
                                full_time_D_optim, qp_diagnostics, tol_QP,
                                D_iterations, R_iterations, solver_R))
  }

  fits <- lapply(checkpoints, function(state) {
    cycles <- seq_len((state$history_length - 1L) %/% 2L)
    .pcglasso_fit_result(
      state$R, state$D, state$R_inv, S, objective_history[seq_len(state$history_length)],
      state$optimization_time, state$full_time_D_optim, state$qp_diagnostics, tol_QP,
      D_iterations[cycles], R_iterations[cycles], solver_R
    )
  })
  results <- fits[checkpoint_index]
  labels <- as.character(thresholds)
  if (anyDuplicated(labels)) labels <- sprintf("%.17g", thresholds)
  names(results) <- labels
  if (anyNA(checkpoint_index)) {
    warning("Tolerances not reached because ", stop_reason, ": ",
            paste(labels[is.na(checkpoint_index)], collapse = ", "), call. = FALSE)
  }
  results
}

.normalize_solver_name <- function(name) {
  name <- tolower(name)
  # These abbreviations selected the original dual solver before Dual2 was added.
  name[name %in% c("d", "du", "dua")] <- "dual"
  name
}

.dual2_objective <- function(state, R, D, lambda, alpha, trace = sum(state$qdiag)) {
  state$logdet + 2 * (1 - alpha) * sum(log(D)) - trace -
    2 * lambda * sum(abs(R[upper.tri(R)]))
}

.pcglasso_fit_result <- function(R, D, R_inv, S, objective_history, optimization_time,
                                full_time_D_optim, qp_diagnostics, tol_QP,
                                D_iterations, R_iterations, solver_R) {
  R <- (R + t(R))/2
  D <- as.vector(D)
  if (solver_R == "dual2") {
    # Remove roundoff in diag(R) while preserving the fitted precision and covariance.
    scale <- sqrt(diag(R))
    R <- cov2cor(R)
    D <- D * scale
    R_inv <- R_inv * tcrossprod(scale)
  }
  D <- D / sqrt(diag(S))
  if (is.null(R_inv)) {
    R_inv <- solve(R)
  }
  if (!is.null(qp_diagnostics)) {
    qp_diagnostics$tolerance <- tol_QP
    qp_diagnostics$all_converged <- qp_diagnostics$unconverged == 0
  }
  list(
    "Sinv" = R * (D %o% D),
    "S" = R_inv * ((1 / D) %o% (1 / D)),
    "R" = R,
    "D" = D,
    "R_inv" = R_inv,
    "n_iters" = floor(length(objective_history)/2),
    "objective" = objective_history,
    "optimization_time" = optimization_time,
    "qp_diagnostics" = qp_diagnostics,
    "full_time_D_optim" = full_time_D_optim,
    "D_iterations" = D_iterations,
    "R_iterations" = R_iterations
  )
}

R_step_dual <- function(C, D, lambda, alpha, R_curr, R_inv_curr, tolerance_full_optimization, times_tol_R_decrease, tol_R, tol_R_curr, max_iter_R, max_iter_R_outer, prev_objective, verbose, iteration_number) {
  digits_to_print <- max(0, -floor(log10(tolerance_full_optimization)))
  p <- dim(C)[1]
  planned_sweeps <- 100

  S_for_dual <- C * (D %o% D)
  # Allow for roundoff at the scale of S_for_dual, even when lambda is zero.
  roundoff_margin <- 8 * .Machine$double.eps * max(1, abs(S_for_dual))
  dual_constraint_limit <- 1.1 * lambda + roundoff_margin
  iterations_in_dual_done <- 0
  repeat {
    remaining_sweeps <- max_iter_R_outer - iterations_in_dual_done
    if (verbose >= 5) {
      print("=== R step ===")
      print(paste0("tol_R_curr = ", tol_R_curr))
      print(paste0("dual objective: ", round(determinant(R_inv_curr)$modulus - sum(diag(R_inv_curr)), digits_to_print)))
      print(paste0("lambda = ", round(lambda, 3), "; biggest err = ", round(max(abs(R_inv_curr - S_for_dual) - diag(diag(abs(R_inv_curr - S_for_dual)))), digits_to_print)))
    }

    resR <- ROptimDual(
      S = S_for_dual,
      R = R_curr,
      Rinv = R_inv_curr,
      lambda = lambda,
      tol = tol_R_curr,
      max_outer_iter = min(planned_sweeps, remaining_sweeps),
      max_inner_iter = planned_sweeps * p
    )

    has_nan <- c(R = any(is.nan(resR$R)), Rinv = any(is.nan(resR$Rinv)))
    if (any(has_nan)) {
      stop("ROptimDual returned NaN in ", paste(names(has_nan)[has_nan], collapse = " and "),
           " at D-R cycle ", iteration_number, ".", call. = FALSE)
    }
    iterations_in_dual_done <- iterations_in_dual_done + resR$outer.count
    if (verbose >= 5) {
      print("=== After R step ===")
      print(paste0("dual objective: ", round(determinant(resR$Rinv)$modulus - sum(diag(resR$Rinv)), digits_to_print)))
      print(paste0("lambda = ", round(lambda, digits_to_print), "; biggest err = ", round(max(abs(resR$Rinv - S_for_dual) - diag(diag(abs(resR$Rinv - S_for_dual)))), digits_to_print)))
    }
    proposed_objective <- function_to_optimize(resR$R_symetric, D, C, lambda, alpha)

    smallest_eigen_value <- eigen(resR$R_symetric, TRUE, TRUE)$values[p]
    R_positive_definite <- (smallest_eigen_value > 0)
    dual_constraint_error <- {
      error_matrix <- resR$Rinv - S_for_dual
      diag(error_matrix) <- 0 # dual constraint involve only off-diagonal
      max(abs(error_matrix))
    }
    dual_constraint_satisfied <- dual_constraint_error <= dual_constraint_limit
    objective_change <- proposed_objective - prev_objective
    objective_is_better <- objective_change > -0.1 * tolerance_full_optimization

    if (R_positive_definite & dual_constraint_satisfied & objective_is_better) {
      # no improvement is needed, we've converged
      if (verbose >= 2) {
        print(paste0("Iteration ", iteration_number, ". Objective: ", round(proposed_objective, digits_to_print), ". Objective diff: ", round(objective_change, digits_to_print), ", after ", iterations_in_dual_done, " iters of R optim"))
      }
      break
    }

    if (resR$outer.count == 0L) {
      stop("Dual R step failed its acceptance criteria after zero sweeps.", call. = FALSE)
    }

    if (verbose >= 4) {
      print(paste0(
        "Continue R optimization as ",
        if (!R_positive_definite) {
          paste0("R matrix was not positive definite (eigen value ", round(smallest_eigen_value, digits_to_print), ")")
        } else if (!dual_constraint_satisfied) {
          paste0("dual constraint was not satisfied (dual error ", signif(dual_constraint_error, 4), " vs limit = ", signif(dual_constraint_limit, 4), ")")
        } else {
          paste0("objective has not yet improved (objective = ", round(proposed_objective, digits_to_print), " prev objective = ", round(prev_objective, digits_to_print), ")")
        }))
    }

    if (iterations_in_dual_done >= max_iter_R_outer) {
      # reached the maximum number of dual iterations for the R optimization
      if (verbose >= 2) {
        print("Ending dual R optimization at max_iter_R_outer")
      }
      if (!R_positive_definite) {
        # fix R to be positive definite
        warning("R optimization resulted in non-positive definite matrix")
        desired_smallest_eigen_value <- 0.01
        x <- (1 - desired_smallest_eigen_value) / (1 - smallest_eigen_value)

        resR$R_symetric <- x * resR$R_symetric + diag(1 - x, p)
        resR$R <- resR$R_symetric
        resR$Rinv <- solve(resR$R_symetric)

        proposed_objective <- function_to_optimize(
          resR$R_symetric, D, C, lambda, alpha
        )
      }
      break
    }

    # decrease `tol_R_curr` every time.
    # This is better becouse the inner solver uses `tol_R_curr`
    # to set `thrLasso` which may be the problem here.
    new_tol_R_curr <- max(tol_R_curr / times_tol_R_decrease, tol_R)
    if ((verbose >= 1) & (new_tol_R_curr < tol_R_curr)){
      print(paste0("Decreasing internal tol_R_curr to ", new_tol_R_curr))
    }
    if (new_tol_R_curr == tol_R_curr && planned_sweeps < max_iter_R_outer) {
      planned_sweeps <- min(floor(planned_sweeps * 1.5), max_iter_R_outer)
      if (verbose >= 4) {
        print(paste0("Increasing planned R sweeps to ", planned_sweeps))
      }
    }
    tol_R_curr <- new_tol_R_curr

    R_curr <- resR$R
    R_inv_curr <- resR$Rinv
  }

  list(
    R = resR$R,
    R_symetric = resR$R_symetric,
    R_inv = resR$Rinv,
    proposed_objective = proposed_objective,
    iterations_done = iterations_in_dual_done
  )
}


R_step_primalDual <- function(C, D, lambda, alpha, R_curr, R_inv_curr, tolerance_full_optimization, times_tol_R_decrease, tol_R, tol_R_curr, max_iter_R, max_iter_R_outer, prev_objective, verbose, iteration_number, R_dual_box_curr = NULL, tol_QP = 1e-10) {
  digits_to_print <- max(0, -floor(log10(tolerance_full_optimization)))
  p <- dim(C)[1]

  S_for_primal_dual <- C * (D %o% D)
  max_iter_R_outer_curr <- 100

  iterations_in_dual_done <- 0
  qp_diagnostics <- list(calls = 0, iterations = 0, limit_hits = 0, unconverged = 0)

  repeat {
    max_iter_R_outer_curr <- min(max_iter_R_outer_curr, max_iter_R_outer - iterations_in_dual_done)
    if (verbose >= 5) {
      print("=== R step (Primal-Dual) ===")
      print(paste0("tol_R_curr = ", tol_R_curr))
      print(paste0("outer.Maxiter = ", max_iter_R_outer_curr))
    }

    resR <- ROptimPrimalDual(
      S = S_for_primal_dual,
      R = R_curr,
      U = R_dual_box_curr,
      lambda = lambda,
      outer.Maxiter = max_iter_R_outer_curr,
      outer.tol = tol_R_curr,
      qp.Maxiter = max_iter_R,
      qp.tol = tol_QP,
      obj.seq = FALSE,
      stopping.rule = "max",
      track.qp.time = FALSE
    )
    for (name in names(qp_diagnostics)) {
      qp_diagnostics[[name]] <- qp_diagnostics[[name]] + resR$qp_diagnostics[[name]]
    }

    if ((!is.null(resR$Rinv) && any(is.nan(resR$Rinv))) | any(is.nan(resR$R_symetric))) {
      warn("NaNs introduced in primal-dual calculations")
      return()
    }

    proposed_objective <- function_to_optimize(resR$R_symetric, D, C, lambda, alpha)
    iterations_in_dual_done <- iterations_in_dual_done + resR$outer.count

    if (verbose >= 5) {
      print("=== After R step (Primal-Dual) ===")
      print(paste0("objective: ", round(proposed_objective, digits_to_print)))
    }

    # Check if objective improved
    objective_change <- proposed_objective - prev_objective
    objective_is_better <- objective_change > -0.1 * tolerance_full_optimization

    # Check if R is positive definite
    smallest_eigen_value <- eigen(resR$R_symetric, TRUE, TRUE)$values[p]
    R_positive_definite <- (smallest_eigen_value > 0)

    if (objective_is_better & R_positive_definite) {
      # Success: objective improved and R is valid
      if (verbose >= 2) {
        print(paste0("Iteration ", iteration_number, ". Objective: ", round(proposed_objective, digits_to_print), ". Objective diff: ", round(objective_change, digits_to_print), ", after ", iterations_in_dual_done, " iters of R optim"))
      }
      break  # ← EXIT repeat loop
    }

    # Diagnose why continuing
    if (verbose >= 4) {
      print(paste0(
        "Continue R optimization as ",
        if (!objective_is_better) {
          paste0("objective has not yet improved (objective = ",
                 round(proposed_objective, digits_to_print),
                 " prev objective = ", round(prev_objective, digits_to_print), ")")
        } else {
          paste0("R matrix was not positive definite (eigen value ",
                 round(smallest_eigen_value, digits_to_print), ")")
        }))
    }

    # Check iteration limit
    if (iterations_in_dual_done >= max_iter_R_outer) {
      if (verbose >= 2) {
        print("Ending primal-dual R optimization at max_iter_R_outer")
      }

      if (!R_positive_definite) {
        # fix R to be positive definite
        warning("R optimization resulted in non-positive definite matrix")
        desired_smallest_eigen_value <- 0.01
        x <- (1 - desired_smallest_eigen_value) / (1 - smallest_eigen_value)

        resR$R_symetric <- x * resR$R_symetric + diag(1 - x, p)
        resR$R <- resR$R_symetric
        resR$Rinv <- NA

        proposed_objective <- function_to_optimize(
          resR$R_symetric, D, C, lambda, alpha
        )
      }
      break  # EXIT repeat loop
    }

    # tighten tolerance
    new_tol_R_curr <- max(tol_R_curr / times_tol_R_decrease, tol_R)
    if ((verbose >= 4) & (new_tol_R_curr < tol_R_curr)) {
      print(paste0("Decreasing tol_R_curr to ", new_tol_R_curr))
    }
    if (new_tol_R_curr == tol_R_curr) {
      new_max_iter_R_outer_curr <- min(
        floor(max_iter_R_outer_curr * 1.5),
        max_iter_R_outer - iterations_in_dual_done
      )
      if ((verbose >=4) & (new_max_iter_R_outer_curr > max_iter_R_outer_curr)) {
        print(paste0("Increasing max_iter_R_outer_curr to ", new_max_iter_R_outer_curr))
      }
      max_iter_R_outer_curr <- new_max_iter_R_outer_curr
    }
    tol_R_curr <- new_tol_R_curr

    # Update state & retry
    R_curr <- resR$R_symetric
    R_dual_box_curr <- resR$dual_box
  }

  list(
    R = resR$R_symetric,
    R_symetric = resR$R_symetric,
    R_inv = resR$Rinv,
    dual_box = resR$dual_box,
    proposed_objective = proposed_objective,
    iterations_done = iterations_in_dual_done,
    qp_diagnostics = qp_diagnostics
  )
}


#' Function that the `pcglassoFast()` is maximizing
#'
#' In `ROptimDual()`, this function is maximized with respect to `R`.
#' In `DOptim()`, this function is maximized with respect to `D`.
#'
#' \eqn{function\_to\_optimize(R, D) = log(det(R)) + (1-\alpha)log(det(D^2)) - tr(DCDR) - \lambda ||R||_{1,off}}
#' function, where \eqn{||R||_{1,off}} is only for off-diagonal elements.
function_to_optimize <- function(R, d, C, lambda, alpha) {
  stopifnot(all(diag(C) == 1))

  my_norm_1 <- function(my_matrix) {
    diag(my_matrix) <- 0 # no diagonal elements
    sum(abs(my_matrix))
  }

  log_det_R <- determinant(R)[["modulus"]]
  attributes(log_det_R) <- NULL
  log_det_R + (1 - alpha) * 2 * sum(log(d)) - trace_DCDR(d, C, R) - lambda * my_norm_1(R)
}

#' compute tr(DCDR) where D are diagonal matrices
trace_DCDR <- function(d, C, R) {
  sum(d * ((C * R) %*% d))
}
