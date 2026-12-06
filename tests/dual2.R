library(pcglassoFast)

# Both ends of this path have known solutions. The intermediate (non-diagonal)
# fit is also the warm start for the last fit, on the original covariance scale.
scales <- c(2, 1, 3, 0.7)
S <- toeplitz((-0.45)^(0:3)) * tcrossprod(scales)
lambdas <- c(1, 0.15, 0)
path <- pcglassoPath(S, alpha = 0, lambdas = lambdas, tolerance = 1e-10,
                     solver_R = "Dual2")
stopifnot(
  identical(path$lambdas, lambdas),
  max(abs(path$W_path[[1]] - diag(1 / diag(S)))) < 1e-5,
  max(abs(path$W_path[[3]] - solve(S))) < 1e-4
)

# Checkpoints correspond to the first complete D-R cycle below each threshold.
thresholds <- c(1, 1e-3, 1e-8)
fits <- pcglassoFast(S, lambda = 0.15, alpha = 0.1, R0 = diag(4),
                     tolerance = thresholds, solver_R = "Dual2")
reference <- pcglassoFast(S, lambda = 0.15, alpha = 0.1, R0 = diag(4),
                          tolerance = 1e-8, solver_R = "primal")
strict <- fits[[length(fits)]]
cycle_gain <- diff(strict$objective[seq(1, length(strict$objective), by = 2)])
stopifnot(
  identical(as.numeric(names(fits)), thresholds),
  max(abs(strict$Sinv - reference$Sinv)) < 1e-3,
  max(abs(strict$R_inv %*% strict$R - diag(4))) < 1e-6
)
for (i in seq_along(fits)) {
  cycle <- which(cycle_gain < thresholds[i])[1]
  stopifnot(fits[[i]]$n_iters == cycle, length(fits[[i]]$D_iterations) == cycle,
            length(fits[[i]]$R_iterations) == cycle)
}

# Equicorrelation case that breaks the original Dual. Near the optimum the
# off-diagonal entries approach -1/(p-1) and the objective is about 675.13564.
p <- 32L
S <- matrix(1 - 1e-10, p, p)
diag(S) <- 1
hard <- pcglassoFast(S, lambda = 0.1, alpha = 0, R0 = diag(p), D0 = rep(1, p),
                     max_iter = 40L, tolerance = 1e-8, solver_R = "Dual2")
stopifnot(
  max(abs(diag(hard$R) - 1)) < 1e-12,
  max(abs(hard$R[upper.tri(hard$R)] + 1 / (p - 1))) < 1e-5,
  max(abs(hard$D / 98425 - 1)) < 1e-3,
  abs(tail(hard$objective, 1) - 675.13564) < 1e-3
)
