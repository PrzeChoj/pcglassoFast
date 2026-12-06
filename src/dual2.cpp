#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

// [[Rcpp::depends(RcppArmadillo)]]

namespace {

// With A = Q diag(s) V', T = diag(1 / sqrt(1+s^2)) Q' keeps the
// large term A A' separate from the bounded correction to each column.
struct Frame {
  arma::mat T;
  arma::vec base;
  arma::vec rhs;
  double log_scale;

  Frame(const arma::mat& A, const arma::vec* v = nullptr) {
    arma::mat Q, V;
    arma::vec s;
    if (!arma::svd_econ(Q, s, V, A, "both", "dc")) {
      Rcpp::stop("Dual2 could not factor the scaled data matrix.");
    }
    arma::vec scale = s;
    scale.transform([](double x) { return std::hypot(1.0, x); });
    T = Q.t();
    T.each_col() /= scale;
    const arma::vec scaled = s / scale;
    base = arma::square(scaled);
    log_scale = arma::sum(arma::log(scale));
    if (v) rhs = scaled % (V.t() * *v);
  }
};

struct InverseFactors {
  arma::mat L, B;

  InverseFactors(const Frame& frame, const arma::mat& U) {
    arma::mat G = frame.T * U * frame.T.t();
    G.diag() += frame.base;
    if (!arma::chol(L, 0.5 * (G + G.t()), "lower")) {
      Rcpp::stop("Dual2 lost positive definiteness in its transformed dual matrix.");
    }
    B = arma::solve(arma::trimatl(L), frame.T, arma::solve_opts::fast);
  }
};

double clip(double x, double bound) {
  return std::max(-bound, std::min(bound, x));
}

// Minimize u' P u / 2 + g' u on the box. Coordinate minimization identifies
// active bounds. A Newton step on the remaining coordinates solves that face
// exactly or stops at its first bound. P is a Gram matrix.
arma::vec box_column(const arma::mat& P, const arma::vec& g, arma::vec u,
                     double bound, double tolerance, int max_qp, arma::uword column) {
  if (bound == 0) return arma::zeros<arma::vec>(u.n_elem);
  const arma::vec shift = bound * arma::sum(P, 1);
  if (arma::all(g - shift >= 0)) return u.fill(-bound);
  if (arma::all(g + shift <= 0)) return u.fill(bound);

  const arma::vec diagonal = P.diag();
  for (int iter = 0; iter < max_qp; ++iter) {
    arma::vec grad = g + P * u;
    for (arma::uword i = 0; i < u.n_elem; ++i) {
      const double next = clip(u(i) - grad(i) / diagonal(i), bound);
      const double delta = next - u(i);
      if (delta != 0) {
        u(i) = next;
        grad += delta * P.col(i);
      }
    }

    grad = g + P * u;
    if (arma::norm(u - arma::clamp(u - grad / diagonal, -bound, bound), "inf")
        <= tolerance) return u;

    const arma::uvec free = arma::find(arma::abs(u) < bound);
    if (free.is_empty()) continue;
    arma::vec step;
    if (!arma::solve(step, P.submat(free, free), -grad.elem(free),
                     arma::solve_opts::likely_sympd + arma::solve_opts::no_approx)) continue;
    double length = 1.0;
    for (arma::uword k = 0; k < free.n_elem; ++k) {
      if (step(k) > 0) length = std::min(length, (bound - u(free(k))) / step(k));
      if (step(k) < 0) length = std::min(length, (-bound - u(free(k))) / step(k));
    }
    u.elem(free) = arma::clamp(u.elem(free) + length * step, -bound, bound);
    grad = g + P * u;
    if (arma::norm(u - arma::clamp(u - grad / diagonal, -bound, bound), "inf")
        <= tolerance) return u;
  }
  const arma::vec grad = g + P * u;
  const double residual = arma::norm(u - arma::clamp(u - grad / diagonal, -bound, bound), "inf");
  Rcpp::stop("Dual2 column %d QP reached %d iterations (KKT residual %.4g).",
             static_cast<int>(column + 1), max_qp, residual);
}

double kkt_residual(const arma::mat& X, const arma::mat& U, double lambda) {
  if (!X.is_finite() || !U.is_finite())
    Rcpp::stop("Dual2 cannot evaluate the KKT residual on a non-finite matrix.");
  double residual = arma::norm(X.diag() - 1.0, "inf");
  for (arma::uword j = 0; j < X.n_cols; ++j) {
    for (arma::uword i = 0; i < j; ++i) {
      const double u = U(i, j);
      residual = std::max(residual, std::abs(clip(u + X(i, j), lambda) - u));
    }
  }
  return residual;
}

} // namespace

// [[Rcpp::export]]
Rcpp::List dual2_r_cpp(const arma::mat& F, const arma::vec& d, double lambda,
                       double tolerance, int max_sweeps, int max_qp, double qp_tolerance) {
  const arma::uword p = d.n_elem;
  if (p == 0 || F.n_rows != p || F.n_cols != p || !F.is_finite() ||
      !d.is_finite() || arma::any(d <= 0) || !std::isfinite(lambda) || lambda < 0 ||
      !std::isfinite(tolerance) || tolerance <= 0 || !std::isfinite(qp_tolerance) ||
      qp_tolerance <= 0 || max_sweeps < 1 || max_qp < 1) {
    Rcpp::stop("Invalid Dual2 R-step input.");
  }

  const arma::mat A = F.each_col() % d;
  const arma::mat H = A * A.t();
  if (!H.is_finite()) Rcpp::stop("Dual2 overflowed while scaling the covariance.");
  if (!H.is_finite()) Rcpp::stop("Dual2 obtained a non-finite scaled covariance.");
  // R = I is the exact solution whenever all off-diagonal entries of H
  // already lie within the box; this includes p = 1 and diagonal inputs.
  arma::mat off = H;
  off.diag().zeros();
  if (arma::abs(off).max() <= lambda) {
    const arma::mat I = arma::eye(p, p);
    return Rcpp::List::create(Rcpp::_["R"] = I, Rcpp::_["R_inv"] = I,
                              Rcpp::_["factor"] = I, Rcpp::_["qdiag"] = arma::vec(H.diag()),
                              Rcpp::_["logdet"] = 0.0, Rcpp::_["sweeps"] = 1,
                              Rcpp::_["converged"] = true, Rcpp::_["kkt"] = 0.0);
  }

  const Frame full(A);
  std::vector<Frame> columns;
  std::vector<arma::uvec> indices;
  columns.reserve(p);
  indices.reserve(p);
  for (arma::uword j = 0; j < p; ++j) {
    Rcpp::checkUserInterrupt();
    arma::uvec keep = arma::regspace<arma::uvec>(0, p - 1);
    keep.shed_row(j);
    const arma::vec v = A.row(j).t();
    columns.emplace_back(A.rows(keep), &v);
    indices.push_back(std::move(keep));
  }

  arma::mat U = arma::eye(p, p);
  const double qp_tol = std::min(qp_tolerance,
                                 std::max(8 * std::numeric_limits<double>::epsilon(),
                                          std::min(1e-12, 0.1 * tolerance)));
  for (int sweep = 1; sweep <= max_sweeps; ++sweep) {
    for (arma::uword j = 0; j < p; ++j) {
      Rcpp::checkUserInterrupt();
      const arma::uvec& keep = indices[j];
      const arma::uvec col = {j};
      const arma::mat Ublock = U.submat(keep, keep);
      const InverseFactors z(columns[j], Ublock);
      const arma::vec y = arma::solve(arma::trimatl(z.L), columns[j].rhs, arma::solve_opts::fast);
      const arma::vec u = box_column(z.B.t() * z.B, z.B.t() * y, U.submat(keep, col),
                                     lambda, qp_tol, max_qp, j);
      const arma::vec beta = z.B.t() * (y + z.B * u);
      const arma::vec residual = A.row(j).t() - A.rows(keep).t() * beta;
      // Set the Schur complement to one without subtracting two terms
      // of the size of H(j,j), which can be many orders larger than U.
      U(j, j) = 1.0 - arma::dot(residual, residual) + 2.0 * arma::dot(u, beta)
        - arma::dot(beta, Ublock * beta);
      U.submat(keep, col) = u;
      U.submat(col, keep) = u.t();
    }

    InverseFactors z(full, U);
    arma::mat X = z.B.t() * z.B;
    double kkt = kkt_residual(X, U, lambda);
    if (kkt <= tolerance) {
      // Polish the free diagonal with Jacobian -(X o X). Retain the raw
      // factors here so the next D step can evaluate its quadratic stably.
      for (int i = 0; i < 6 && arma::norm(X.diag() - 1.0, "inf") > 2e-15; ++i) {
        U.diag() += arma::solve(X % X, X.diag() - 1.0,
                                arma::solve_opts::likely_sympd + arma::solve_opts::no_approx);
        z = InverseFactors(full, U);
        X = z.B.t() * z.B;
      }
      kkt = kkt_residual(X, U, lambda);
    }
    if (kkt <= tolerance || sweep == max_sweeps) {
      return Rcpp::List::create(Rcpp::_["R"] = X, Rcpp::_["R_inv"] = H + U,
                                Rcpp::_["factor"] = z.B.t(),
                                Rcpp::_["qdiag"] = 1.0 - arma::sum(X % U, 1),
                                Rcpp::_["logdet"] = -2.0 * (full.log_scale + arma::sum(arma::log(z.L.diag()))),
                                Rcpp::_["sweeps"] = sweep, Rcpp::_["converged"] = kkt <= tolerance,
                                Rcpp::_["kkt"] = kkt);
    }
  }
  Rcpp::stop("Invalid Dual2 sweep limit.");
}
