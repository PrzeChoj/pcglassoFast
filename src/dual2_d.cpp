#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>

// [[Rcpp::depends(RcppArmadillo)]]

namespace {

struct Quadratic {
  double value;
  arma::vec gradient_half;
};

// With A = C * R (elementwise), evaluate d' A d and A d. The R step
// already computed diag(d_ref) A d_ref accurately. Factorize only the
// change from a multiple of that reference scale to avoid cancellation.
Quadratic evaluate_d(const arma::vec& d, const arma::vec& reference,
                     const arma::vec& qdiag, const arma::mat& F,
                     const arma::mat& factor) {
  const double scale = arma::mean(d / reference);
  const arma::vec change = d - scale * reference;
  const arma::vec prior = qdiag / reference;
  Quadratic result = {scale * scale * arma::accu(qdiag), scale * prior};
  if (arma::any(change != 0.0)) {
    const arma::mat delta = factor.t() * (F.each_col() % change);
    result.value += 2.0 * scale * arma::dot(change, prior) +
      arma::accu(arma::square(delta));
    result.gradient_half += arma::sum((factor * delta) % F, 1);
  }
  return result;
}

}

// [[Rcpp::export]]
Rcpp::List dual2_init_cpp(const arma::mat& C, const arma::mat& R,
                          const arma::vec& d) {
  arma::mat F, factor;
  if (!arma::chol(F, C, "lower")) {
    // Sample covariances can be singular. Retain the null space and only
    // truncate negative eigenvalues within the eigensolver's roundoff.
    arma::vec eigenvalues;
    arma::mat eigenvectors;
    if (!arma::eig_sym(eigenvalues, eigenvectors, C))
      Rcpp::stop("Dual2 could not factor the correlation matrix.");
    const double roundoff = std::numeric_limits<double>::epsilon() *
      C.n_rows * std::max(1.0, eigenvalues.max());
    if (eigenvalues.min() < -roundoff)
      Rcpp::stop("Dual2 requires a positive semidefinite correlation matrix.");
    eigenvalues.transform([](double x) { return std::sqrt(std::max(0.0, x)); });
    F = eigenvectors.each_row() % eigenvalues.t();
  }
  if (!arma::chol(factor, R, "lower"))
    Rcpp::stop("Dual2 requires a positive definite R0.");
  if (!d.is_finite() || arma::any(d <= 0))
    Rcpp::stop("Dual2 requires positive finite D0.");
  const arma::mat scaled_F = F.each_col() % d;
  const arma::mat projection = factor.t() * scaled_F;
  const arma::vec qdiag = arma::sum((factor * projection) % scaled_F, 1);
  const double logdet = 2.0 * arma::accu(arma::log(factor.diag()));
  return Rcpp::List::create(Rcpp::_["F"] = F, Rcpp::_["factor"] = factor,
                            Rcpp::_["qdiag"] = qdiag, Rcpp::_["logdet"] = logdet);
}

// [[Rcpp::export]]
Rcpp::List dual2_d_cpp(const arma::mat& C, const arma::mat& F, const arma::mat& R,
                       const arma::mat& factor, const arma::vec& qdiag,
                       const arma::vec& d, double alpha, double tolerance,
                       int max_iter, bool diagonal_newton, int max_ls = 60) {
  if (max_iter < 1 || max_ls < 1 || !std::isfinite(tolerance) || tolerance <= 0)
    Rcpp::stop("Dual2 requires positive D iteration limits and tolerance.");
  const double b = 1.0 - alpha;
  const double initial_trace = arma::accu(qdiag);
  if (!std::isfinite(initial_trace) || initial_trace <= 0)
    Rcpp::stop("Dual2 could not compute a positive trace for the D step.");

  // The maximum along the ray through the incoming d has a closed form.
  arma::vec next = d * std::sqrt(d.n_elem * b / initial_trace);
  Quadratic q = evaluate_d(next, d, qdiag, F, factor);
  arma::mat A;
  if (!diagonal_newton) A = C % R;
  int iterations = 0;
  while (iterations < max_iter) {
    Rcpp::checkUserInterrupt();
    const arma::vec gradient = b / next - q.gradient_half;
    if (arma::max(arma::abs(gradient % next)) < tolerance) break;
    const arma::vec curvature = b / arma::square(next);
    arma::vec step;
    if (diagonal_newton) {
      step = gradient / (C.diag() % R.diag() + curvature);
    } else {
      arma::mat hessian = A;
      hessian.diag() += curvature;
      if (!arma::solve(step, hessian, gradient,
                       arma::solve_opts::likely_sympd + arma::solve_opts::no_approx))
        Rcpp::stop("Dual2 could not solve the D Newton system.");
    }

    const arma::vec relative_step = step / next;
    const double smallest = relative_step.min();
    double length = smallest < 0 ? std::min(1.0, -0.99 / smallest) : 1.0;
    const arma::mat projected = factor.t() * (F.each_col() % step);
    const double quadratic = arma::accu(arma::square(projected));
    const double linear = arma::dot(step, q.gradient_half);
    double gain = 0;
    for (int line = 0; line < max_ls; ++line) {
      const double log_gain = arma::accu(arma::log1p(length * relative_step));
      gain = 2.0 * (b * log_gain - length * linear) - length * length * quadratic;
      if (gain > 0) break;
      length *= 0.5;
    }
    if (!std::isfinite(gain))
      Rcpp::stop("Dual2 obtained a non-finite gain in the D line search.");
    if (gain <= 0 || arma::all(next + length * step == next)) break;
    next += length * step;
    q = evaluate_d(next, d, qdiag, F, factor);
    ++iterations;
    if (gain < 4.0 * std::numeric_limits<double>::epsilon() * d.n_elem) break;
  }
  if (!std::isfinite(q.value) || q.value <= 0 || !next.is_finite())
    Rcpp::stop("Dual2 obtained a non-finite D step or invalid trace.");
  if (iterations == max_iter &&
      arma::max(arma::abs(b - q.gradient_half % next)) >= tolerance)
    Rcpp::warning("Dual2 reached max_iter_D_newton in the D step.");
  return Rcpp::List::create(Rcpp::_["D"] = next, Rcpp::_["trace"] = q.value,
                            Rcpp::_["iterations_done"] = iterations);
}
