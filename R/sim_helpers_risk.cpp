// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::depends(RcppNumerical)]]
// [[Rcpp::depends(BH)]]

#include <RcppArmadillo.h>
#include <Rcpp.h>
#include <RcppNumerical.h>
#include <boost/math/quadrature/gauss_kronrod.hpp>

using namespace Eigen;
using namespace Rcpp;
using namespace Numer;
using namespace arma;

// [[Rcpp::export]]
/* ****************************************
 *      BOCK ESTIMATOR RISK FUNCTION      *
 *.************************************** */
double calc_bock_risk(const arma::vec& mu, const arma::mat& Sigma) {
  int K = mu.n_elem;
  double trSigma = arma::trace(Sigma);
  arma::vec eigval;
  arma::mat eigvec;
  arma::eig_sym(eigval, eigvec, Sigma);
  double p_tilde = trSigma / eigval.max();
  double effect_scaled = as_scalar(mu.t() * arma::solve(Sigma, mu));

  // Define the integrand function
  auto integrand = [&](double t) -> double {
    double denom = (1 + 2 * t);
    return std::pow(denom, -K / 2.0) * std::exp(-t / denom * effect_scaled) *
      ((p_tilde + 2) * t * (trSigma / denom + as_scalar(mu.t() * mu) / (denom * denom)) - 2 * trSigma);
  };

  // Perform numerical integration using Gauss-Kronrod quadrature
  double integral_val = boost::math::quadrature::gauss_kronrod<double, 15>::integrate(integrand, 0.0, std::numeric_limits<double>::infinity());

  // Compute final value
  double val = (1.0 / K) * (trSigma + (p_tilde - 2) * integral_val);

  return val;
}

/* ********************************************
 *      SURE MIN ESTIMATOR RISK FUNCTION      *
 *.****************************************** */

// Integrand for Stein-minimizing shrinker risk
class Integrand_delta_s : public Func {
private:
  const double trSigma;
  const mat A;      // Sigma^T Sigma
  const mat B;      // Sigma
  const mat V;      // eigenvectors of B
  const vec evals;  // eigenvalues of B
  const vec xi;     // Sigma^{-1/2} tau_hat
  const int K;
  const double xi_norm2;

public:
  Integrand_delta_s(double trSigma_,
                    const mat& A_,
                    const mat& B_,
                    const mat& V_,
                    const vec& evals_,
                    const vec& xi_)
    : trSigma(trSigma_), A(A_), B(B_), V(V_), evals(evals_), xi(xi_),
      K(xi_.n_elem), xi_norm2(dot(xi_, xi_)) {}

  double operator()(const double& t) const {
    // term = I + 2 t B
    mat term = eye<mat>(K, K) + 2.0 * t * B;

    // f(t) = det(term)^(-1/2) computed stably via log_det
    double sign = 0.0, logdet = 0.0;
    log_det(logdet, sign, term);
    // For SPD term, sign should be +1; if not, return 0 to avoid NaNs
    if (sign <= 0.0) return 0.0;
    double f_t = std::exp(-0.5 * logdet);

    // g(t) = exp( 0.5 * xi' term^{-1} xi - 0.5 * xi'xi )
    // Compute xi' term^{-1} xi without forming inv(term)
    vec sol = solve(term, xi);              // term * sol = xi
    double quad = dot(xi, sol);
    double g_t = std::exp(0.5 * quad - 0.5 * xi_norm2);

    // L(t) = ( V * sqrt(I + 2 t D) * V' )^{-1}
    //      = V * diag(1/sqrt(1 + 2 t evals)) * V'
    vec inv_sqrt = 1.0 / sqrt(1.0 + 2.0 * t * evals);
    mat L = V * diagmat(inv_sqrt) * V.t();

    // R = L' A L (but L is symmetric here)
    mat R = L * A * L;

    // xi_tilde = L' xi = L xi
    vec xi_tilde = L * xi;

    double h_t = trace(R) + as_scalar(xi_tilde.t() * R * xi_tilde);

    // integrand: 4 f g h t - trSigma f g
    return 4.0 * f_t * g_t * h_t * t - trSigma * f_t * g_t;
  }
};

// [[Rcpp::depends(RcppArmadillo, RcppNumerical)]]
// [[Rcpp::export]]
double calc_stein_min_risk(const arma::vec& tau_hat,
                           const arma::mat& Sigma_hat) {

  const int K = tau_hat.n_elem;

  // xi = Sigma^{-1/2} tau_hat
  // (Sigma_hat should be SPD; sqrtmat_sympd requires symmetric PD)
  mat Sigma_sqrt = sqrtmat_sympd(Sigma_hat);
  vec xi = solve(Sigma_sqrt, tau_hat); // Sigma_sqrt * xi = tau_hat

  // A = Sigma^T Sigma, B = Sigma, trSigma
  mat A = Sigma_hat.t() * Sigma_hat;
  mat B = Sigma_hat;
  double trSigma = trace(Sigma_hat);

  // Eigen decomposition of symmetric B
  vec evals;
  mat V;
  eig_sym(evals, V, B); // evals ascending

  // Integrate from 0 to Inf
  Integrand_delta_s integrand(trSigma, A, B, V, evals, xi);

  double err_est = NA_REAL;
  int err_code = 0;
  double integral = integrate(integrand,
                              0.0,
                              std::numeric_limits<double>::infinity(),
                              err_est,
                              err_code);

  // Match your R return: (1/K) * (trSigma + trSigma * integral)
  return (1.0 / static_cast<double>(K)) * (trSigma + trSigma * integral);
}

/* ********************************************
 *      DIMMERY ESTIMATOR RISK FUNCTION       *
 *.****************************************** */

// f(t) = det(I + 2 t B)^(-1/2)
double f(double t, const mat& B, int K) {
  mat M = eye(K, K) + 2.0 * t * B;

  double sign = 0.0;
  double logdet = 0.0;
  log_det(logdet, sign, M);          // stable log(det(M))
  // For SPD M, sign should be +1. If it's not, something is wrong numerically.
  return std::exp(-0.5 * logdet);
}

// g(t) = exp( 0.5 * xi^T (I + 2 t B)^{-1} xi - 0.5 * xi^T xi )
double g(double t, const vec& xi, const mat& B, int K) {
  mat M = eye(K, K) + 2.0 * t * B;

  // compute q = xi^T M^{-1} xi without forming inv(M)
  vec z = solve(M, xi);
  double quad = dot(xi, z);

  return std::exp(0.5 * (quad - dot(xi, xi)));
}

// h(t) matches R:
// L = solve( V %*% sqrt(diag(K) + 2 t D) %*% t(V) )
// where D is diagonal matrix of eigenvalues; equivalently:
// S = V diag(sqrt(1 + 2 t * D)) V^T, L = inv(S)
double h(double t, const mat& A, const mat& V, const vec& D, const vec& xi, int K) {
  vec s = sqrt(1.0 + 2.0 * t * D);          // elementwise; length K
  mat S = V * diagmat(s) * V.t();           // V diag(s) V^T

  // L = inv(S) but more stable:
  mat L = solve(S, eye(K, K));

  mat R = L.t() * A * L;
  vec xi_tilde = L.t() * xi;

  return trace(R) + as_scalar(xi_tilde.t() * R * xi_tilde);
}

// Integrand class
class Integrand : public Func {
private:
  int K;
  mat B, A_1, A_2, V;
  vec xi, D;
  double sum_diagSigmaSq;

public:
  Integrand(int K_, const mat& B_, const mat& A_1_, const mat& A_2_,
            const mat& V_, const vec& xi_, const vec& D_, double sum_diagSigmaSq_)
    : K(K_), B(B_), A_1(A_1_), A_2(A_2_), V(V_), xi(xi_), D(D_), sum_diagSigmaSq(sum_diagSigmaSq_) {}

  double operator()(const double& t) const {
    double fg = f(t, B, K) * g(t, xi, B, K);
    return (K - 2.0) * (K - 2.0) * fg * h(t, A_1, V, D, xi, K) * t
    + 4.0 * (K - 2.0) * fg * h(t, A_2, V, D, xi, K) * t
    - 2.0 * (K - 2.0) * sum_diagSigmaSq * fg;
  }
};

// [[Rcpp::export]]
double calc_dimmery_risk(const vec& tau_hat, const mat& Sigma_hat) {

  mat sigmaRoot = sqrtmat_sympd(Sigma_hat);
  vec xi = solve(sigmaRoot, tau_hat);
  int K = xi.n_elem;

  mat diagSigma = diagmat(Sigma_hat);                 // diag(diag(Sigma_hat))
  mat A_1 = sigmaRoot * (diagSigma * diagSigma) * sigmaRoot;
  mat A_2 = sigmaRoot * (diagSigma * Sigma_hat) * sigmaRoot;

  double trSigma   = trace(diagSigma);
  double trSigmaSq = trace(diagSigma * diagSigma);    // sum(diagSigma^2) in R

  // CRITICAL FIX: symmetric eigendecomposition (matches R's eigen() for symmetric matrices)
  vec D;
  mat V;
  eig_sym(D, V, Sigma_hat);

  Integrand integrand(K, Sigma_hat, A_1, A_2, V, xi, D, trSigmaSq);

  double err_est = NA_REAL;
  int err_code = 0;

  double integral_value = integrate(integrand, 0.0, INFINITY, err_est, err_code);

  return (1.0 / K) * (trSigma + integral_value);
}

/* ****************************************
 *    FAST BOCK ESTIMATOR RISK FUNCTION   *
 *.************************************** */

// [[Rcpp::export]]
double calc_bock_risk_fast(const arma::vec& mu, const arma::mat& Sigma) {
  int K = mu.n_elem;
  double trSigma = arma::trace(Sigma);
  arma::vec eigval;
  arma::mat eigvec;
  arma::eig_sym(eigval, eigvec, Sigma);
  double p_tilde = trSigma / eigval.max();
  double effect_scaled = as_scalar(mu.t() * arma::solve(Sigma, mu));
  double mu_norm2 = as_scalar(mu.t() * mu);

  auto integrand = [&](double t) -> double {
    double denom = (1 + 2 * t);
    return std::pow(denom, -K / 2.0) * std::exp(-t / denom * effect_scaled) *
      ((p_tilde + 2) * t * (trSigma / denom + mu_norm2 / (denom * denom)) - 2 * trSigma);
  };

  double integral_val = boost::math::quadrature::gauss_kronrod<double, 15>::integrate(integrand, 0.0, std::numeric_limits<double>::infinity());
  return (1.0 / K) * (trSigma + (p_tilde - 2) * integral_val);
}

/* ************************************************
 *    FAST SURE MIN ESTIMATOR RISK FUNCTION       *
 *.********************************************** */

class Integrand_delta_s_fast : public Func {
private:
  const double trSigma;
  const vec evals;
  const vec xi_eig;
  const int K;
  const double xi_norm2;

public:
  Integrand_delta_s_fast(double trSigma_,
                         const vec& evals_,
                         const vec& xi_)
    : trSigma(trSigma_), evals(evals_), xi_eig(xi_),
      K(xi_.n_elem), xi_norm2(dot(xi_, xi_)) {}

  double operator()(const double& t) const {
    vec denom = 1.0 + 2.0 * t * evals;
    double f_t = std::exp(-0.5 * sum(log(denom)));

    double quad = sum(square(xi_eig) / denom);
    double g_t = std::exp(0.5 * quad - 0.5 * xi_norm2);

    vec inv_sqrt = 1.0 / sqrt(denom);
    vec evals_sq = square(evals);
    double trace_term = sum(square(inv_sqrt) % evals_sq);
    vec quad_weights = square(inv_sqrt) % xi_eig;
    double quad_term = sum(square(quad_weights) % evals_sq);
    double h_t = trace_term + quad_term;
    return 4.0 * f_t * g_t * h_t * t - trSigma * f_t * g_t;
  }
};

// [[Rcpp::export]]
double calc_stein_min_risk_fast(const arma::vec& tau_hat,
                                const arma::mat& Sigma_hat) {

  const int K = tau_hat.n_elem;

  mat Sigma_sqrt = sqrtmat_sympd(Sigma_hat);
  vec xi = solve(Sigma_sqrt, tau_hat);

  double trSigma = trace(Sigma_hat);

  vec evals;
  mat V;
  eig_sym(evals, V, Sigma_hat);
  vec xi_eig = V.t() * xi;

  Integrand_delta_s_fast integrand(trSigma, evals, xi_eig);

  double err_est = NA_REAL;
  int err_code = 0;
  double integral = integrate(integrand,
                              0.0,
                              std::numeric_limits<double>::infinity(),
                              err_est,
                              err_code);

  return (1.0 / static_cast<double>(K)) * (trSigma + trSigma * integral);
}

/* ********************************************
 *    FAST DIMMERY ESTIMATOR RISK FUNCTION    *
 *.****************************************** */

double f_fast(double t, const vec& D) {
  return std::exp(-0.5 * sum(log(1.0 + 2.0 * t * D)));
}

double g_fast(double t, const vec& xi, const vec& xi_eig, const vec& D) {
  vec denom = 1.0 + 2.0 * t * D;
  double quad = sum(square(xi_eig) / denom);
  return std::exp(0.5 * (quad - dot(xi, xi)));
}

double h_fast(double t, const mat& A_eig, const vec& D, const vec& xi_eig) {
  vec inv_s = 1.0 / sqrt(1.0 + 2.0 * t * D);
  double trace_term = sum(square(inv_s) % A_eig.diag());
  vec quad_weights = square(inv_s) % xi_eig;
  double quad_term = as_scalar(quad_weights.t() * A_eig * quad_weights);

  return trace_term + quad_term;
}

class Integrand_fast : public Func {
private:
  int K;
  mat A_1_eig, A_2_eig;
  vec xi, xi_eig, D;
  double sum_diagSigmaSq;

public:
  Integrand_fast(int K_,
                 const mat& A_1_eig_,
                 const mat& A_2_eig_,
                 const vec& xi_,
                 const vec& xi_eig_,
                 const vec& D_,
                 double sum_diagSigmaSq_)
    : K(K_), A_1_eig(A_1_eig_), A_2_eig(A_2_eig_), xi(xi_),
      xi_eig(xi_eig_), D(D_), sum_diagSigmaSq(sum_diagSigmaSq_) {}

  double operator()(const double& t) const {
    double fg = f_fast(t, D) * g_fast(t, xi, xi_eig, D);
    return (K - 2.0) * (K - 2.0) * fg * h_fast(t, A_1_eig, D, xi_eig) * t
    + 4.0 * (K - 2.0) * fg * h_fast(t, A_2_eig, D, xi_eig) * t
    - 2.0 * (K - 2.0) * sum_diagSigmaSq * fg;
  }
};

// [[Rcpp::export]]
double calc_dimmery_risk_fast(const vec& tau_hat, const mat& Sigma_hat) {

  mat sigmaRoot = sqrtmat_sympd(Sigma_hat);
  vec xi = solve(sigmaRoot, tau_hat);
  int K = xi.n_elem;

  mat diagSigma = diagmat(Sigma_hat);
  mat A_1 = sigmaRoot * (diagSigma * diagSigma) * sigmaRoot;
  mat A_2 = sigmaRoot * (diagSigma * Sigma_hat) * sigmaRoot;

  double trSigma = trace(diagSigma);
  double trSigmaSq = trace(diagSigma * diagSigma);

  vec D;
  mat V;
  eig_sym(D, V, Sigma_hat);
  vec xi_eig = V.t() * xi;
  mat A_1_eig = V.t() * A_1 * V;
  mat A_2_eig = V.t() * A_2 * V;

  Integrand_fast integrand(K, A_1_eig, A_2_eig, xi, xi_eig, D, trSigmaSq);

  double err_est = NA_REAL;
  int err_code = 0;
  double integral_value = integrate(integrand, 0.0, INFINITY, err_est, err_code);

  return (1.0 / K) * (trSigma + integral_value);
}
