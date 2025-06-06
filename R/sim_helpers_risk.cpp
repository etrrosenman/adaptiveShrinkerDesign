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

// Function to be integrated
class Integrand_delta_s : public Func {
private:
  double trSigma;
  mat A, B, V;
  vec xi;
  vec D;
  int K;

public:
  Integrand_delta_s(double trSigma_, mat A_, mat B_, mat V_, vec xi_, vec D_, int K_)
    : trSigma(trSigma_), A(A_), B(B_), V(V_), xi(xi_), D(D_), K(K_) {}

  double operator()(const double& t) const {
    mat Id = eye<mat>(K, K);
    mat term = Id + 2 * t * B;
    mat inv_term = inv(term);

    double f_t = 1.0 / sqrt(det(term));
    double g_t = exp(0.5 * as_scalar(trans(xi) * inv_term * xi) - 0.5 * as_scalar(trans(xi) * xi));

    mat L = inv(V * sqrt(diagmat(Id + 2 * t * diagmat(D))) * trans(V));
    mat R = trans(L) * A * L;
    vec xi_tilde = trans(L) * xi;

    double h_t = trace(R) + as_scalar(trans(xi_tilde) * R * xi_tilde);

    return 4 * f_t * g_t * h_t * t - trSigma * f_t * g_t;
  }
};

// [[Rcpp::export]]
double calc_stein_min_risk(const arma::vec& tau_hat, const arma::mat& Sigma_hat) {
  int K = tau_hat.n_elem;

  // Compute xi
  mat Sigma_sqrt_inv = inv(sqrtmat_sympd(Sigma_hat));
  vec xi = Sigma_sqrt_inv * tau_hat;

  // Compute matrices
  mat A = trans(Sigma_hat) * Sigma_hat;
  mat B = Sigma_hat;
  double trSigma = trace(Sigma_hat);

  // Eigen decomposition
  cx_vec eigval;
  cx_mat eigvec;
  eig_gen(eigval, eigvec, B);
  vec D = real(eigval);
  mat V = real(eigvec);

  // Perform integration
  Integrand_delta_s integrand(trSigma, A, B, V, xi, D, K);
  double err_est;
  int err_code;
  double integral = integrate(integrand, 0.0, std::numeric_limits<double>::infinity(), err_est, err_code);

  return (1.0 / K) * (trSigma + trSigma * integral);
}

class SteinIntegrandAccurate {
private:
  const vec xi_tilde;
  const double xi_norm2;
  const mat A_tilde;
  const vec D;
  const double trSigma;

public:
  SteinIntegrandAccurate(const vec& xi_tilde_, double xi_norm2_,
                         const mat& A_tilde_, const vec& D_, double trSigma_)
    : xi_tilde(xi_tilde_), xi_norm2(xi_norm2_),
      A_tilde(A_tilde_), D(D_), trSigma(trSigma_) {}

  double operator()(const double& t) const {
    vec D2t = 1.0 + 2.0 * t * D;
    vec inv_sqrt = 1.0 / sqrt(D2t);
    mat L = diagmat(inv_sqrt);

    double log_det = sum(log(D2t));
    double f = std::exp(-0.5 * log_det);

    double quad = sum(square(xi_tilde) / D2t);
    double g = std::exp(0.5 * (quad - xi_norm2));

    mat A_proj = L * A_tilde * L;
    vec xi_new = L * xi_tilde;
    double h = trace(A_proj) + dot(xi_new, A_proj * xi_new);

    return 4 * f * g * h * t - trSigma * f * g;
  }
};

// [[Rcpp::export]]
double calc_stein_min_risk_match_cpp(const arma::vec& tau_hat, const arma::mat& Sigma_hat) {
  int K = tau_hat.n_elem;

  // Eigen decomposition
  vec D;
  mat V;
  eig_sym(D, V, Sigma_hat);

  // xi and A as before
  vec D_inv_sqrt = 1.0 / sqrt(D);
  mat Sigma_inv_sqrt = V * diagmat(D_inv_sqrt) * V.t();
  vec xi = Sigma_inv_sqrt * tau_hat;
  vec xi_tilde = V.t() * xi;

  mat A = Sigma_hat * Sigma_hat;
  mat A_tilde = V.t() * A * V;
  double xi_norm2 = dot(xi, xi);
  double trSigma = sum(D);

  SteinIntegrandAccurate integrand(xi_tilde, xi_norm2, A_tilde, D, trSigma);

  double integral = boost::math::quadrature::gauss_kronrod<double, 15>::integrate(
    integrand,
    0.0,
    std::numeric_limits<double>::infinity(),
    15,
    1e-8
  );

  return (1.0 / K) * (trSigma + trSigma * integral);
}



/* ********************************************
 *      DIMMERY ESTIMATOR RISK FUNCTION       *
 *.****************************************** */

// Define component functions
double f(double t, const mat& B, int K) {
  return 1.0 / std::sqrt(det(eye(K, K) + 2 * t * B));
}

double g(double t, const vec& xi, const mat& B, int K) {
  mat M = eye(K, K) + 2 * t * B;
  return std::exp(0.5 * as_scalar(trans(xi) * inv(M) * xi - trans(xi) * xi));
}

double h(double t, const mat& A, const mat& V, const vec& D, const vec& xi, int K) {

  mat D_mat = diagmat(D); // Convert D to a diagonal matrix
  mat L = inv(V * sqrt(diagmat(eye(K, K) + 2 * t * D_mat)) * trans(V));
  mat R = trans(L) * A * L;
  vec xi_tilde = trans(L) * xi;
  return trace(R) + as_scalar(trans(xi_tilde) * R * xi_tilde);
}

// Define integrand class
class Integrand : public Func {
private:
  int K;
  mat B, A_1, A_2, V;
  vec xi, D;
  double sum_diagSigmaSq;

public:
  Integrand(int K_, const mat& B_, const mat& A_1_, const mat& A_2_, const mat& V_, const vec& xi_, const vec& D_, double sum_diagSigmaSq_)
    : K(K_), B(B_), A_1(A_1_), A_2(A_2_), V(V_), xi(xi_), D(D_), sum_diagSigmaSq(sum_diagSigmaSq_) {}

  double operator()(const double& t) const {
    return (K - 2) * (K - 2) * f(t, B, K) * g(t, xi, B, K) * h(t, A_1, V, D, xi, K) * t +
      4 * (K - 2) * f(t, B, K) * g(t, xi, B, K) * h(t, A_2, V, D, xi, K) * t -
      2 * (K - 2) * sum_diagSigmaSq * f(t, B, K) * g(t, xi, B, K);
  }
};

// [[Rcpp::export]]
double calc_dimmery_risk(const vec& tau_hat, const mat& Sigma_hat) {
  mat sigmaRoot = sqrtmat_sympd(Sigma_hat);
  vec xi = solve(sigmaRoot, tau_hat);
  int K = xi.n_elem;

  mat diagSigma = diagmat(Sigma_hat);
  mat A_1 = sigmaRoot * diagSigma * diagSigma * sigmaRoot;
  mat A_2 = sigmaRoot * diagSigma * Sigma_hat * sigmaRoot;
  mat B = Sigma_hat;
  double trSigma = trace(diagSigma);
  double trSigmaSq = trace(diagSigma * diagSigma);

  // Eigen decomposition
  cx_vec eigval;
  cx_mat eigvec;
  eig_gen(eigval, eigvec, B);
  vec D = real(eigval);
  mat V = real(eigvec);

  // Numerical integration using RcppNumerical
  Integrand integrand(K, B, A_1, A_2, V, xi, D, trSigmaSq);
  double err_est;
  int err_code;

  double integral_value = integrate(integrand, 0.0, INFINITY, err_est, err_code);


  return (1.0 / K) * (trSigma + integral_value);
}
