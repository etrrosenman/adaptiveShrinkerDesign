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

class fFunc: public Func
{
private:
  NumericVector B;
public:
  fFunc(NumericVector B_) : B(B_) {}

  double operator()(const double& t) const
  {
    double total = 1;
    int n = B.size();

    for(int i = 0; i < n; ++i) {
      total *= 1/sqrt(1 + 2*t*B[i]);
    }
    return total;
  }
};

class gFunc: public Func
{
private:
  NumericVector B;
  NumericVector xi;
public:
  gFunc(NumericVector B_, NumericVector xi_) : B(B_), xi(xi_) {}

  double operator()(const double& t) const
  {
    double total = 0;
    int n = B.size();

    for(int i = 0; i < n; ++i) {
      total += pow(xi[i], 2.0)/(1.0 + 2.0*t*B[i]) - pow(xi[i], 2.0);
    }
    return exp(1/2.0*total);
  }
};

class hFunc: public Func
{
private:
  NumericVector B;
  NumericVector xi;
public:
  hFunc(NumericVector B_, NumericVector xi_) : B(B_), xi(xi_) {}

  double operator()(const double& t) const
  {
    double total = 0;
    int n = B.size();

    for(int i = 0; i < n; ++i) {
      total += pow(B[i], 3.0)/(1.0 + 2.0*t*B[i]) + pow(B[i], 3.0)*pow(xi[i], 2.0)/pow(1.0 + 2.0*t*B[i], 2.0);
    }
    return total;
  }
};

class fgFunc: public Func
{
private:
  NumericVector B;
  NumericVector xi;
public:
  fgFunc(NumericVector B_, NumericVector xi_) : B(B_), xi(xi_) {}

  double operator()(const double& t) const
  {

    fFunc f(B);
    gFunc g(B, xi);

    return f(t) * g(t);
  }
};

class fghFunc: public Func
{
private:
  NumericVector B;
  NumericVector xi;
public:
  fghFunc(NumericVector B_, NumericVector xi_) : B(B_), xi(xi_) {}

  double operator()(const double& t) const
  {
    int K = B.size();

    fFunc f(B);
    gFunc g(B, xi);
    hFunc h(B, xi);

    double sigmaSqSum = 0;
    for(int i = 0; i < K; ++i) {
      sigmaSqSum += pow(B[i], 2);
    }

    return (K + 2) * f(t) * g(t) * h(t) * t - 2 * sigmaSqSum * f(t) * g(t);
  }
};


// [[Rcpp::export]]
Rcpp::List myf(const double& t, NumericVector B)
{
  fFunc f(B);

  return Rcpp::List::create(
    Rcpp::Named("f") = f(t)
  );}

// [[Rcpp::export]]
Rcpp::List myg(const double& t, NumericVector B, NumericVector xi)
{
  gFunc g(B, xi);

  return Rcpp::List::create(
    Rcpp::Named("g") = g(t)
  );}

// [[Rcpp::export]]
Rcpp::List fgh(const double& t, NumericVector B, NumericVector xi)
{
  fFunc f(B);
  gFunc g(B, xi);
  hFunc h(B, xi);
  return Rcpp::List::create(
    Rcpp::Named("f") = f(t),
    Rcpp::Named("g") = g(t),
    Rcpp::Named("h") = h(t)
  );}


// [[Rcpp::export]]
Rcpp::List integrateF(const double& lower, const double& upper, NumericVector B)
{
  fFunc f(B);
  double err_est;
  int err_code;
  const double res = integrate(f, lower, upper, err_est, err_code);
  return Rcpp::List::create(
    Rcpp::Named("approximate") = res,
    Rcpp::Named("error_estimate") = err_est,
    Rcpp::Named("error_code") = err_code
  );
}

// [[Rcpp::export]]
Rcpp::List integrateH(const double& lower, const double& upper, NumericVector B, NumericVector xi)
{
  hFunc h(B, xi);
  double err_est;
  int err_code;
  const double res = integrate(h, lower, upper, err_est, err_code);
  return Rcpp::List::create(
    Rcpp::Named("approximate") = res,
    Rcpp::Named("error_estimate") = err_est,
    Rcpp::Named("error_code") = err_code
  );
}

// [[Rcpp::export]]
Rcpp::List integrateFG(const double& lower, const double& upper, NumericVector B, NumericVector xi)
{

  fgFunc fg(B, xi);
  double err_est;
  int err_code;
  const double res = integrate(fg, lower, upper, err_est, err_code);
  return Rcpp::List::create(
    Rcpp::Named("approximate") = res,
    Rcpp::Named("error_estimate") = err_est,
    Rcpp::Named("error_code") = err_code
  );
}


// [[Rcpp::export]]
Rcpp::List integrateFGH(const double& lower, const double& upper, NumericVector B, NumericVector xi)
{

  fghFunc fgh(B, xi);
  double err_est;
  int err_code;
  const double res = integrate(fgh, lower, upper, err_est, err_code);
  return Rcpp::List::create(
    Rcpp::Named("approximate") = res,
    Rcpp::Named("error_estimate") = err_est,
    Rcpp::Named("error_code") = err_code
  );
}

// [[Rcpp::export]]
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

// Function to be integrated
class Integrand : public Func {
private:
  double trSigma;
  mat A, B, V;
  vec xi;
  vec D;
  int K;

public:
  Integrand(double trSigma_, mat A_, mat B_, mat V_, vec xi_, vec D_, int K_)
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
  Integrand integrand(trSigma, A, B, V, xi, D, K);
  double err_est;
  int err_code;
  double integral = integrate(integrand, 0.0, std::numeric_limits<double>::infinity(), err_est, err_code);

  return (1.0 / K) * (trSigma + trSigma * integral);
}
