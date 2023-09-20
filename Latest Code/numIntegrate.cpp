// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::depends(RcppNumerical)]]
#include <Rcpp.h>
#include <RcppNumerical.h>
using namespace Rcpp;
using namespace Numer;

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
double integrand(const double& t, NumericVector B, NumericVector xi)
{
  fghFunc fgh(B, xi);
  return fgh(t);
}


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
