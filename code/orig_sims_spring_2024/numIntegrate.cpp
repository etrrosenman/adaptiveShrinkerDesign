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

class dfFunc: public Func
{
private:
  NumericVector B;
  Int32 index;
public:
  dfFunc(NumericVector B_, Int32 index_) : B(B_), index(index_) {}

  double operator()(const double& t) const
  {
    fFunc f(B);

    return -f(t)*1.0/(1 + 2*t*B[index - 1])*t;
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

class dgFunc: public Func
{
private:
  NumericVector B;
  NumericVector xi;
  Int32 index;
public:
  dgFunc(NumericVector B_, NumericVector xi_, Int32 index_) : B(B_), xi(xi_), index(index_) {}

  double operator()(const double& t) const
  {
    gFunc g(B, xi);
    return g(t)*2*((pow(xi[index - 1], 2.0) * B[index - 1] * pow(t, 2.0))/
             pow((2*t*B[index - 1] + 1), 2.0));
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

class dhFunc: public Func
{
private:
  NumericVector B;
  NumericVector xi;
  Int32 index;
public:
  dhFunc(NumericVector B_, NumericVector xi_, Int32 index_) : B(B_), xi(xi_), index(index_) {}

  double operator()(const double& t) const
  {
    return pow(B[index - 1], 2.0)*(4.0*t*B[index - 1] + 3.0)/pow(2*t*B[index - 1] + 1.0, 2.0) +
      2*pow(xi[index - 1] * B[index - 1], 2.0)/pow(2*t*B[index - 1] + 1.0, 3.0);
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


class gradIntegrand: public Func
{
private:
  NumericVector B;
  NumericVector xi;
  Int32 index;
public:
  gradIntegrand(NumericVector B_, NumericVector xi_, Int32 index_) : B(B_), xi(xi_), index(index_) {}

  double operator()(const double& t) const
  {
    int K = B.size();

    fFunc f(B);
    dfFunc df(B, index);
    gFunc g(B, xi);
    dgFunc dg(B, xi, index);
    hFunc h(B, xi);
    dhFunc dh(B, xi, index);

    double sigmaSqSum = 0;
    for(int i = 0; i < K; ++i) {
      sigmaSqSum += pow(B[i], 2);
    }

    return df(t)*g(t)*((pow(K, 2.0) - 4.0)*h(t)*t - 2.0*(K - 2.0)*sigmaSqSum) +
      f(t)*dg(t)*((pow(K, 2.0) - 4.0)*h(t)*t - 2.0*(K - 2.0)*sigmaSqSum) +
      f(t)*g(t)*((pow(K, 2) - 4.0)*dh(t)*t);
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
Rcpp::List mydf(const double& t, NumericVector B, Int32 index)
{
  dfFunc df(B, index);

  return Rcpp::List::create(
    Rcpp::Named("df") = df(t)
  );}

// [[Rcpp::export]]
Rcpp::List mydg(const double& t, NumericVector B, NumericVector xi, Int32 index)
{
  dgFunc dg(B, xi, index);

  return Rcpp::List::create(
    Rcpp::Named("dg") = dg(t)
  );}

// [[Rcpp::export]]
Rcpp::List mydh(const double& t, NumericVector B, NumericVector xi, Int32 index)
{
  dhFunc dh(B, xi, index);

  return Rcpp::List::create(
    Rcpp::Named("dh") = dh(t)
  );}

// [[Rcpp::export]]
Rcpp::List myGradIntegrand(const double& t, NumericVector B, NumericVector xi, Int32 index)
{
  gradIntegrand gi(B, xi, index);

  return Rcpp::List::create(
    Rcpp::Named("gradIntegrand") = gi(t)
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
Rcpp::List integrateGI(const double& lower, const double& upper, NumericVector B, NumericVector xi, Int32 index)
{

  gradIntegrand gi(B, xi, index);
  double err_est;
  int err_code;
  const double res = integrate(gi, lower, upper, err_est, err_code);
  return Rcpp::List::create(
    Rcpp::Named("approximate") = res,
    Rcpp::Named("error_estimate") = err_est,
    Rcpp::Named("error_code") = err_code
  );
}
