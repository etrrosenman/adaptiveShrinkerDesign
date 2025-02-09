############################
# generic wrapper function for computing
# the risk of any estimator
############################

# wrapper function to provide the variances
calc.risk.wrapper <- function(ns, tau, V, ctrlArm = TRUE,
                              riskFunc = calc.js.risk) {

  # debug
  # ns = ss; tau = mean.ests; V = var.ests; ctrlArm = TRUE;

  # compute preliminaries
  if (ctrlArm) {
    sigma <- (V/ns)[-1] + (V/ns)[1]
    mu <- tau[-1] - tau[1]

  } else {
    sigma <- (V/ns)
    mu <- tau
  }

  risk <- riskFunc(sigma, mu)
  return(risk)
}


############################
# calculate James-Stein estimator risk
############################

calc.js.risk <- function(sigma, mu)
{
  # component functions
  f <- function(t) {
    prod(1 + 2 * t * B)^(-1/2)
  }
  g <- function(t) {
    exp(1 / 2 * (sum(xi^2 / (1 + 2 * t * sigma)) - sum(xi^2)))
  }
  h <- function(t) {
    sum(sigma^3 / (1 + 2 * t * sigma) +
          sigma^3 * xi^2 / (1 + 2 * t * sigma)^2)
  }

  # integrand function
  integrand <- function(t) {
    (K + 2) * f(t) * g(t) * h(t) * t^(q - 1) - 2 * sum(sigma^2) * f(t) * g(t)
  }

  # compute preliminaries
  xi <- sigma^(-1/2) * mu
  K <- length(xi)

  # construct the matrices
  A <- diag(sigma^3)
  B <- diag(sigma)
  p <- 1
  q <- 2

  # return the integral
  invisible(capture.output(
    val <- 1/K*(sum(sigma) + (K - 2) /
                  gamma(q)*(pracma::quadinf(integrand, xa = 0, xb = Inf)$Q))))

  return(val)
}

############################
# calculate Bock estimator risk
############################

calc.bock.risk <- function(sigma, mu) {

  # integrand function
  integrand <- function(t) {
    (1 + 2*t)^(-K/2) * exp(-t/(1 + 2*t) * effect_scaled) *
      ((p_tilde + 2) * t * (trSigma/(1 + 2*t) + (t(mu) %*% mu)/(1 + 2*t)^2) -
        2 * trSigma)
  }

  # compute preliminaries
  K <- length(mu)
  trSigma <- sum(diag(sigma))
  p_tilde <- trSigma/max(eigen(sigma)$values)
  effect_scaled <- t(mu) %*% solve(sigma) %*% mu

  # return the integral
  invisible(capture.output(
    val <- 1/K*(sum(diag(sigma)) + (p_tilde - 2)*
                  (pracma::quadinf(integrand, xa = 0, xb = Inf)$Q))))

  return(val)
}

