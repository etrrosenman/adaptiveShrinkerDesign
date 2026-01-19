############################
# generic wrapper function for computing
# the risk of any estimator
############################

# wrapper function
calc.risk.wrapper <- function(ss, mu.hat, V.hat,
                              riskFunction = calc.js.risk)
{
  vals <- calc.tau.Sigma(ss, mu.hat, V.hat)
  risk <- riskFunction(vals$tau.hat, vals$Sigma.hat)
  return(risk)
}


############################
# calculate James-Stein estimator risk
############################

calc.js.risk <- function(tau.hat, Sigma.hat)
{
  sigma.hat <- diag(Sigma.hat)

  # component functions
  f <- function(t) {
    prod(1 + 2 * t * B)^(-1/2)
  }
  g <- function(t) {
    exp(1 / 2 * (sum(xi^2 / (1 + 2 * t * sigma.hat)) - sum(xi^2)))
  }
  h <- function(t) {
    sum(sigma.hat^3 / (1 + 2 * t * sigma.hat) +
          sigma.hat^3 * xi^2 / (1 + 2 * t * sigma.hat)^2)
  }

  # integrand function
  integrand <- function(t) {
    (K + 2) * f(t) * g(t) * h(t) * t^(q - 1) -
      2 * sum(sigma.hat^2) * f(t) * g(t)
  }

  # compute preliminaries
  xi <- sigma.hat^(-1/2) * tau.hat
  K <- length(xi)

  # construct the matrices
  A <- diag(sigma.hat^3)
  B <- diag(sigma.hat)
  p <- 1
  q <- 2

  # return the integral
  invisible(capture.output(
    val <- 1/K*(sum(sigma.hat) + (K - 2) /
                  gamma(q)*(pracma::quadinf(integrand, xa = 0, xb = Inf)$Q))))

  return(val)
}

############################
# calculate Bock estimator risk
############################

calc.bock.risk <- function(tau.hat, Sigma.hat)
{
  # integrand function
  integrand <- function(t) {
    (1 + 2 * t)^(-K / 2) * exp(-t/(1 + 2 * t) * effect.scaled) *
      ((p.tilde + 2) * t *
       (trSigma/(1 + 2 * t) + (t(tau.hat) %*% tau.hat)/(1 + 2 * t)^2) -
        2 * trSigma)
  }

  # compute preliminaries
  K <- length(tau.hat)
  trSigma <- sum(diag(Sigma.hat))
  p.tilde <- trSigma/max(eigen(Sigma.hat)$values)
  effect.scaled <- t(tau.hat) %*% solve(Sigma.hat) %*% tau.hat

  # return the integral
  invisible(capture.output(
    val <- 1 / K * (sum(diag(Sigma.hat)) + (p.tilde - 2) *
                  (pracma::quadinf(integrand, xa = 0, xb = Inf)$Q))))

  return(val)
}

############################
# calculate Stein-minimizer risk
############################

calc.stein.min.risk <- function(tau.hat, Sigma.hat)
{

  # debug
  # tau.hat <- vals$tau.hat
  # Sigma.hat <- vals$Sigma.hat

  # component functions
  f <- function(t) {
    det(diag(K) + 2 * t * B)^(-1/2)
  }
  g <- function(t) {
    exp(t(xi) %*% solve(diag(K) + 2 * t * B) %*% xi/2 - t(xi) %*% xi/2)
  }
  h <- function(t) {
    L <- solve(V %*% sqrt(diag(K) + 2 * t * D) %*% t(V))
    R <- t(L) %*% A %*% L
    xi_tilde <- t(L) %*% xi

    sum(diag(R)) + t(xi_tilde) %*% R %*% xi_tilde
  }

  # integrand function
  integrand <- function(t) {
    4 * f(t) * g(t) * h(t) * t - trSigma * f(t) * g(t)
  }

  # compute preliminaries
  xi <- solve(expm:::sqrtm(Sigma.hat)) %*% tau.hat
  K <- length(xi)

  # construct the matrices
  A <- t(Sigma.hat) %*% Sigma.hat
  B <- Sigma.hat
  trSigma <- sum(diag(Sigma.hat))

  # precompute useful values for matrix square root
  V <- eigen(B)$vectors
  D <- diag(eigen(B)$values)

  # return the integral
  invisible(capture.output(
    val <- 1 / K *
      (trSigma + trSigma * (pracma::quadinf(integrand, xa = 0, xb = Inf)$Q))))

  return(val)
}

############################
# calculate Dimmery risk
############################

calc.dimmery.risk <- function(tau.hat, Sigma.hat)
{

  # component functions
  f <- function(t, B) {
    det(diag(K) + 2 * t * B)^(-1/2)
  }
  g <- function(t, B) {
    exp(t(xi) %*% solve(diag(K) + 2 * t * B) %*% xi/2 - t(xi) %*% xi/2)
  }
  h <- function(t, A, B) {
    L <- solve(V %*% sqrt(diag(K) + 2 * t * D) %*% t(V))
    R <- t(L) %*% A %*% L
    xi_tilde <- t(L) %*% xi

    sum(diag(R)) + t(xi_tilde) %*% R %*% xi_tilde
  }

  # integrand function
  integrand <- function(t) {
    (K - 2)^2 * f(t, B) * g(t, B) * h(t, A_1, B) * t +
      4 * (K - 2) * f(t, B) * g(t, B) * h(t, A_2, B) * t -
      2 * (K - 2) * sum(diagSigma^2) * f(t, B) * g(t, B)
  }

  # compute preliminaries
  sigmaRoot <- expm:::sqrtm(Sigma.hat)
  diagSigma <- diag(diag(Sigma.hat))
  xi <- solve(sigmaRoot) %*% tau.hat
  K <- length(xi)

  # construct the matrices
  A_1 <- sigmaRoot %*% diagSigma^2 %*% sigmaRoot
  A_2 <- sigmaRoot %*% diagSigma %*% Sigma.hat %*% sigmaRoot
  B <- Sigma.hat
  trSigma <- sum(diagSigma)

  # precompute useful values for matrix square root
  V <- eigen(B)$vectors
  D <- diag(eigen(B)$values)

  # return the integral
  invisible(capture.output(
    val <- 1 / K *
      (trSigma + (pracma::quadinf(integrand, xa = 0, xb = Inf)$Q))))

  return(val)
}


############################
# calculate Neyman-allocation risk
############################

calc.neyman.risk <- function(tau.hat, Sigma.hat)
{
  sigma.hat <- diag(Sigma.hat)
  return(mean(sigma.hat))
}
