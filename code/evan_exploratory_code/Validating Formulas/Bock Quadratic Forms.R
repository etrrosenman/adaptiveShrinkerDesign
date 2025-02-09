library(mvtnorm)
library(expm)

# constants
K <- 10
N <- 1e5

# mean vector
mu <- runif(K)

# covariance matrix
A <- matrix(runif((K)^2, -2, 2), ncol = K)
Sigma <- t(A) %*% A

# relevant matrix value
A <- as.numeric(mu %*% solve(Sigma) %*% mu)
p <- sum(diag(Sigma))/max(eigen(Sigma)$values)

#############################################
##            sample repeatedly            ##
#############################################

# original variables
samples <- rmvnorm(N, mu, Sigma)
empiricalAvgs <- rowMeans(apply(samples, 1, FUN = function(tau) {
  c(
    quadForm1 = sum(tau^2)/(t(tau) %*% solve(Sigma) %*% tau)^2,
    quadForm2 = 1/(t(tau) %*% solve(Sigma) %*% tau)
  )
}))
empiricalAvgs

# transformed variables
samples2 <- rmvnorm(N, sqrtm(solve(Sigma)) %*% mu, diag(K))
empiricalAvgs2 <- rowMeans(apply(samples2, 1, FUN = function(nu) {
  c(
    quadForm1 = (t(nu) %*% Sigma %*% nu)/(t(nu) %*% nu)^2,
    quadForm2 = 1/(t(nu) %*% nu)
  )
}))
empiricalAvgs2

#############################################
##          compare to integrals           ##
#############################################

f1 <- function(t) {
  (1 + 2*t)^(-K/2) * exp(-A * t/(1 + 2*t)) *
    (sum(diag(Sigma))/(1 + 2*t) +
       as.numeric(t(mu) %*% mu)/(1 + 2*t)^2) * t
}
integrate(f1, 0, Inf)


f2 <- function(t) {
  (1 + 2*t)^(-K/2) * exp(-A * t/(1 + 2*t))
}
integrate(f2, 0, Inf)

f3 <- function(t) {
  (1 + 2*t)^(-K/2) * exp(-A * t/(1 + 2*t)) *
    ((p + 2) * t * ( sum(diag(Sigma))/(1 + 2*t) + 1/(1 + 2*t)^2) -
       2 * sum(diag(Sigma)))
}


#############################################
##        compute the shrinker risk        ##
#############################################

empiricalRisk <- mean(apply(samples, 1, FUN = function(tau) {

  delta_b <- (1 - (p - 2)/as.numeric(t(tau) %*% solve(Sigma) %*% tau))*tau
  sum((delta_b - mu)^2)

}))
sum(diag(Sigma))
empiricalRisk
sum(diag(Sigma)) + (p^2 - 4) * integrate(f1, 0, Inf)$value -
  2 * (p - 2) * sum(diag(Sigma)) * integrate(f2, 0, Inf)$value
sum(diag(Sigma)) + (p - 2)*integrate(f3, 0, Inf)$value

K * calc.bock.risk(Sigma, mu)
K * calc_bock_risk(Sigma, mu)

# compare compute time
microbenchmark::microbenchmark(calc.bock.risk(Sigma, mu))
microbenchmark::microbenchmark(calc_bock_risk(Sigma, mu))

