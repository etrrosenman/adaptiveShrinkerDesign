library(mvtnorm)
library(expm)

# constants
K <- 8
N <- 5e5

# mean vector
mu <- runif(K)

# covariance matrix
A <- matrix(runif((K)^2, -2, 2), ncol = K)
Sigma <- t(A) %*% A
diagSigma <- diag(diag(Sigma))

#############################################
##            sample repeatedly            ##
#############################################

# original variables
samples <- rmvnorm(N, mu, Sigma)
empiricalAvgs <- rowMeans(apply(samples, 1, FUN = function(tau) {
  c(
    quadForm1 = (t(tau) %*% diagSigma^2 %*% tau)/(t(tau) %*% tau)^2,
    quadForm2 = (t(tau) %*% diagSigma %*% Sigma %*% tau)/(t(tau) %*% tau)^2,
    quadForm3 = 1/(t(tau) %*% tau)
  )
}))
empiricalAvgs

# transformed variables
samples2 <- rmvnorm(N, sqrtm(solve(Sigma)) %*% mu, diag(K))

sigmaRoot <- sqrtm(Sigma)
empiricalAvgs2 <- rowMeans(apply(samples2, 1, FUN = function(nu) {
  c(
    quadForm1 = (t(nu) %*% sigmaRoot %*% diagSigma^2 %*% sigmaRoot %*% nu)/(t(nu) %*% Sigma %*% nu)^2,
    quadForm2 = (t(nu) %*% sigmaRoot %*% diagSigma %*% Sigma %*% sigmaRoot %*% nu)/(t(nu) %*% Sigma %*% nu)^2,
    quadForm3 = 1/(t(nu) %*% Sigma %*% nu)
  )
}))
empiricalAvgs2

#############################################
##        compute the shrinker risk        ##
#############################################

empiricalRisk <- mean(apply(samples, 1, FUN = function(tau) {

  delta <- (diag(K) - (K - 2)*diagSigma/as.numeric(t(tau) %*% tau)) %*% tau
  sum((delta - mu)^2)

}))
(tr <- sum(diag(Sigma)))

empiricalRisk
tr + (K - 2)^2*empiricalAvgs[1] + 4 * (K - 2) * empiricalAvgs[2] - 2*(K-2)*sum(diagSigma^2)*empiricalAvgs[3]
tr + (K - 2)^2*empiricalAvgs2[1] + 4 * (K - 2) * empiricalAvgs2[2] - 2*(K-2)*sum(diagSigma^2)*empiricalAvgs2[3]


K * calc.dimmery.risk(mu, Sigma)
K * calc_dimmery_risk(mu, Sigma)
