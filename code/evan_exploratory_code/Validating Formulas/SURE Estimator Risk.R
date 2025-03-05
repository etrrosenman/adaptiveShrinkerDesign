library(mvtnorm)
library(expm)

# constants
K <- 8
N <- 1e5

# mean vector
mu <- runif(K)

# covariance matrix
A <- matrix(runif((K)^2, -2, 2), ncol = K)
Sigma <- t(A) %*% A

#############################################
##            sample repeatedly            ##
#############################################

# original variables
samples <- rmvnorm(N, mu, Sigma)
empiricalAvgs <- rowMeans(apply(samples, 1, FUN = function(tau) {
  c(
    quadForm1 = (t(tau) %*% Sigma %*% tau)/(t(tau) %*% tau)^2,
    quadForm2 = 1/(t(tau) %*% tau)
  )
}))
empiricalAvgs

# transformed variables
samples2 <- rmvnorm(N, sqrtm(solve(Sigma)) %*% mu, diag(K))
empiricalAvgs2 <- rowMeans(apply(samples2, 1, FUN = function(nu) {
  c(
    quadForm1 = (t(nu) %*% Sigma %*% Sigma %*% nu)/(t(nu) %*% Sigma %*% nu)^2,
    quadForm2 = 1/(t(nu) %*% Sigma %*% nu)
  )
}))
empiricalAvgs2

#############################################
##        compute the shrinker risk        ##
#############################################

empiricalRisk <- mean(apply(samples, 1, FUN = function(tau) {

  delta <- (1 - sum(diag(Sigma))/as.numeric(t(tau) %*% tau))*tau
  sum((delta - mu)^2)

}))
(tr <- sum(diag(Sigma)))

empiricalRisk
tr + 4 * tr * empiricalAvgs[1] - tr^2 * empiricalAvgs[2]
tr + 4 * tr * empiricalAvgs2[1] - tr^2 * empiricalAvgs2[2]


K * calc.stein.min.risk(mu, Sigma)
K * calc_stein_min_risk(mu, Sigma)

