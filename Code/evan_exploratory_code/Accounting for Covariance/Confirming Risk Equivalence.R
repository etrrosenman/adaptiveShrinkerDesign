#############################################
##        simple shrinkage function        ##
#############################################

shrinker <- function(x) {
  - length(x)/sum(x^2) * x
}

############################################
##                metadata                ##
############################################

# constants
K <- 8        # number of active treatments
n <- 5e2     # eventual number of people in the trial
numDraws <- 5000

meanBounds <- c(0, 0.3)
varBounds <- c(-1, 1)

# true mean and covariance matrix
tau <- runif(K, meanBounds[1], meanBounds[2])
A <- matrix(runif(K^2, varBounds[1], varBounds[2]), ncol = K)
Sigma <- t(A) %*% A

# pre-compute the transformation matrix
Q <- t(eigen(Sigma)$vectors)

#############################################
##        pull the data repeatedly         ##
#############################################

colMeans(t(sapply(1:numDraws, FUN = function(x) {

  # sample tau according to the model
  tau_hat <- t(rmvnorm(1, tau, Sigma))

  # compute mle squared error
  mle_err <- sum((tau_hat - tau)^2)

  # compute shrinker squared error
  shrinker <- tau_hat + shrinker(tau_hat)
  shrinker_err <- sum((shrinker - tau)^2)

  # get transformed vector
  Z_hat <- Q %*% tau_hat
  Z_err <- sum((Z_hat - Q %*% tau)^2)

  # get transformed shrinker error
  shrinker_t <- Z_hat + Q %*% shrinker(t(Q) %*% Z_hat)
  shrinker_t_err <- sum((shrinker_t - Q %*% tau)^2)

  # return a vector
  c(mle_err = mle_err,
    shrinker_err = shrinker_err,
    Z_err = Z_err,
    shrinker_t_err = shrinker_t_err)

})))
