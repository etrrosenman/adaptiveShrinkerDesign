rm(list = ls())
library(numDeriv)

#############################################
##           shrinkage functions           ##
#############################################

shrinker <- function(x) {
  - length(x)/sum(x^2) * x
}

shrinker2 <- function(x) {
  - diag(Sigma)/x^2 * x
}

############################################
##                metadata                ##
############################################

# constants
K <- 8        # number of active treatments
N <- 5e4

meanBounds <- c(0, 1)
varBounds <- c(-1, 1)

# true mean and covariance matrix
mu <- runif(K, meanBounds[1], meanBounds[2])
A <- matrix(runif(K^2, varBounds[1], varBounds[2]), ncol = K)
Sigma <- t(A) %*% A
diagSigma <- diag(diag(Sigma))

# useful for computing L2 loss
muMat <- matrix(mu, ncol = K, nrow = N, byrow = TRUE)

###############################################################
##             SURE computation: independent case            ##
###############################################################

# pull the data
X_indep <- rmvnorm(N, mu, diagSigma)
mean(rowSums((X_indep - muMat)^2)) # risk
sum(diagSigma)

# compute the shrinker risk
shrunkenEstimates_indep <- X_indep + (shrinkage_indep <- t(apply(X_indep, 1, shrinker)))
mean(rowSums((shrunkenEstimates_indep - muMat)^2))

# compute SURE
shrinkerGrads_indep <- apply(X_indep, 1, FUN = function(x) {
  sum(diag(diagSigma %*% numDeriv::jacobian(shrinker, x)))
})

sureVals <- sum(diag(Sigma)) +
  rowSums(shrinkage_indep^2) + 2*shrinkerGrads_indep

mean(sureVals)

###################################################################
##             SURE computation: non-independent case            ##
###################################################################

# pull the data
X_corr <- rmvnorm(N, mu, Sigma)
mean(rowSums((X_corr - muMat)^2)) # risk
sum(diag(Sigma))

# compute the shrinker risk
shrunkenEstimates_corr <- X_corr + (shrinkage_corr <- t(apply(X_corr, 1, shrinker)))
mean(rowSums((shrunkenEstimates_corr - muMat)^2))

# compute SURE
shrinkerGrads_corr <- apply(X_corr, 1, FUN = function(x) {
  #sum(diag(diagSigma %*% numDeriv::jacobian(shrinker, x)))
  sum(diag(Sigma %*% numDeriv::jacobian(shrinker, x)))
})

sureVals <- sum(diag(Sigma)) +
  rowSums(shrinkage_corr^2) + 2*shrinkerGrads_corr

mean(sureVals)


