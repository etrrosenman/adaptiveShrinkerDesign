library(numDeriv)

shrinker <- function(x) {
  - length(x)/sum(x^2) * sqrt(abs(x))
}

tiltedShrinker <- function(x, Q) {
  Q %*% shrinker(t(Q) %*% x)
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
D <- eigen(Sigma)$values

##############################################
##           gradient evaluations           ##
##############################################

# evaluate at a given location
tau <- runif(K)
Z <- Q %*% tau

# shrinkage: different shrinkages but same norms
shrinker(tau)
as.numeric(tiltedShrinker(Z, Q))

sum(shrinker(tau)^2)
sum(tiltedShrinker(Z, Q)^2)

# jacobians are different
orig_jacob <- numDeriv::jacobian(shrinker, tau)
tilted_jacob <- numDeriv::jacobian(tiltedShrinker, Z, Q = Q)

round(Q %*% orig_jacob %*% t(Q) - tilted_jacob, 5) # turning original into tilted jacobian

# but the shrinker terms are the same i think -- nope!
sum(diag(Sigma) * diag(orig_jacob))

sum(diag(Sigma %*% orig_jacob))
sum(D * diag(tilted_jacob))


