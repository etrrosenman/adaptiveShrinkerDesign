######################################################
##          constants and hyperparameters           ##
######################################################

# constants
K <- 10
N <- 1e5

# mean vector
mu <- runif(K)

# covariance matrix
A <- matrix(runif((K)^2, 0, 1), ncol = K)
Sigma <- t(A) %*% A

###########################################
##             draw the data             ##
###########################################

# draw the data
data <- rmvnorm(N, mu, Sigma)

# first SURE term
colMeans((data - matrix(mu, nrow = N, ncol = K, byrow = TRUE))^2)
diag(Sigma)

#############################################
##        simple shrinkage funciton        ##
#############################################

# build the shrinker
shrinkageFactors <- diag(Sigma)/rowSums(data^2)
h_x <- - matrix(shrinkageFactors, nrow = N, ncol = K) * data

# evaluate last term in SURE expression
mean(h_x * (data - matrix(mu, nrow = N, ncol = K, byrow = TRUE)))

