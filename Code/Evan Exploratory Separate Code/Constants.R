######################################################
##                    constants                     ##
######################################################

# seed
seed <- 2024
set.seed(seed)

riskPath <- TRUE

K <- 8        # number of active treatments
N <- 20000     # eventual number of people in the trial
numIterations <- 25    # number of iterations

# hyperparameters (no covariance across potential outcomes for now)
trueMeans <- runif(K + 1, 0, 0.1)
trueVars <- runif(K + 1, 0, 0.3)
causalEffects <- trueMeans[2:(K + 1)] - trueMeans[1]
lr1 <- 1
lr2 <- 10
lr3 <- 100

# burn-in period
burnIn <- 100

