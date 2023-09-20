rm(list = ls())
library(Rcpp)
library(ggplot2)

setwd("~/Dropbox/Active Research/Adaptive Online Designs for Multi-Armed Trials/Code/Code v2/")
source("~/Dropbox/Active Research/Adaptive Online Designs for Multi-Armed Trials/Code/Code v2/Helper Functions v5.R")
sourceCpp("numIntegrate.cpp")

# generate the parameters
K <- 10
sigma <- runif(K)
mu <- runif(K)
xi <- sigma^(-1/2)*mu
t <- runif(1)

# check product
f <- function(t, B) {
  prod(1 + 2*t*B)^(-1/2)
}
g <- function(t, B, xi) {
  exp(1/2*(sum(xi^2/(1 + 2*t*B)) - sum(xi^2)))
}
h <- function(t, B, xi) {
  sum(B^3/(1 + 2*t*B) + B^3*xi^2/(1 + 2*t*B)^2)
}

# manual function values
fgh(t, sigma, xi)
c(f(t, sigma), g(t, sigma, xi), h(t, sigma, xi))

# manual integrand
integrandFunc <- function(t, B, xi) {
  K <- length(B)
  (K + 2) * f(t, B) * g(t, B, xi) * h(t, B, xi) * t - 
    2 * sum(B^2) * f(t, B) * g(t, B, xi) 
}
integrandFunc(t, sigma, xi)
integrand(t, sigma, xi)

# integral
jsRisk(sigma, mu)
1/K*(sum(sigma) + 
       (K - 2)/1*integrateFGH(0, Inf, sigma, xi)$approximate)

microbenchmark::microbenchmark({jsRisk(sigma, mu)})
microbenchmark::microbenchmark({
  1/K*(sum(sigma) + 
         (K - 2)/1*integrateFGH(0, Inf, sigma, xi)$approximate)
})
