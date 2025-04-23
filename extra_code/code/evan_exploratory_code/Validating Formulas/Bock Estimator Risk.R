rm(list = ls())
library(expint)
library(microbenchmark)

# f function
f <- function(t, K, v) {
  (1 + 2*t)^(-K/2) * exp(- v * t)
}

fInt <- function(t, K, v) {
  -exp(v/2) * (2 + 4*t)^(-K/2) *
    (v + 2*t*v)^(K/2) *
    gammainc(1 - K/2, (1/2 + t) * v)/v
}

integrate(f, 0, Inf, K = 5, v = 0.3)
-fInt(0, 5, 0.3)

microbenchmark(integrate(f, 0, Inf, K = 5, v = 0.3))
microbenchmark(-fInt(0, 5, 0.3))

# g function
g <- function(t, K, v, a, b) {
  (1 + 2*t)^(-K/2) * exp(- v * t) * (a + b/(1 + 2*t)) * t
}

gInt <- function(t, K, v, a, b) {
  (2^(-2 - K/2) * exp(v/2) * (1 + 2* t)^(-K/2) * (v + 2*t*v)^(K/2) *
     (2*(a - b)*v*gammainc(1 - K/2, (1/2 + t)*v) - 4*a*gammainc(2 - K/2, (1/2 + t)*v) +
        b*v^2*gammainc(-K/2, (1/2 + t)*v)))/v^2
}

integrate(g, 0, Inf, K = 5, v = 0.3, a = 0.5, b = 0.1)
-gInt(0, K = 5, v = 0.3, a = 0.5, b = 0.1)

microbenchmark(integrate(g, 0, Inf, K = 5, v = 0.3, a = 0.5, b = 0.1))
microbenchmark(gInt(0, K = 5, v = 0.3, a = 0.5, b = 0.1))
