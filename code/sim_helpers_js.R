############################
# calculate James-Stein estimator risk
############################

calc.js.risk <- function(sigma, mu)
{
  # component functions
  f <- function(t) {
    prod(1 + 2 * t * B)^(-1/2)
  }
  g <- function(t) {
    exp(1 / 2 * (sum(xi^2 / (1 + 2 * t * sigma)) - sum(xi^2)))
  }
  h <- function(t) {
    sum(sigma^3 / (1 + 2 * t * sigma) +
          sigma^3 * xi^2 / (1 + 2 * t * sigma)^2)
  }

  # integrand function
  integrand <- function(t) {
    (K + 2) * f(t) * g(t) * h(t) * t^(q - 1) - 2 * sum(sigma^2) * f(t) * g(t)
  }

  # compute preliminaries
  xi <- sigma^(-1/2) * mu
  K <- length(xi)

  # construct the matrices
  A <- diag(sigma^3)
  B <- diag(sigma)
  p <- 1
  q <- 2

  # return the integral
  invisible(capture.output(
    val <- 1/K*(sum(sigma) + (K - 2) /
                  gamma(q)*(pracma::quadinf(integrand, xa = 0, xb = Inf)$Q))))

  return(val)
}

############################
# calculate James-Stein estimator risk
# wrapper function
############################

# wrapper function to provide the variances
calc.js.wrisk.wrapper <- function(ns, tau, V, ctrlArm = TRUE) {

  # debug
  # ns = ss; tau = mean.ests; V = var.ests; ctrlArm = TRUE;

  # compute preliminaries
  if (ctrlArm) {
    sigma <- (V/ns)[-1] + (V/ns)[1]
    mu <- tau[-1] - tau[1]

  } else {
    sigma <- (V/ns)
    mu <- tau
  }

  risk <- calc.js.risk(sigma, mu)
  return(risk)
}

