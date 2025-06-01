calc.stein.min.risk.optimized <- function(tau.hat, Sigma.hat) {
  eig <- eigen(Sigma.hat, symmetric = TRUE)
  V <- eig$vectors
  D <- eig$values
  D.sqrt.inv <- 1 / sqrt(D)

  xi <- V %*% diag(D.sqrt.inv) %*% t(V) %*% tau.hat
  K <- length(xi)
  A <- t(Sigma.hat) %*% Sigma.hat
  trSigma <- sum(D)

  integrand <- function(t) {
    D2t <- 1 + 2 * t * D
    log.det <- sum(log(D2t))
    f <- exp(-0.5 * log.det)

    xi_tilde <- t(V) %*% xi
    quad <- sum((xi_tilde^2) / D2t)
    g <- exp(0.5 * (quad - sum(xi^2)))

    L <- diag(1 / sqrt(D2t))
    A_tilde <- L %*% t(V) %*% A %*% V %*% L
    xi_new <- L %*% xi_tilde
    h <- sum(diag(A_tilde)) + sum(xi_new * (A_tilde %*% xi_new))

    4 * f * g * h * t - trSigma * f * g
  }

  invisible(capture.output(
    val <- 1/K * (trSigma + trSigma * pracma::quadinf(integrand, xa = 0, xb = Inf)$Q)
  ))

  return(val)
}
