# James-Stein estimator risk
jsRisk <- function(sigma, mu) {

  # component functions
  f <- function(t) {
    prod(1 + 2*t*B)^(-1/2)
  }
  g <- function(t) {
    exp(1/2*(sum(xi^2/(1 + 2*t*sigma)) - sum(xi^2)))
  }
  h <- function(t) {
    sum(sigma^3/(1 + 2*t*sigma) + sigma^3*xi^2/(1 + 2*t*sigma)^2)
  }

  # integrand function
  integrand <- function(t) {
    (K + 2) * f(t) * g(t) * h(t) * t^(q - 1) - 2 * sum(sigma^2) * f(t) * g(t)
  }

  # compute preliminaries
  xi <- sigma^(-1/2)*mu
  K <- length(xi)

  # construct the matrices
  A <- diag(sigma^3)
  B <- diag(sigma)
  p <- 1
  q <- 2

  # return the integral
  invisible(capture.output(val <- 1/K*(sum(sigma) +
                                         (K - 2)/gamma(q)*(pracma::quadinf(integrand, xa = 0, xb = Inf)$Q))))
  return(val)
}

# wrapper function to provide the variances
jsRiskWrapper <- function(ns, tau, V, ctrlArm = TRUE) {

  # compute preliminaries
  if(ctrlArm) {
    K <- length(tau) - 1
    sigma <- (V/ns)[-1] + (V/ns)[1]
    mu <- (tau[-1] - tau[1])

  } else {
    K <- length(tau)
    sigma <- (V/ns)
    mu <- tau
  }

  jsRisk(sigma, mu)
}


# James-Stein estimator risk gradient
jsRiskGradient <- function(sigma, mu) {

  # component functions
  f <- function(t) {
    prod(1 + 2*t*B)^(-1/2)
  }
  df <- function(t, index) {
    -f(t)*1/(1 + 2*t*sigma[index])*t
  }

  g <- function(t) {
    exp(1/2*(sum(xi^2/(1 + 2*t*sigma)) - sum(xi^2)))
  }
  dg <- function(t, index) {
    g(t)*2*((xi^2 * sigma * t^2)/(2*t*sigma + 1)^2)[index]
  }

  h <- function(t) {
    sum(sigma^3/(1 + 2*t*sigma) + sigma^3*xi^2/(1 + 2*t*sigma)^2)
  }
  dh <- function(t, index) {
    (sigma^2*(4*t*sigma + 3)/(2*t*sigma + 1)^2 +
       2*xi^2*sigma^2/(2*t*sigma + 1)^3)[index]
  }

  # integrand functions
  integrand2 <- function(t) {
    f(t)*g(t)
  }

  # full grad integrand
  gradIntegrand <- function(t, index, K, sigma) {
    df(t, index)*g(t)*((K^2 - 4)*h(t)*t - 2*(K - 2)*sum(sigma^2)) +
      f(t)*dg(t, index)*((K^2 - 4)*h(t)*t - 2*(K - 2)*sum(sigma^2)) +
      f(t)*g(t)*((K^2 - 4)*dh(t, index)*t)
  }

  # compute preliminaries
  xi <- sigma^(-1/2)*mu
  K <- length(xi)

  # construct the matrices
  A <- diag(sigma^3)
  B <- diag(sigma)
  p <- 1
  q <- 2

  # compute the derivative
  invisible(capture.output(
    val <- 1/K*(1 -
                  4*(K - 2)*sigma*pracma::quadinf(integrand2, xa = 0, xb = Inf)$Q +
                  sapply(1:K, FUN = function(i) {
                    pracma::quadinf(gradIntegrand, xa = 0, xb = Inf, index = i, K = K, sigma = sigma)$Q
                  }))
  ))

  # return the integral
  return(val)
}


# wrapper function to provide the gradient in terms of variances
jsRiskWrapperGradient <- function(ns, tau, V, ctrlArm = TRUE) {

  # compute preliminaries
  if(ctrlArm) {
    K <- length(tau) - 1
    sigma <- (V/ns)[-1] + (V/ns)[1]
    mu <- (tau[-1] - tau[1])

  } else {
    K <- length(tau)
    sigma <- (V/ns)
    mu <- tau
  }

  # get gradient in terms of sample sizes
  as.numeric(rbind(rep(-V[1]/ns[1]^2, K), diag(-V[-1]/ns[-1]^2)) %*% jsRiskGradient(sigma, mu))
}

# gradient descent function
gradDescent <- function(start, ns, tau, V, lr = 2e6, eps = 1e-8, ctrlArm = TRUE, print = FALSE) {

  # preliminaries
  pt <- start
  diffMag <- Inf

  # iteration loop
  while(diffMag > eps) {

    if(print)
      print(as.numeric(jsRiskWrapper(pt, tau, V)))

    # get the gradient descent step
    g <- jsRiskWrapperGradient(pt, tau, V)
    newpt <- pt - lr*g

    # project onto the constraint set
    newpt <- round_preserve_sum(newpt - 1/(K + 1)*(sum(newpt) - sum(start)))

    diffMag <- sum((newpt - pt)^2)
    pt <- newpt
  }

  return(pt)
}


gradDescent.stepSize <- function(start, ns, tau, V, stepSizes = 10^seq(from = -2, to = 9, by = 0.5),
                                 eps = 1e-1, ctrlArm = TRUE, print = FALSE) {

  # preliminaries
  pt <- start
  diffMag <- Inf

  # iteration loop
  while(diffMag > eps) {

    if(print)
      print(as.numeric(jsRiskWrapper(pt, tau, V)))

    g <- jsRiskWrapperGradient(pt, tau, V)
    options <- lapply(stepSizes, FUN = function(s) {

      # get the new point and its risk
      newpt <- pt - s*g
      newpt <- newpt - 1/(K + 1)*(sum(newpt) - sum(start)) # project onto constraints

      if(min(newpt) < 0)
        list(pt = newpt, risk = Inf)
      else
        list(pt = newpt, risk = jsRiskWrapper(newpt, tau, V))
    })

    newpt <- options[[which.min(sapply(options, FUN = function(x) {x$risk}))]]$pt
    diffMag <- sum((newpt - pt)^2)
    pt <- newpt
  }

  return(pt)
}

# function to round while preserving unit tally
round_preserve_sum <- function(x, digits = 0) {
  up <- 10^digits
  x <- x * up
  y <- floor(x)
  indices <- tail(order(x - y), round(sum(x)) - sum(y))
  y[indices] <- y[indices] + 1
  y / up
}

# mean risk functions
meanRisks <- function(runningResults, causalEffects) {

  # constants
  N <- length(runningResults)
  K <- length(runningResults[[1]]$diffInMeansEsts)

  # difference in means estimates approach
  diffEsts <- matrix(
    t(sapply(runningResults, FUN = function(x) {x$diffInMeansEsts})),
    ncol = K, nrow = N, byrow = FALSE
  )

  diffEstRisks <- rowSums(
    (diffEsts - matrix(causalEffects, ncol = K, nrow = N, byrow = TRUE))^2
  )

  # J-S approach
  sigmaEsts <- matrix(
    t(sapply(runningResults, FUN = function(x) { x$diffInMeansVars})),
    ncol = K, nrow = N, byrow = FALSE
  )
  shrinkageFactors <- (1 - (K - 2) * sigmaEsts /
                      matrix(rowSums(diffEsts^2), ncol = K, nrow = N))
  jsEsts <- shrinkageFactors * diffEsts
  jsEstRisks <- rowSums(
    (jsEsts - matrix(causalEffects, ncol = K, nrow = N, byrow = TRUE))^2
  )
  diffEsts <- t(sapply(runningResults, FUN = function(x) {x$diffInMeansEsts}))
  diffEstRisks <- rowSums(
    (diffEsts - matrix(causalEffects, ncol = K, nrow = N, byrow = TRUE))^2)

  # J-S approach
  sigmaEsts <- t(sapply(runningResults, FUN = function(x) {x$diffInMeansVars}))
  shrinkageFactors <- (1 - (K - 2) * sigmaEsts /
                      matrix(rowSums(diffEsts^2), ncol = K, nrow = N))
  jsEsts <- shrinkageFactors * diffEsts
  jsEstRisks <- rowSums(
    (jsEsts - matrix(causalEffects, ncol = K, nrow = N, byrow = TRUE))^2
  )

  return(list(diffEstRisks = diffEstRisks, jsEstRisks = jsEstRisks))
}


# wrapper function for risk with C++ implementation
jsRiskWrapper.rcpp <- function(ns, tau, V, ctrlArm = TRUE) {

  # compute preliminaries
  if(ctrlArm) {
    K <- length(tau) - 1
    sigma <- (V/ns)[-1] + (V/ns)[1]
    mu <- (tau[-1] - tau[1])

  } else {
    K <- length(tau)
    sigma <- (V/ns)
    mu <- tau
  }

  # compute the risk
  xi <- sigma^(-1/2)*mu
  1/K*(sum(sigma) + (K - 2)*integrateFGH(0, Inf, sigma, xi)$approximate)
}

# data wrangling for plotting
processPlotData <- function(riskData)
{
  out <- list()

  out$riskPlotData <- riskData %>%
    pivot_longer(cols = -unit) %>%
    mutate(design = name) %>%
    separate(name, c("estimator", "allocation"), sep = "EstRisks") %>%
    relocate(design, .after = unit) %>%
    mutate(allocation = str_sub(allocation, start = 2, end = 5)) %>%
    mutate(estimator = forcats::as_factor(estimator)) %>%
    mutate(allocation = forcats::as_factor(allocation)) %>%
    mutate(Estimator = forcats::fct_recode(
      estimator,
      "Difference in Means" = "diff",
      "James-Stein" = "js"
    )) %>%
    mutate(Allocation = forcats::fct_recode(
      allocation,
      "Equal Allocation" = "eq",
      "Neyman Allocation" = "ney",
      "Risk Minimization" = "rm",
      "Risk Minimization with Randomness" = "rmr",
      "Clip-OGD" = "cogd"
    ))

  out$subtitle <- paste0(
    "Means = ", paste(round(means, 2), collapse = ", "),
    ";\nVariances = ", paste(round(variances, 2), collapse = ", ")
  )

  return(out)
}

# generate a risk plot
createRiskPlot <- function(riskPlotData,
                           title,
                           ylab,
                           st = NULL)
{
  out <- ggplot(
    riskPlotData,
    aes(x = unit, y = value, group = design,
        color = Allocation, linetype = Estimator)) +
      geom_line() +
      ggtitle(title) +
      ylab(ylab)

  if (!is.null(st))
  {
    out <- out + geom_vline(xintercept = st)
  }

  return(out)
}

# wrapper function with C++ implementation for ht
jsRiskWrapper.rcpp.ht <- function(ps, n, means, meanSqs, ctrlArm = TRUE) {

  # compute preliminaries
  if(ctrlArm) {

    # get the terms corresponding to each arm
    armSqTerms <- meanSqs * colSums(1/ps)

    # get the contrast terms
    contrastTerms <- (means[-1] - means[1])^2

    # put it together
    sigma <- 1/n^2*(armSqTerms[-1] + armSqTerms[1] + 1/n*contrastTerms)
    mu <- (means[-1] - means[1])

  } else {
    browser()
    # K <- length(tau)
    # sigma <- (V/ns)
    # mu <- tau
  }

  # compute the risk
  xi <- sigma^(-1/2)*mu
  1/K*(sum(sigma) + (K - 2)*integrateFGH(0, Inf, sigma, xi)$approximate)
}

# outer wrapper to get derivative (for now)
jsRiskWrapper.rcpp.ht.2 <- function(newp, ps, assmnts, means, meanSqs, ctrlArm = TRUE) {

  combinedp <- rbind(ps, newp)
  n <- sum(assmnts) + 1
  jsRiskWrapper.rcpp.ht(combinedp, n, means, meanSqs, ctrlArm = TRUE)

}

# wrapper function for gradient in HT implementation
jsRiskWrapperGradient.ht <- function(newp, ps, n, means, meanSqs, ctrlArm = TRUE) {

  # should we be appending the candidate p vector or not...
  combinedp <- rbind(ps, newp)
  n <- n + 1

  # compute preliminaries
  if(ctrlArm) {

    # get the terms corresponding to each arm
    armSqTerms <- meanSqs * colSums(1/combinedp)

    # get the contrast terms
    contrastTerms <- (means[-1] - means[1])^2

    # put it together
    sigma <- 1/n^2*(armSqTerms[-1] + armSqTerms[1] + 1/n*contrastTerms)
    mu <- (means[-1] - means[1])

  } else {
    browser()
  }

  # get gradient in terms of p
  as.numeric(1/n^2*rbind(rep(-meanSqs[1]/newp[1]^2, K), diag(-meanSqs[-1]/newp[-1]^2))
             %*% jsRiskGradient(sigma, mu))
}

# wrapper function for gradient in HT implementation with RCPP
jsRiskWrapperGradient.ht.cpp <- function(newp, ps, n, means, meanSqs, ctrlArm = TRUE) {

  # should we be appending the candidate p vector or not...
  combinedp <- rbind(ps, newp)
  n <- n + 1

  # compute preliminaries
  if(ctrlArm) {

    # get the terms corresponding to each arm
    armSqTerms <- meanSqs * colSums(1/combinedp)

    # get the contrast terms
    contrastTerms <- (means[-1] - means[1])^2

    # put it together
    sigma <- 1/n^2*(armSqTerms[-1] + armSqTerms[1] + 1/n*contrastTerms)
    mu <- (means[-1] - means[1])

  } else {
    browser()
  }

  # get gradient in terms of p
  xi <- sigma^(-1/2)*mu
  jsRiskGrad <-  1/K*
    (1 - 4*(K - 2)*sigma*integrateFG(0, Inf, sigma, xi)$approximate +
                  sapply(1:K, FUN = function(i) {
                    integrateGI(0, Inf, B = sigma, xi = xi, index = i)$approximate
                  }))

  # return gradient in terms of p
  as.numeric(1/n^2*rbind(rep(-meanSqs[1]/newp[1]^2, K), diag(-meanSqs[-1]/newp[-1]^2))
             %*% jsRiskGrad)
}

# summary stats
summaryStats <- function(rawData, pos) {

  # extract the samples
  yVals <- sapply(rawData, FUN = function(x) {x$Y})
  wVals <- t(sapply(rawData, FUN = function(x) {x$W}))
  pMat <- t(sapply(rawData, FUN = function(x) {x$pVals}))
  n <- length(yVals)

  # get the horvitz thompson ests
  means <- apply(yVals*wVals/pMat, 2, cumsum)/apply(wVals, 2, length)
  htEsts <- means[,-1] - means[,1]

  # get the horvitz thompson variances
  meanSqs <- apply(yVals^2*wVals/pMat, 2, cumsum)/apply(wVals, 2, length)
  armSqs <- meanSqs * apply(1/pMat, 2, cumsum)
  htVars <- (1/1:n)^2*(armSqs[,-1] + armSqs[,1] + 1/(1:n)*htEsts^2)

  # get the true horvitz thompson variances
  trueMeanSqs <- colMeans(pos^2)
  trueArmSqs <- trueMeanSqs * apply(1/pMat, 2, cumsum)

  trueHtVars <- (1/1:n)^2*(trueArmSqs[,-1] + trueArmSqs[,1] +
                         1/(1:n)*matrix(rep(causalEffects^2, N), nrow = N, ncol = K, byrow = TRUE))

  # return everything
  list(htEsts = htEsts,
       htVars = htVars,
       trueHtVars = trueHtVars)

}

# mean risks function using summary stats
meanRisks_ss <- function(data, causalEffects) {

  # horvitz thompson estimation approach
  htEstRisks <- rowSums(
    (data$htEsts - matrix(causalEffects, ncol = K, nrow = N, byrow = TRUE))^2
  )

  # J-S approach
  shrinkageFactors <- (1 - (K - 2) * data$htVars /
                         matrix(rowSums(data$htEsts^2), ncol = K, nrow = N))
  jsEsts <- shrinkageFactors * data$htEsts
  jsEstRisks <- rowSums(
    (jsEsts - matrix(causalEffects, ncol = K, nrow = N, byrow = TRUE))^2
  )

  # J-S with clipping
  jsclipEsts <- pmax(shrinkageFactors, 0) * data$htEsts
  jsClipEstRisks <- rowSums(
    (jsclipEsts - matrix(causalEffects, ncol = K, nrow = N, byrow = TRUE))^2
  )

  # oracle J-S with clipping
  shrinkageFactors.o <- (1 - (K - 2) * data$trueHtVars /
                         matrix(rowSums(data$htEsts^2), ncol = K, nrow = N))
  jsEsts.o <- shrinkageFactors.o * data$htEsts
  jsEstRisks.o <- rowSums(
    (jsEsts.o - matrix(causalEffects, ncol = K, nrow = N, byrow = TRUE))^2
  )

  return(list(htEstRisks = htEstRisks, jsEstRisks = jsEstRisks,
              jsClipEstRisks = jsClipEstRisks, jsEstRisks.o = jsEstRisks.o))
}

