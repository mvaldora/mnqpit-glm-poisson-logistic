p <- 5
ns <- 100
beta0 <- matrix(c(0, 1, 0, 0, 0, 0))

generate <- function(ns, p, beta0, epsilon = 0, xout, yout) {
  x <- cbind(1, rmvnorm(ns, mean = rep(0, p)))
  y <- rpois(ns, exp(x %*% matrix(beta0)))
  if (epsilon > 0) {
    nout <- floor(epsilon * ns)
    iout <- sample(1:ns, nout)
    x[iout, ] <- matrix(rep(xout, each = nout), nrow = nout)
    y[iout] <- yout
  }
  smpl <- list(x = x, y = y)
  smpl
}

generate_logistic <- function(ns, p, beta0, nout, xout, yout) {
  x <- cbind(1, rmvnorm(ns, mean = rep(0, p)))  # Generate covariates
  prob <- expit(x %*% matrix(beta0))  # Compute probabilities using the expit function
  y <- rbinom(ns, size = 1, prob = prob)  # Generate binary responses
  if (nout > 0) {
    iout <- sample(1:ns, nout)
    x <- rbind(x, matrix(rep(xout, each = nout), nrow = nout))  # Inject outliers in x
    y <- c(y, rep(yout, nout))  # Inject outliers in y
  }
  list(x = x, y = y)
}


expit <- function(x){1 / (1 + exp(-x))}
logit <- function(p){log(p / (1 - p))}
