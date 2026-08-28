


simula.internal.poisson <- function(i,
                                    size,
                                    beta0,
                                    optvalue,
                                    method,
                                    yout = NULL,
                                    xout = NULL,
                                    epsilon,
                                    folder,
                                    cc,
                                    approx) {
  set.seed(i)
  p <- length(beta0) - 1
  ##  cat(i, "\n")
  dati <-
    generate(
      ns = size,
      p,
      beta0,
      epsilon = epsilon,
      xout = xout,
      yout = yout
    )
  if (method == "mpit") {
    ini <- iniMPIT(x = dati$x,
                   y = dati$y,
                   optvalue = optvalue)$beta
    resu <-
      optim(
        ini,
        losspoissonMPIT,
        method = "L-BFGS-B",
        optvalue = optvalue,
        x = dati$x,
        y = dati$y,
        approx=FALSE
      )$par
    const <- optvalue
  }
  if (method == "mpitapprox") {
    ini <- iniMPIT(x = dati$x,
                   y = dati$y,
                   optvalue = optvalue)$beta
    resu <-
      optim(
        ini,
        losspoissonMPIT,
        method = "L-BFGS-B",
        optvalue = optvalue,
        x = dati$x,
        y = dati$y,
        approx=TRUE
      )$par
    const <- optvalue
  }
  if (method == "ml") {
    resu <- glm(y ~ x - 1, data = dati, family = "poisson")$coefficients
    const <- ""
  }
  if (method == "mt") {
    control <- glmrobMT.control(
      cw = cc,
      nsubm = 500,
      acc = 1e-06,
      maxit = 200
    )
    resu <-
      glmrob(
        y ~ x - 1,
        data = dati,
        family = "poisson",
        method = "MT",
        control = control
      )$coefficients
    const <- cc
  }
  if (method == "hql") {
    resu <-
      glmrob(y ~ x - 1, data = dati, family = "poisson")$coefficients
    const <- ""
  }
  
  #   Save initial estimates in a **single row**
  write.table(
    t(resu),
    file = file.path(
      folder,
      paste0(
        method,
        const,
        "_",
        "_size",
        size,
        "_p",
        p,
        "_epsilon",
        epsilon * 100,
        "_yout",
        yout,
        ".txt"
      )
    ),
    append = TRUE,
    row.names = FALSE,
    col.names = FALSE,
    quote = FALSE,
    sep = " "
  )
}


simula.internal.binomial <- function(i,
                                     size,
                                     beta0,
                                     optvalue,
                                     method,
                                     cc,
                                     xout = NULL,
                                     yout = NULL,
                                     nout,
                                     folder) {
  set.seed(i+5000)
  p <- length(beta0) - 1
  ##  cat(i, "\n")
  dati <-
    generate_logistic(
      ns = size,
      p,
      beta0,
      nout = nout,
      xout = xout,
      yout = yout
    )
  x <- dati$x
  y <- dati$y
  if (method == "ml") {
    const=""
    try({
      ajustelog <- glm(y ~ x - 1, family = "binomial")
      resu <- ajustelog$coefficients
    }, silent = TRUE)
  }
  if (method == "wml" | method == "mpit" | method == "wmpit"|
      method == "mpitapprox" | method == "wmpitapprox") {
    const=""
    try({
      ini <- logregWML(x[, -1], y)
      resu <- ini$coefficients
    }, silent = TRUE)
  }
  if (method  ==  "mpit") {
    const <- optvalue*100
    try({
      final <-
        optim(
          ini$coefficients,
          lossbinomMPIT,
          method = "L-BFGS-B",
          optvalue = optvalue,
          x = x,
          y = y)
      resu <- final$par
    }, silent = TRUE)
  }
  if (method  ==  "mpitapprox") {
    const <- optvalue*100
    try({
      final <-
        optim(
          ini$coefficients,
          lossbinomMPIT,
          method = "L-BFGS-B",
          optvalue = optvalue,
          x = x,
          y = y, approx=TRUE)
      resu <- final$par
    }, silent = TRUE)
  }
  if (method == "wmpit") {
    const <- optvalue*100
    try({
      ww <- ini$xweights
      wfinal <-
        optim(
          ini$coefficients,
          lossbinomMPIT,
          method = "L-BFGS-B",
          optvalue = optvalue,
          x = x[ww, ],
          y = y[ww]
        )
      resu <- wfinal$par
    }, silent = TRUE)
  }
  if (method == "wmpitapprox") {
    const <- optvalue*100
    try({
      ww <- ini$xweights
      wfinal <-
        optim(
          ini$coefficients,
          lossbinomMPIT,
          method = "L-BFGS-B",
          optvalue = optvalue,
          x = x[ww, ],
          y = y[ww], approx = TRUE
        )
      resu <- wfinal$par
    }, silent = TRUE)
  }
  if (method  ==  "by") {
    const <- cc
    try(by1 <- logregBY(x[, -1], y, const = cc), TRUE)
    as.numeric(try(resu <- by1$coef, TRUE))
    if (sum(is.na(resu)  >=  1))
    {
      resu <- t(resu)
    }
  }
  if (method == "wby") {
    const <- cc
    try(wby1 <- logregWBY(x[, -1], y, const=cc), TRUE)
    as.numeric(try(resu <- wby1$coef, TRUE))
    if (sum(is.na(resu)  >=  1)) {
      resu <- t(resu)
    }
  }
  
  ## Save Results
  write.table(
    t(resu),
    file = paste0(
      folder,
      "/",method, const,
      "_zout",
      zout,
      ".txt"
    ),
    row.names  =  FALSE,
    col.names  =  FALSE,
    na  =  "NA",
    append  =  TRUE
  )
}
