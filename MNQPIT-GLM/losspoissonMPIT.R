losspoissonMPIT <- 
  function(bbeta, x, y, optvalue, approx=FALSE){
    ns <- nrow(x)
    p <- ncol(x) -1
    mu <- exp(x %*% bbeta)
    ty1 <- function(yy, mmu){
      ppois(yy, mpois.approx(mmu)) - 0.5 * dpois(yy, mpois.approx(mmu))
    }
    ty2 <- sapply(1:ns, function(ity2) ty1(y[ity2], mu[ity2]))
    tt<-ty2
    ty2[tt>1-10^(-7)] <- 1-10^(-7)
    ty2[tt<10^(-7)] <- 10^(-7)
    ty <- qnorm(ty2)
    if(approx){
      ans <- sum(rhoapprox(ty, cc=cc[13]))
    }else{
      ans <- sum(RobStatTM::rho(ty, cc=mopt(optvalue), family="mopt"))
    }
    ans
}
