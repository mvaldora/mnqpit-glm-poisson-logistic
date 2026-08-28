
lossbinomMPIT <- 
  function(bbeta, x, y, optvalue, approx=FALSE){
    #print(bbeta)
    ns <- length(y)
    p <- ncol(as.matrix(x))
    mu <- expit(x %*% bbeta)
    ty1 <- function(yy, mmu){
      pbinom(yy, 1, mbinom.approx(mmu)) - 0.5 * dbinom(yy, 1, mbinom.approx(mmu))
    }
    ty2 <- sapply(1:ns, function(ity2) ty1(y[ity2], mu[ity2]))
    tt<-ty2
    ty2[tt>1-10^(-7)] <- 1-10^(-7)
    ty2[tt<10^(-7)] <- 10^(-7)
    ty <- qnorm(ty2)
    if(approx){
      ans <- sum(rhoapprox(ty, cc=cc[13]))
    }else{
      ans<-sum(RobStatTM::rho(ty, cc=mopt(optvalue), family="mopt"))
    }
    ans
   # print(ans)
    ans
  }



