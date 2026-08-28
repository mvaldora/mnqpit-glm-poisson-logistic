rm(list = ls())
library(RobStatTM)
library(mvtnorm)
source("rho_approx_2.R")


mbinomaux3opt <- function(mu, mu0, optvalue=0.95){
  #espcony computes  rho( qnorm( E(t(y, u, mu) |y)  )) 
  espcondy <- function(y){
    tz <- qnorm(pbinom(y, 1, mu) - 1/2 * dbinom(y, 1, mu))
    #RobStatTM::rho(tz, cc=mopt(optvalue), family="mopt")
    rhoapprox(tz, cc=cc[13])
  }
  espcondy <- Vectorize(espcondy)
  yes <- 0:1
  sum(espcondy(yes) * dbinom(yes, 1, mu0))
}


mbinom3opt <- function(mu0, optvalue){
  optimize(mbinomaux3opt, mu0=mu0, optvalue=optvalue,
           lower = 0, upper=1)$minimum
}

if(FALSE){
mus <- seq(0, 1, 0.01)
ll <- length(mus)
mbinomoptmus95 <- 0
for(i in 1:ll){
  print(i)                                                                                                                                                 
  mbinomoptmus95[i] <- mbinom3opt(mus[i], 0.95)
}
#plot(mus, mbinomoptmus95[1:ll])
#abline(0,1)
write.table(cbind(mus, mbinomoptmus95[1:ll]),
            file="mbinommoptapprox95.txt")
}
