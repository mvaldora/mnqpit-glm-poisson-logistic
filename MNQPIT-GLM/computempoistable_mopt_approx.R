#rm(list = ls())
library(RobStatTM)
library(mvtnorm)
source("rho_approx_2.R")

## poisson
# computes E_mu0(rho( qnorm ( E(  tP(y, u, mu)) |y)))
mpoisaux3opt <- function(mu, mu0, optvalue=0.95){
  #espcony computes  rho( qnorm( E(t(y, u, mu) |y)  )) 
  espcondy <- function(y){
    tz <- qnorm(ppois(y, mu) - 1/2 * dpois(y, mu))
    rhoapprox(tz, cc=cc[13])
  }
  espcondy <- Vectorize(espcondy)
  yes <- 0:qpois(1-exp(-10), mu0)
  sum(espcondy(yes) * dpois(yes, mu0))
}


mpois3opt95 <- function(lambda0){
  optimize(mpoisaux3opt, mu0=lambda0,
           optvalue = 0.95,
           lower = max(0.00001, lambda0/3),
           upper=3*lambda0)$minimum
}

if(FALSE){
lambdas <- seq(0.01, 10, 0.1)
mpois3mopt95lambdas <- 0
ll <- length(lambdas)
for(i in 1:ll){ 
print(i)                                                                                                                                                 
  mpois3mopt95lambdas[i] <- mpois3opt95(lambdas[i])
}


plot(lambdas[1:i], mpois3mopt95lambdas[1:i], type = "l")
abline(0,1, col =2)

mpoismopt95 <- mpois3mopt95lambdas

write.table(cbind(lambdas[1:i], mpoismopt95[1:i]),
            file="mpoismoptapprox95.txt")
}
