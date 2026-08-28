library(robustbase)
library(mvtnorm)
library(RobStatTM)

setwd("C:/Users/Graciela/Dropbox/Trabajos/MI regresion/simu_mayo2025/funciones")
source("lossbinomMPIT.R")
source("iniMPIT.R")
source("generation.R")
source("losspoissonMPIT.R")
source("simu_functions.R")
source("rho_approx_2.R")
## m function
mbinom <- read.table(file = "mbinommoptapprox95.txt")
mbinom.approx <-
  splinefun(mbinom[, 1], mbinom[, 2], method = "monoH.FC")

setwd("C:/Users/Graciela/Dropbox/Trabajos/MI regresion/simu_mayo2025/logistica")

nrep <- 1000
############ binomial ###############
allsizes <- c(100)
allnouts <- c(10)
cont <- "croux"
allps <- c(5)
allmethods <-  c("mpit" ,  "wmpit", "ml", "by",  "wml", "wby")
allzouts <- seq(0.5, 4.5, 1)
optvalue = 0.95
cc <- 2.5
size <- allsizes[1]
for (nout in allnouts) {
  if(nout == 0){
    allzouts <- "none"
  }else{
    allzouts <- seq(0.5, 4.5, 1)
  }
  for (p in allps) {
    foldername<- paste0("simucroux_p",p, "semilla5000masi")
    dir.create(foldername, showWarnings = FALSE)
    for( method in allmethods){
      for (zout in allzouts) {
        if (cont == "bergesio") {
          ## Bergesio's contamination
          bbeta0 <- c(0, 1,-1)
          xout <- c(1, rnorm(1, zout, 0.2), rnorm(1,-zout, 0.2))
          ### falta poner cuanto vale y
        }
        if (cont == "croux") {
          ## croux's contamination
          bbeta0 <- c(0, 2, 2)
          if (p > 2) {
            bbeta0 <- c(0, 2, 2, rep(0, p - 2))
          }
          if(nout>0){
            xout <- c(1, rep(zout, p))
            yout <- 0
          }
        }
        
        for (irep in 1:nrep) {
          print(irep)
          set.seed(irep)
          simula.internal.binomial(i = irep,
                                   size = size,
                                   beta0 = bbeta0,
                                   optvalue = optvalue,
                                   method = method,
                                   cc = cc,
                                   xout = xout,
                                   yout = yout,
                                   nout = nout,
                                   folder = foldername)
        }
      }
    }
  }
}
