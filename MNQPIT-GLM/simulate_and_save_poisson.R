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
## Outliers
mpoisson <- read.table(file = "mpoismoptapprox95.txt")
mpois.approx <-
  splinefun(mpoisson[, 1], mpoisson[, 2], method = "monoH.FC")
losspoissonMPIT <- losspoissonMPIT2

setwd("C:/Users/Graciela/Dropbox/Trabajos/MI regresion/simu_mayo2025/poisson")


nrep <- 1000
n <- 100  # Sample size
epsilon <- 0.1

############ poisson ###############
#### simu1 #########################
allsizes <- c(100)
alllevels <- c(0.1)
allps <- c(5)
allmodels <- c(3)
optvalue = 0.95; cc <- 10
size <- allsizes
level <- alllevels
p <- allps
allyouts1 <- c(0:5, 10, 30, 35, 40, 45, 100, 200, 300, 400)
allyouts2 <- c(seq(0, 100, 10), 200, 300, 400, 600, 800)
allyouts3 <- c(seq(0, 20,5), seq(30, 100, 10))
allyouts4 <- c(seq(0, 20,5), seq(30, 50, 10))
xout <- c(1, 3, 0, rep(0, p - 2))

allmethods <- c("mpitapprox","mt", "ml", "hql")
for (method in allmethods) {
  for (model in allmodels) {
    if (model == 1) {
      bbeta0 <- c(0, 1, rep(0, p - 1))
    }
    if (model == 2) {
      bbeta0 <- c(2, 1, rep(0, p - 1))
    }
    if(model == 3){
      bbeta0 <- c(1.7, 1/3, 0, 0, 0, 0)
    }
    if(model == 4){
      bbeta0 <- c(1.5, 0.1, 0.1, 0.1, 0.1, 0.1)
    }
    if (!dir.exists(paste0("simu_poisson_model", model,"x0130"))) {
      dir.create(paste0("simu_poisson_model", model,"x0130"), recursive = TRUE)
    }
    folderpoisson <- paste0("simu_poisson_model", model,"x0130")
    for (level in alllevels) {
      if (level == 0) {
        allyouts <-  "none"
      } else{
        allyouts <- get(paste0("allyouts", model))
      }
      for (yout in allyouts) {
        for (irep in 1:nrep) {
          print(irep)
          set.seed(irep)
          simula.internal.poisson(
            i = irep,
            size = size,
            method = method,
            beta0 = bbeta0,
            optvalue = optvalue,
            yout = yout,
            xout = xout,
            epsilon = level,
            folder = folderpoisson,
            cc = cc,
            approx=TRUE
          )
        }
      }
    }
  }
}
