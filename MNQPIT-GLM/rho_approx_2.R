b95 <- scan("b95.txt")
b_hat <- b95[-1]
b95 <- c(0, b_hat)
# Compute polynomial derivatives
# b is the vector of coefficients
poly1 <- function(x, b=b95){ 
  sum(x^(0:16)*b)
  }
coefpolyprime <- function(b){
  b[-1]*(1:(length(b)-1))
}
b <- b95
b95prime <- coefpolyprime(b) 
b95prime2 <- coefpolyprime(b95prime)
b95prime3 <- coefpolyprime(b95prime2)

poly1prime <- function(x){ 
  sum(x^(0:15)*b95prime)
}
poly1prime2 <- function(x){ 
  sum(x^(0:14)*b95prime2)
}
poly1prime3 <- function(x){ 
  sum(x^(0:13)*b95prime3)
}

poly <- function(x){
  sapply(x, poly1)
}

polyprime <- function(x){
  sapply(x, poly1prime)
}
polyprime2 <- function(x){
  sapply(x, poly1prime2)
}
polyprime3 <- function(x){
  sapply(x, poly1prime3)
}
if(FALSE){
## test poly95prime
x <- 1
sum(b_hat[1] , b_hat[2] * 2* x ,
      b_hat[3] * 3 * x^2 , b_hat[4] * 4 * x^3,
      b_hat[5] * 5 * x^4 , b_hat[6] * 6 * x^5, 
      b_hat[7:16] * (7:16) * x^(6:15))  ==
poly1prime(x)

curve(poly, -3.1, 2.9)
curve(polyprime, -3.1, 3.1)
curve(polyprime2, -3, 3)
curve(polyprime3, -3, 3)
}
#########
cc95 <- mopt(0.95)[13]
b95 <- c(0, b_hat)
rhoapprox1 <- function(x, cc=cc95){
    ans <- poly(x) * (abs(x)<=cc95) +
      as.numeric(abs(x)>cc95)
  as.numeric(ans)
}
rhoapprox <- function(x, cc=cc95){
  sapply(x, rhoapprox1, cc=cc)
}
rhoprimeapprox1 <- function(x, cc=cc95){
    ans <- polyprime(x) * 
      (abs(x)<=cc95)
  as.numeric(ans)
}
rhoprimeapprox <- function(x, cc=cc95){
  sapply(x, rhoprimeapprox1, cc=cc)
}
rhoprime2approx1 <- function(x, cc=cc95){
    ans <- polyprime2(x) *
      (abs(x)<=cc95)
  as.numeric(ans)
}
rhoprime2approx <- function(x, cc=cc95){
  sapply(x, rhoprime2approx1, cc=cc)
}
rhoprime3approx1 <- function(x, cc=cc95){
  ans <- polyprime3(x) *
    (abs(x)<=cc95)
  as.numeric(ans)
}
rhoprime3approx <- function(x, cc=cc95){
  sapply(x, rhoprime3approx1, cc=cc)
}

if(FALSE){
curve(rhoapprox, -3.2, 3.2)
curve(rhoprimeapprox, -3.2, 3.2)
curve(rhoprime2approx, -3.2, 3.2)
curve(rhoprime3approx, -3.2, 3.2)
}
