library("plot3D")
library("MASS")

linKern <- function(x, y, param){
  # input:
  #  x,y: input vectors
  #  param: parameters (sigma)
  # output:
  #  kern: covariance matrix cov(x,y)
  sigma <- param[1]
  kern <- sigma^2*outer(x, y, '*')
  return(kern)
}

cosKern <- function(x, y, param){
  # input:
  #  x,y: input vectors
  #  param: parameters (sigma,theta)
  # output:
  #  kern: covariance matrix cov(x,y)
  sigma <- param[1]
  theta <- param[2]
  dist <- outer(x/theta, y/theta, '-')
  kern <- sigma^2*cos(dist)
  return(kern)
}

expKern <- function(x, y, param){
  # input:
  #  x,y: input vectors
  #  param: parameters (sigma,theta)
  # output:
  #  kern: covariance matrix cov(x,y)
  sigma <- param[1]
  theta <- param[2]
  dist <- outer(x/theta, y/theta, '-')
  kern <- sigma^2*exp(-abs(dist))
  return(kern)
}

mat5_2Kern <- function(x, y, param){
  sigma <- param[1]
  theta <- param[2]
  dist <- sqrt(5)*abs(outer(x/theta, y/theta, '-'))
  kern <- sigma^2*(1+dist+(1/3)*dist^2)*exp(-dist)
  return(kern)
}

mat3_2Kern <- function(x, y, param){
  sigma <- param[1]
  theta <- param[2]
  dist <- sqrt(3)*abs(outer(x/theta, y/theta, '-'))
  kern <- sigma^2*(1+dist)*exp(-dist)
  return(kern)
}

Squared_expKern <- function(x, y, param){
  sigma <- param[1]
  theta <- param[2]
  dist <- outer(x/theta, y/theta, '-')
  kern <- sigma^2*exp(-(1/2)*dist^2)
  return(kern)
}




X <- seq(0, 1, length.out=100)
param <- c(1, 1)
k1 = mat5_2Kern(X, X, param)
image2D(k1, theta = 0, xlab = "x", ylab = "y")


samples <- t(mvrnorm(n=5,mu=rep(0,100),Sigma = k1))
matplot(X,samples,type="l",main="sample paths",ylab="")

# theta = changement de scale
for (sigma in seq(1,5,1)){
  param <- c(1, sigma)
  k1 = mat5_2Kern(X, X, param)
  image2D(k1, theta = 0, xlab = "x", ylab = "y")
  samples <- t(mvrnorm(n=5,mu=rep(0,100),Sigma = k1))
  matplot(X,samples,type="l",main="sample paths",ylab="")
}
param <- c(1,0.5)

k1 = mat5_2Kern(X, X, param)
samples <- t(mvrnorm(n=5,mu=rep(0,100),Sigma = k1))
matplot(X,samples,type="l",main="sample paths",ylab="")

k2 <- Squared_expKern(X,X,param)
samples <- t(mvrnorm(n=5,mu=rep(0,100),Sigma = k2))
matplot(X,samples,type="l",main="sample paths",ylab="")

k3 <- mat3_2Kern(X,X,param)
samples <- t(mvrnorm(n=5,mu=rep(0,100),Sigma = k3))
matplot(X,samples,type="l",main="sample paths",ylab="")

k4 <- expKern(X,X,param)
samples <- t(mvrnorm(n=5,mu=rep(0,100),Sigma = k4))
matplot(X,samples,type="l",main="sample paths",ylab="")

# plus nu est grand plus c'est régulier 

X <- seq(0,1,length.out=15)
Y <- X+sin(4*pi*X)

condMean <- function(x,X,Y,kern,param){
  k <- kern(x,X,param)
  k_1 <- kern(X,X,param)
  return (k%*%solve(k_1)%*%Y)
}


condCov <- function(x,X,kern,param){
  k <- kern(x,x,param)
  k_1 <- kern(x,X,param)
  k_2 <- kern(X,X,param)
  return (k-k_1%*%solve(k_2)%*%t(k_1))
}

x <- seq(0,1,length.out=200)
param <- c(1,0.1)
kern <- mat5_2Kern
mu<-condMean(x,X,Y,kern,param)
Sigma <- condCov(x,X,kern,param)
Var <- diag(Sigma)
Var <- pmax(Var,0)
sdv <- sqrt(Var)
upper <- mu + 1.96 * sdv
lower <- mu - 1.96 * sdv
plot(x,x+sin(4*pi*x) , type = "l", lwd = 2, ylim = range(c(lower, upper, x,x+sin(4*pi*x), Y)),
     xlab = "x", ylab = "y", col = "black")
points(X, Y, pch=19, col = "black")
lines(x,mu,col="blue",lwd=2)
lines(x,lower,col="red",lty=2)
lines(x,upper,col="red",lty=2)


condSample <- t(mvrnorm(n=5,mu,Sigma))
matplot(x,condSample,type="l",main="sample paths",ylab="y",
        ylim=c(-1,4),xlim=c(0,1))

#changement de Y -> mauvaise prédiction mais même intervalle de confiance
#Prenant le cas Y=0


