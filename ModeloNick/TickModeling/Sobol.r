require(ibr)
require(qrng)

T_max <- 1000

S <- rep(0,T_max)
I <- rep(0,T_max)
FI <- rep(0,T_max)

p_infect <- 0.0015
nu       <- 0.07

q <- 0.1

FF <- function(x,mu,alpha){
  u <- alpha*(x-mu)
  f <- exp(u)/(1+exp(u))
  return(f)
}

alpha <- 0.1
lambda0 <- 5

nsim <- 100

# random sample
mu <- sample(seq(5,125,by=2), nsim, replace=T)
q <- sample(seq(0.001,0.2,by=0.01), nsim, replace=T)
AA <- rep(0,nsim)

# Sobol
sb <- sobol(n=nsim,2,"Owen")
mu <- 5+sb[,1]*120
q  <- 0.001+sb[,2]*0.1999

for ( i in 1:nsim){

  lambda <- lambda0*(1-FF(0,mu[i],alpha))
  I[1]  <- rpois(1,q[i]*lambda)
  S[1]  <- rpois(1,(1-q[i])*lambda)
  
for ( k in 2:T_max ){
  N <- S[k-1] + I[k-1]
  lambda <- lambda0*(1-FF(N,mu[i],alpha))
  Z  <- rpois(1,q[i]*lambda)
  W  <- rpois(1,(1-q[i])*lambda)
  V  <- rbinom(1,S[k-1],1-exp(I[k-1]*log(1-p_infect)))
  U1 <- rbinom(1,S[k-1]-V,nu)
  U2 <- rbinom(1,I[k-1],nu)
  S[k] <- S[k-1] + W -V -U1
  I[k] <- I[k-1] + Z + V - U2
  FI[k] <- U2/(U1+U2)
}
  AA[i] <- mean(FI, na.rm=T)
}

#

ffit <- ibr(AA~mu+q, smoother="tps")

mmu <- seq(5,120,by=1)
qq  <- seq(0.01,0.2,b=0.005)
grid_df <- expand.grid(mu=mmu, q=qq)
Ahat <- predict( ffit, newdata=grid_df )
AM <- matrix(Ahat,
             length(mmu),
             length(qq),
             byrow=F)

image(mmu,qq,AM,
      col = hcl.colors(20, "YlOrRd", rev = TRUE))
contour(mmu,qq,AM,add=T)

points(mu,q,pch=20,cex=0.5)

