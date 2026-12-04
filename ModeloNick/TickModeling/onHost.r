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

mu <- seq(5,125,by=2)
AA <- rep(0,length(mu))
alpha <- 0.1
lambda0 <- 5


for ( i in 1:length(mu)){

  lambda <- lambda0*(1-FF(0,mu[i],alpha))
  I[1]  <- rpois(1,q*lambda)
  S[1]  <- rpois(1,(1-q)*lambda)
  
for ( k in 2:T_max ){
  N <- S[k-1] + I[k-1]
  lambda <- lambda0*(1-FF(N,mu[i],alpha))
  Z  <- rpois(1,q*lambda)
  W  <- rpois(1,(1-q)*lambda)
  V  <- rbinom(1,S[k-1],1-exp(I[k-1]*log(1-p_infect)))
  U1 <- rbinom(1,S[k-1]-V,nu)
  U2 <- rbinom(1,I[k-1],nu)
  S[k] <- S[k-1] + W -V -U1
  I[k] <- I[k-1] + Z + V - U2
  FI[k] <- U2/(U1+U2)
}
  AA[i] <- mean(FI, na.rm=T)
}
  
plot(mu,AA,ylim=c(0.07,max(AA)))  
  
lines( lowess(mu,AA) )
abline(h=q,lty=3)
