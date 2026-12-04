T_max <- 1000
N_pop <- 1000
n_sim <- 200
S <- matrix(0, T_max, n_sim)
I <- matrix(0, T_max, n_sim)
R <- rep(0, T_max)

p_infect <- 0.00004
p_recov <- 0.025

#set.seed(614)

for ( i in 1:n_sim ){
I[1,i] <- 3
S[1,i] <- N_pop - I[1,i]

for (k in 2:T_max) {
  pp <- 1 - exp(I[k - 1,i] * log(1 - p_infect))
  Vk <- rbinom(1, S[k - 1,i], pp)
  Uk <- rbinom(1, I[k - 1,i], p_recov)
  
  S[k,i] <- S[k - 1,i] - Vk
  I[k,i] <- I[k - 1,i] + Vk - Uk
}

}

plot(c(0,T_max), range(I), type="n",
     xlab="time", ylab="incidence")

for ( k in 1:n_sim) lines(1:T_max,I[,k])


# deterministic process
beta <- N_pop*p_infect
gamma <- p_recov

# sir
dt <- 0.01
t_time <- seq(0,T_max,by=dt)
nt <- length(t_time)
Sd <- rep(0,nt)
Id <- rep(0,nt)
Sd[1] <- N_pop-3
Id[1] <- 3
for ( k in 2:nt ){
  Sd[k] <- Sd[k-1] - beta * (Sd[k-1]/N_pop) * Id[k-1] * dt
  Id[k] <- Id[k-1] + beta * (Sd[k-1]/N_pop) * Id[k-1] * dt - gamma *Id[k-1] * dt
}

lines(t_time,Id,col=3,lwd=3)

# average
Im <- apply(I,1,mean)
lines(1:T_max,Im,col=2,lwd=3)

threshold <- 20
tt <- apply(I,2,FUN=function(x) min(which(x > threshold)))

idx <- tt < T_max
Im2 <- apply(I[,idx],1,mean)
lines(1:T_max,Im2,col=4,lwd=4)

tt[!idx] <- 0

hist(tt)





