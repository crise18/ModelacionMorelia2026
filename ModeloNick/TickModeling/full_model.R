# ==============================================================================
# Multi-Scale Stochastic Tick-Borne Disease Model (Matrix & List Tracking)
# Author: Nicolas Hengartner (Adapted for students)
# Description: Simulates multi-generational tick population dynamics and
#              pathogen prevalence, tracking host-level daily trajectories in
#              matrices and archiving each generation in a structured list.
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. CENTRALIZED MODEL PARAMETER LIST
# ------------------------------------------------------------------------------

params_cchfv <- list(
  # Simulation horizon
  n_years  = 25,
  K_days   = 140,       # ~4.5-month spring/summer Hyalomma activity season
  
  # Daily tick dynamics (Hyalomma marginatum)
  lambda_0 = 0.20,      # Active hunter-tick baseline attachment rate
  alpha    = 0.08,      # Saturation steepness
  pi_inf   = 0.02,      # Daily co-feeding / short-viremia transmission probability
  nu       = 1 / 14,    # ~14-day mean adult feeding duration
  mu_Q     = 0.015,     # ~67-day mean off-host survival in warm/dry climate
  
  # Generational reproduction & vertical transmission
  eta      = 100,        # Effective female-adjusted recruits per engorged adult
  f_vert   = 0.05,      # 5% transovarial (vertical) transmission efficiency
  s_E      = 0.10,      # 10% overwinter survival to next season's questing cohort
  
  # Host population dynamics (e.g., wild hares / mixed agro-pastoral hosts)
  K_H      = 60,        # Regional host carrying capacity
  r_host   = 1.2,       # Moderate-to-fast host intrinsic growth rate
  theta_H  = 3.5,       # Inter-annual environmental variability in host abundance
  m_H      = 2.0,       # Background host immigration
  
  # Individual host tick carrying capacity (Lognormal)
  mu_M     = log(25),   # Median capacity of 25 ticks per host
  sigma_M  = 0.60       # Strong right-skewed tick aggregation across hosts
)

params   <- params_cchfv

# ------------------------------------------------------------------------------
# 2. INITIALIZATION (GENERATION 1)
# ------------------------------------------------------------------------------

# set.seed(421) # Ensure reproducibility

# List to store complete state trajectories for each generation g = 1, ..., n_years
sim_history <- vector("list", params$n_years)

# Initial state values at the start of Generation 1
H_current <- 40    # Initial number of hosts in year 1
S_Q_init  <- 2000  # Initial susceptible questing ticks
I_Q_init  <- 200   # Initial infected questing ticks

# ==============================================================================
# 3. MAIN MULTI-SCALE SIMULATION LOOP
# ==============================================================================

for (g in 1:params$n_years) {
  
  # Draw individual tick carrying capacities M_j for each host in generation g
  # Held fixed for the entire active season of year g
  if (H_current > 0) {
    M_hosts <- rlnorm(H_current, meanlog = params$mu_M, sdlog = params$sigma_M)
  } else {
    M_hosts <- numeric(0)
  }
  
  # Allocate daily tracking vectors for questing and dropped-off ticks
  # Indices 1:(K_days + 1) correspond to days k = 0, 1, ..., K_days
  S_Q_vec <- numeric(params$K_days + 1)
  I_Q_vec <- numeric(params$K_days + 1)
  S_D_vec <- numeric(params$K_days + 1) # Cumulative susceptible drop-offs
  I_D_vec <- numeric(params$K_days + 1) # Cumulative infected drop-offs
  
  # Set day k = 0 initial questing and drop-off states
  S_Q_vec[1] <- S_Q_init
  I_Q_vec[1] <- I_Q_init
  S_D_vec[1] <- 0
  I_D_vec[1] <- 0
  
  # Allocate matrices to track ticks on EACH individual host across days
  # Rows = days (1 is day k = 0, K_days + 1 is day k = K_days)
  # Columns = individual hosts j = 1, ..., H_current
  S_H_mat <- matrix(0, nrow = params$K_days + 1, ncol = H_current)
  I_H_mat <- matrix(0, nrow = params$K_days + 1, ncol = H_current)
  
  # ----------------------------------------------------------------------------
  # 3A. FAST DAILY TIME SCALE (k = 1 to K_days)
  # ----------------------------------------------------------------------------
  for (k in 1:params$K_days) {
    
    # Current state at row index k (representing day k - 1)
    s_q <- S_Q_vec[k]
    i_q <- I_Q_vec[k]
    
    # Stop daily updates early if no hosts are present or all ticks are gone
    if (H_current == 0 || (s_q + i_q == 0 && sum(S_H_mat[k, ] + I_H_mat[k, ]) == 0)) {
      S_Q_vec[(k + 1):(params$K_days + 1)] <- s_q
      I_Q_vec[(k + 1):(params$K_days + 1)] <- i_q
      S_D_vec[(k + 1):(params$K_days + 1)] <- S_D_vec[k]
      I_D_vec[(k + 1):(params$K_days + 1)] <- I_D_vec[k]
      break
    }
    
    s_h <- S_H_mat[k, ]
    i_h <- I_H_mat[k, ]
    
    # 1. Density-dependent host attachment rates
    # Logistic saturation reduces attachment as N_H(k, j) approaches M_hosts[j]
    n_h <- s_h + i_h
    sat_factor <- exp(params$alpha * (n_h - M_hosts)) / (1 + exp(params$alpha * (n_h - M_hosts)))
    lambda_j   <- pmax(0, params$lambda_0 * (1 - sat_factor))
    total_lambda <- sum(lambda_j)
    
    # 2. Allocate questing ticks across the H_current hosts (or remain unattached)
    total_q <- s_q + i_q
    if (total_q > 0 && total_lambda > 0) {
      p_att      <- 1 - exp(-total_lambda / total_q)
      host_probs <- lambda_j / total_lambda
      probs_all  <- c(p_att * host_probs, 1 - p_att)
      
      att_S <- as.vector(rmultinom(1, size = s_q, prob = probs_all))
      att_I <- as.vector(rmultinom(1, size = i_q, prob = probs_all))
      
      W_k   <- att_S[1:H_current]       # Susceptible ticks attaching to host j
      W_rem <- att_S[H_current + 1]     # Unattached susceptible questing ticks
      Z_k   <- att_I[1:H_current]       # Infected ticks attaching to host j
      Z_rem <- att_I[H_current + 1]     # Unattached infected questing ticks
    } else {
      W_k   <- rep(0, H_current)
      W_rem <- s_q
      Z_k   <- rep(0, H_current)
      Z_rem <- i_q
    }
    
    # 3. Questing mortality on unattached ticks
    mort_S <- rbinom(1, size = W_rem, prob = params$mu_Q)
    mort_I <- rbinom(1, size = Z_rem, prob = params$mu_Q)
    
    S_Q_vec[k + 1] <- W_rem - mort_S
    I_Q_vec[k + 1] <- Z_rem - mort_I
    
    # 4. On-host transmission and drop-off (vectorized across all H_current hosts)
    p_inf_host <- 1 - (1 - params$pi_inf)^i_h
    V_k <- rbinom(H_current, size = s_h, prob = p_inf_host) # Newly infected on host j
    
    U_S <- rbinom(H_current, size = s_h, prob = params$nu)   # Susceptible drop-offs
    U_I <- rbinom(H_current, size = i_h, prob = params$nu)   # Infected drop-offs
    
    # Update on-host matrices for day k + 1
    S_H_mat[k + 1, ] <- pmax(0, s_h + W_k - V_k - U_S)
    I_H_mat[k + 1, ] <- pmax(0, i_h + Z_k + V_k - U_I)
    
    # Update cumulative dropped-off ticks
    S_D_vec[k + 1] <- S_D_vec[k] + sum(U_S)
    I_D_vec[k + 1] <- I_D_vec[k] + sum(U_I)
  }
  
  # ----------------------------------------------------------------------------
  # 3B. SLOW ANNUAL TIME SCALE: REPRODUCTION & HOST UPDATE (g -> g + 1)
  # ----------------------------------------------------------------------------
  
  # Total fed ticks dropped off by the end of day K_days
  S_D_end <- S_D_vec[params$K_days + 1]
  I_D_end <- I_D_vec[params$K_days + 1]
  
  # 1. Egg production from dropped-off ticks
  eggs_from_S <- rpois(1, lambda = params$eta * S_D_end)
  eggs_from_I <- rpois(1, lambda = params$eta * I_D_end)
  
  # 2. Vertical transmission in eggs laid by infected ticks
  I_E_gen <- rbinom(1, size = eggs_from_I, prob = params$f_vert)
  S_E_gen <- eggs_from_S + (eggs_from_I - I_E_gen)
  
  # Archive all state variables for generation g in the history list
  sim_history[[g]] <- list(
    generation = g,
    H          = H_current,
    M_hosts    = M_hosts,
    S_Q        = S_Q_vec,
    I_Q        = I_Q_vec,
    S_H        = S_H_mat,
    I_H        = I_H_mat,
    S_D        = S_D_vec,
    I_D        = I_D_vec,
    S_E        = S_E_gen,
    I_E        = I_E_gen
  )
  
  # Prepare initial states for generation g + 1
  if (g < params$n_years) {
    # 3. Overwinter survival/hatching into next year's questing ticks
    S_Q_init <- rbinom(1, size = S_E_gen, prob = params$s_E)
    I_Q_init <- rbinom(1, size = I_E_gen, prob = params$s_E)
    
    # 4. Negative Binomial Ricker host dynamics with background immigration
    mu_H_next <- H_current * exp(params$r_host * (1 - H_current / params$K_H)) + params$m_H
    H_current <- rnbinom(1, mu = mu_H_next, size = params$theta_H)
  }
}

# ==============================================================================
# 4. EXAMPLE: EXTRACTING & VISUALIZING RESULTS FROM THE LIST
# ==============================================================================

# Compute initial questing prevalence and host counts across generations
prevalence_by_year <- sapply(sim_history, function(gen) {
  tot <- gen$S_Q[1] + gen$I_Q[1]
  if (tot == 0) 0 else gen$I_Q[1] / tot
})

hosts_by_year <- sapply(sim_history, function(gen) gen$H)

# Plot 1: Annual Prevalence and Host Abundance
par(mfrow = c(1, 2))

plot(1:params$n_years, prevalence_by_year, type = "b", pch = 16, col = "darkred",
     ylim = c(0, max(0.05, max(prevalence_by_year) * 1.1)),
     xlab = "Generation (Year)", ylab = "Initial Questing Prevalence",
     main = "Pathogen Prevalence Across Years")
grid()

plot(1:params$n_years, hosts_by_year, type = "b", pch = 16, col = "steelblue",
     xlab = "Generation (Year)", ylab = "Number of Hosts (H_g)",
     main = "Host Dynamics (NB Ricker + Immigration)")
abline(h = params$K_H, lty = 2, col = "darkgray")
grid()

# Example: Inspecting individual host trajectories in Generation 1
# Total tick burden (S_H + I_H) per host across days in Year 1:
# total_burden_yr1 <- sim_history[[1]]$S_H + sim_history[[1]]$I_H