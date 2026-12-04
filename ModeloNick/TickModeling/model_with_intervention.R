# ==============================================================================
# Multi-Scale Stochastic Tick-Borne Disease Model with De-Ticking Interventions
# Author: Nicolas Hengartner (Adapted for students)
# Description: Simulates multi-generational CCHFV dynamics in Hyalomma ticks,
#              incorporating lognormal host tick capacities, Negative Binomial
#              Ricker host dynamics with immigration, and periodic acaricide
#              de-ticking of domesticated hosts.
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. CENTRALIZED MODEL PARAMETER LIST (CCHFV / Hyalomma Calibration)
# ------------------------------------------------------------------------------

params <- list(
  # --- Simulation Horizon ---
  n_years         = 25,       # Total number of generations (years)
  K_days          = 150,      # Active spring/summer questing season (days)
  
  # --- Daily Within-Season Tick Parameters ---
  lambda_0        = 1.05,     # Baseline daily attachment rate per empty host
  alpha           = 0.08,     # Steepness of logistic saturation on hosts
  pi_inf          = 0.03,     # Daily on-host co-feeding/viremic transmission prob.
  nu              = 1 / 14,   # Daily drop-off prob. (~14-day adult feeding period)
  mu_Q            = 0.015,    # Daily mortality prob. for unattached questing ticks
  
  # --- Inter-Generational Reproduction & Vertical Transmission ---
  eta             = 2000,     # Effective recruits produced per dropped-off adult
  f_vert          = 0.1,      # Vertical (transovarial) transmission probability (5%)
  s_E             = 0.10,     # Overwinter survival/hatching prob. (eggs -> questing)
  
  # --- Host Population Dynamics (Negative Binomial Ricker + Immigration) ---
  K_H             = 60,       # Regional carrying capacity for hosts
  r_host          = 1.0,      # Intrinsic annual growth rate of host population
  theta_H         = 4.0,      # Negative Binomial dispersion parameter
  m_H             = 2.0,      # Background annual host immigration influx
  
  # --- Individual Host Tick Carrying Capacity (Lognormal Distribution) ---
  mu_M            = log(25),  # Log-scale mean (median capacity = 25 ticks/host)
  sigma_M         = 0.60,     # Log-scale SD (heterogeneous host tick burdens)
  
  # --- Intervention Parameters (Periodic De-Ticking of Domesticated Hosts) ---
  p_dom           = 0.50,     # Fraction of hosts that are domesticated (treatable)
  detick_interval = 60,       # Days between treatments (e.g., 30 = monthly; Inf = none)
  detick_efficacy = 0.80      # Probability an attached tick is killed per treatment
)

# ------------------------------------------------------------------------------
# 2. SIMULATION FUNCTION (WRAPPER FOR EASY SCENARIO COMPARISON)
# ------------------------------------------------------------------------------

run_tick_simulation <- function(params, seed = 42) {
  set.seed(seed)
  
  # List to archive complete daily and annual state variables for each year g
  sim_history <- vector("list", params$n_years)
  
  # Initial state values at the start of Generation 1
  H_current <- round(params$K_H * 0.8) # Initial host population
  S_Q_init  <- 2000                    # Initial susceptible questing ticks
  I_Q_init  <- 200                     # Initial infected questing ticks (10% prevalence)
  
  # ============================================================================
  # OUTER LOOP: SLOW ANNUAL / GENERATIONAL SCALE (g = 1 to n_years)
  # ============================================================================
  for (g in 1:params$n_years) {
    
    # 1. Assign individual host attributes for season g (fixed for the season)
    if (H_current > 0) {
      # Lognormal tick carrying capacity M_j for each host
      M_hosts <- rlnorm(H_current, meanlog = params$mu_M, sdlog = params$sigma_M)
      # Indicator vector: TRUE if host j is domesticated, FALSE if wildlife
      is_dom  <- as.logical(rbinom(H_current, size = 1, prob = params$p_dom))
    } else {
      M_hosts <- numeric(0)
      is_dom  <- logical(0)
    }
    
    # 2. Allocate daily tracking vectors (index 1 = day 0, index K_days+1 = day K)
    S_Q_vec <- numeric(params$K_days + 1)
    I_Q_vec <- numeric(params$K_days + 1)
    S_D_vec <- numeric(params$K_days + 1) # Cumulative susceptible drop-offs
    I_D_vec <- numeric(params$K_days + 1) # Cumulative infected drop-offs
    
    S_Q_vec[1] <- S_Q_init
    I_Q_vec[1] <- I_Q_init
    
    # Allocate matrices for ticks attached to EACH host across days
    S_H_mat <- matrix(0, nrow = params$K_days + 1, ncol = H_current)
    I_H_mat <- matrix(0, nrow = params$K_days + 1, ncol = H_current)
    
    # Track number of ticks killed by de-ticking interventions during year g
    ticks_killed_by_intervention <- 0
    
    # ==========================================================================
    # INNER LOOP: FAST DAILY TIME SCALE (k = 1 to K_days)
    # ==========================================================================
    for (k in 1:params$K_days) {
      
      s_q <- S_Q_vec[k]
      i_q <- I_Q_vec[k]
      
      # Early exit if hosts are absent or the tick population is locally extinct
      if (H_current == 0 || (s_q + i_q == 0 && sum(S_H_mat[k, ] + I_H_mat[k, ]) == 0)) {
        S_Q_vec[(k + 1):(params$K_days + 1)] <- s_q
        I_Q_vec[(k + 1):(params$K_days + 1)] <- i_q
        S_D_vec[(k + 1):(params$K_days + 1)] <- S_D_vec[k]
        I_D_vec[(k + 1):(params$K_days + 1)] <- I_D_vec[k]
        break
      }
      
      s_h <- S_H_mat[k, ]
      i_h <- I_H_mat[k, ]
      
      # --- Step A: Density-Dependent Host Attachment ---
      n_h        <- s_h + i_h
      sat_factor <- exp(params$alpha * (n_h - M_hosts)) / (1 + exp(params$alpha * (n_h - M_hosts)))
      lambda_j   <- pmax(0, params$lambda_0 * (1 - sat_factor))
      tot_lambda <- sum(lambda_j)
      
      tot_q <- s_q + i_q
      if (tot_q > 0 && tot_lambda > 0) {
        p_att      <- 1 - exp(-tot_lambda / tot_q)
        host_probs <- lambda_j / tot_lambda
        probs_all  <- c(p_att * host_probs, 1 - p_att)
        
        att_S <- as.vector(rmultinom(1, size = s_q, prob = probs_all))
        att_I <- as.vector(rmultinom(1, size = i_q, prob = probs_all))
        
        W_k   <- att_S[1:H_current]       # Susceptible ticks attaching to host j
        W_rem <- att_S[H_current + 1]     # Remaining unattached susceptible ticks
        Z_k   <- att_I[1:H_current]       # Infected ticks attaching to host j
        Z_rem <- att_I[H_current + 1]     # Remaining unattached infected ticks
      } else {
        W_k   <- rep(0, H_current)
        W_rem <- s_q
        Z_k   <- rep(0, H_current)
        Z_rem <- i_q
      }
      
      # --- Step B: Questing Tick Mortality ---
      mort_S <- rbinom(1, size = W_rem, prob = params$mu_Q)
      mort_I <- rbinom(1, size = Z_rem, prob = params$mu_Q)
      
      S_Q_vec[k + 1] <- W_rem - mort_S
      I_Q_vec[k + 1] <- Z_rem - mort_I
      
      # --- Step C: On-Host Transmission & Natural Drop-Off ---
      p_inf_host <- 1 - (1 - params$pi_inf)^i_h
      V_k <- rbinom(H_current, size = s_h, prob = p_inf_host) # New on-host infections
      
      U_S <- rbinom(H_current, size = s_h, prob = params$nu)   # Susceptible drop-offs
      U_I <- rbinom(H_current, size = i_h, prob = params$nu)   # Infected drop-offs
      
      s_h_next <- pmax(0, s_h + W_k - V_k - U_S)
      i_h_next <- pmax(0, i_h + Z_k + V_k - U_I)
      
      # --- Step D: Scheduled De-Ticking Intervention on Domesticated Hosts ---
      # Check if day k is a scheduled treatment day
      if (is.finite(params$detick_interval) && (k %% params$detick_interval == 0)) {
        n_dom <- sum(is_dom)
        if (n_dom > 0) {
          # Ticks killed on domesticated hosts are removed (NOT added to S_D or I_D)
          killed_S <- rbinom(n_dom, size = s_h_next[is_dom], prob = params$detick_efficacy)
          killed_I <- rbinom(n_dom, size = i_h_next[is_dom], prob = params$detick_efficacy)
          
          s_h_next[is_dom] <- s_h_next[is_dom] - killed_S
          i_h_next[is_dom] <- i_h_next[is_dom] - killed_I
          
          ticks_killed_by_intervention <- ticks_killed_by_intervention + sum(killed_S + killed_I)
        }
      }
      
      # Store end-of-day on-host counts and cumulative fed drop-offs
      S_H_mat[k + 1, ] <- s_h_next
      I_H_mat[k + 1, ] <- i_h_next
      S_D_vec[k + 1]   <- S_D_vec[k] + sum(U_S)
      I_D_vec[k + 1]   <- I_D_vec[k] + sum(U_I)
    }
    
    # ==========================================================================
    # GENERATIONAL TRANSITION: REPRODUCTION, VERTICAL TRANSMISSION & HOSTS
    # ==========================================================================
    S_D_end <- S_D_vec[params$K_days + 1]
    I_D_end <- I_D_vec[params$K_days + 1]
    
    # Egg production from dropped-off fed ticks
    eggs_from_S <- rpois(1, lambda = params$eta * S_D_end)
    eggs_from_I <- rpois(1, lambda = params$eta * I_D_end)
    
    # Vertical transmission in eggs laid by infected females
    I_E_gen <- rbinom(1, size = eggs_from_I, prob = params$f_vert)
    S_E_gen <- eggs_from_S + (eggs_from_I - I_E_gen)
    
    # Archive generation g states in the output list
    sim_history[[g]] <- list(
      generation   = g,
      H            = H_current,
      is_dom       = is_dom,
      M_hosts      = M_hosts,
      S_Q          = S_Q_vec,
      I_Q          = I_Q_vec,
      S_H          = S_H_mat,
      I_H          = I_H_mat,
      S_D          = S_D_vec,
      I_D          = I_D_vec,
      S_E          = S_E_gen,
      I_E          = I_E_gen,
      ticks_killed = ticks_killed_by_intervention
    )
    
    # Advance to generation g + 1
    if (g < params$n_years) {
      # Overwinter survival/hatching into next season's questing ticks
      S_Q_init <- rbinom(1, size = S_E_gen, prob = params$s_E)
      I_Q_init <- rbinom(1, size = I_E_gen, prob = params$s_E)
      
      # Negative Binomial Ricker host dynamics with immigration rescue
      mu_H_next <- H_current * exp(params$r_host * (1 - H_current / params$K_H)) + params$m_H
      H_current <- rnbinom(1, mu = mu_H_next, size = params$theta_H)
    }
  }
  
  return(sim_history)
}

# ==============================================================================
# 3. EXAMPLE: COMPARING INTERVENTION SCHEDULES
# ==============================================================================

# Scenario 1: No Intervention (Baseline)
params_none <- modifyList(params, list(detick_interval = Inf))
hist_none   <- run_tick_simulation(params_none, seed = 101)

# Scenario 2: Monthly De-Ticking (Every 30 days, 60% domesticated hosts)
params_30d  <- modifyList(params, list(detick_interval = 30))
hist_30d    <- run_tick_simulation(params_30d, seed = 101)

# Scenario 3: Biweekly De-Ticking (Every 14 days, matching adult feeding time 1/nu)
params_14d  <- modifyList(params, list(detick_interval = 14))
hist_14d    <- run_tick_simulation(params_14d, seed = 101)

# Helper function to extract annual questing prevalence from a simulation list
get_annual_prevalence <- function(sim_hist) {
  sapply(sim_hist, function(gen) {
    tot <- gen$S_Q[1] + gen$I_Q[1]
    if (tot == 0) 0 else gen$I_Q[1] / tot
  })
}

prev_none <- get_annual_prevalence(hist_none)
prev_30d  <- get_annual_prevalence(hist_30d)
prev_14d  <- get_annual_prevalence(hist_14d)

# Plot comparison across treatment intervals
plot(1:params$n_years, prev_none, type = "b", pch = 16, col = "darkred", lwd = 2,
     ylim = c(0, max(prev_none, prev_30d, prev_14d) * 1.15),
     xlab = "Generation (Year)", ylab = "Initial Questing Tick Prevalence",
     main = "Effect of De-Ticking Interval on CCHFV Prevalence")
lines(1:params$n_years, prev_30d, type = "b", pch = 17, col = "darkorange", lwd = 2)
lines(1:params$n_years, prev_14d, type = "b", pch = 15, col = "steelblue", lwd = 2)
legend("topright",
       legend = c("No Intervention", "Monthly (30 days)", "Biweekly (14 days)"),
       col = c("darkred", "darkorange", "steelblue"),
       pch = c(16, 17, 15), lty = 1, lwd = 2, bty = "n")
grid()