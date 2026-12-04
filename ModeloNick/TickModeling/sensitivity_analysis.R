# ==============================================================================
# Global Sensitivity Analysis: Season Length (K_days) vs. Attachment Rate (lambda_0)
# Method: 100-point Owen-scrambled Sobol design + mgcv::gam Response Surfaces
# ==============================================================================

library(qrng)
library(mgcv)

# ------------------------------------------------------------------------------
# 1. BASELINE CCHFV PARAMETERS (NO INTERVENTION)
# ------------------------------------------------------------------------------

base_params <- list(
  n_years         = 25,       # Simulate through Year 25
  K_days          = 140,      # Will be varied across [100, 180]
  lambda_0        = 1.20,#0.20,     # Will be varied across [0.2, 2.0]
  alpha           = 0.08,
  pi_inf          = 0.1,#0.03,
  nu              = 1 / 14,
  mu_Q            = 0.015,
  eta             = 15,
  f_vert          = 0.25, #0.05,
  s_E             = 0.10,
  K_H             = 60,
  r_host          = 1.0,
  theta_H         = 4.0,
  m_H             = 2.0,
  mu_M            = log(80),#log(25),
  sigma_M         = 0.60,
  p_dom           = 0.60,
  detick_interval = Inf,      # No intervention
  detick_efficacy = 0.0
)

# ------------------------------------------------------------------------------
# 2. MODEL SIMULATION FUNCTION
# ------------------------------------------------------------------------------

run_tick_simulation <- function(params, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  sim_history <- vector("list", params$n_years)
  H_current   <- round(params$K_H * 0.8)
  S_Q_init    <- 2000
  I_Q_init    <- 200
  
  for (g in 1:params$n_years) {
    if (H_current > 0) {
      M_hosts <- rlnorm(H_current, meanlog = params$mu_M, sdlog = params$sigma_M)
      is_dom  <- as.logical(rbinom(H_current, size = 1, prob = params$p_dom))
    } else {
      M_hosts <- numeric(0)
      is_dom  <- logical(0)
    }
    
    S_Q_vec <- numeric(params$K_days + 1)
    I_Q_vec <- numeric(params$K_days + 1)
    S_D_vec <- numeric(params$K_days + 1)
    I_D_vec <- numeric(params$K_days + 1)
    
    S_Q_vec[1] <- S_Q_init
    I_Q_vec[1] <- I_Q_init
    
    S_H_mat <- matrix(0, nrow = params$K_days + 1, ncol = H_current)
    I_H_mat <- matrix(0, nrow = params$K_days + 1, ncol = H_current)
    
    for (k in 1:params$K_days) {
      s_q <- S_Q_vec[k]
      i_q <- I_Q_vec[k]
      
      if (H_current == 0 || (s_q + i_q == 0 && sum(S_H_mat[k, ] + I_H_mat[k, ]) == 0)) {
        S_Q_vec[(k + 1):(params$K_days + 1)] <- s_q
        I_Q_vec[(k + 1):(params$K_days + 1)] <- i_q
        S_D_vec[(k + 1):(params$K_days + 1)] <- S_D_vec[k]
        I_D_vec[(k + 1):(params$K_days + 1)] <- I_D_vec[k]
        break
      }
      
      s_h <- S_H_mat[k, ]
      i_h <- I_H_mat[k, ]
      
      # Density-dependent host attachment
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
        
        W_k   <- att_S[1:H_current]
        W_rem <- att_S[H_current + 1]
        Z_k   <- att_I[1:H_current]
        Z_rem <- att_I[H_current + 1]
      } else {
        W_k   <- rep(0, H_current)
        W_rem <- s_q
        Z_k   <- rep(0, H_current)
        Z_rem <- i_q
      }
      
      # Questing mortality
      S_Q_vec[k + 1] <- W_rem - rbinom(1, size = W_rem, prob = params$mu_Q)
      I_Q_vec[k + 1] <- Z_rem - rbinom(1, size = Z_rem, prob = params$mu_Q)
      
      # On-host transmission & drop-off
      p_inf_host <- 1 - (1 - params$pi_inf)^i_h
      V_k <- rbinom(H_current, size = s_h, prob = p_inf_host)
      U_S <- rbinom(H_current, size = s_h, prob = params$nu)
      U_I <- rbinom(H_current, size = i_h, prob = params$nu)
      
      S_H_mat[k + 1, ] <- pmax(0, s_h + W_k - V_k - U_S)
      I_H_mat[k + 1, ] <- pmax(0, i_h + Z_k + V_k - U_I)
      
      S_D_vec[k + 1]   <- S_D_vec[k] + sum(U_S)
      I_D_vec[k + 1]   <- I_D_vec[k] + sum(U_I)
    }
    
    # Generational transition
    S_D_end <- S_D_vec[params$K_days + 1]
    I_D_end <- I_D_vec[params$K_days + 1]
    
    eggs_from_S <- rpois(1, lambda = params$eta * S_D_end)
    eggs_from_I <- rpois(1, lambda = params$eta * I_D_end)
    
    I_E_gen <- rbinom(1, size = eggs_from_I, prob = params$f_vert)
    S_E_gen <- eggs_from_S + (eggs_from_I - I_E_gen)
    
    sim_history[[g]] <- list(
      S_Q = S_Q_vec, I_Q = I_Q_vec,
      S_D = S_D_vec, I_D = I_D_vec
    )
    
    if (g < params$n_years) {
      S_Q_init  <- rbinom(1, size = S_E_gen, prob = params$s_E)
      I_Q_init  <- rbinom(1, size = I_E_gen, prob = params$s_E)
      mu_H_next <- H_current * exp(params$r_host * (1 - H_current / params$K_H)) + params$m_H
      H_current <- rnbinom(1, mu = mu_H_next, size = params$theta_H)
    }
  }
  
  return(sim_history)
}

# ------------------------------------------------------------------------------
# 3. SOBOL SAMPLING DESIGN (100 PARAMETER PAIRS)
# ------------------------------------------------------------------------------

n_samples <- 100
sb <- sobol(n = n_samples, d = 2, randomized = "Owen", seed = 632)

# Map unit hypercube [0, 1]^2 to parameter ranges:
# 1. K_days: integer in [100, 180]
# 2. lambda_0: continuous in [0.2, 2.0]
K_days_grid   <- round(100 + 80 * sb[, 1])
lambda_0_grid <- 0.2 + (2.0 - 0.2) * sb[, 2]

sensitivity_df <- data.frame(
  run_id   = 1:n_samples,
  K_days   = K_days_grid,
  lambda_0 = lambda_0_grid,
  prev_y10 = numeric(n_samples),
  prev_y25 = numeric(n_samples)
)

# ------------------------------------------------------------------------------
# 4. RUN SIMULATIONS ACROSS SOBOL DESIGN
# ------------------------------------------------------------------------------

calc_prevalence <- function(gen_data) {
  tot <- gen_data$S_Q[1] + gen_data$I_Q[1]
  if (tot == 0) return(0)
  return(gen_data$I_Q[1] / tot)
}

for (i in 1:n_samples) {
  run_params <- modifyList(base_params, list(
    K_days   = sensitivity_df$K_days[i],
    lambda_0 = sensitivity_df$lambda_0[i]
  ))
  
  hist_i <- run_tick_simulation(run_params, seed = 1000 + i)
  
  sensitivity_df$prev_y10[i] <- calc_prevalence(hist_i[[10]])
  sensitivity_df$prev_y25[i] <- calc_prevalence(hist_i[[25]])
}

# ------------------------------------------------------------------------------
# 5. FIT RESPONSE SURFACES WITH MGCV (GAM + THIN-PLATE SPLINES)
# ------------------------------------------------------------------------------

fit_y10_gam <- gam(prev_y10 ~ s(K_days, lambda_0, k = 15), data = sensitivity_df)
fit_y25_gam <- gam(prev_y25 ~ s(K_days, lambda_0, k = 15), data = sensitivity_df)

summary(fit_y10_gam)
summary(fit_y25_gam)

# ------------------------------------------------------------------------------
# 6. PREDICT & VISUALIZE RESPONSE SURFACES (YEAR 10 VS. YEAR 25)
# ------------------------------------------------------------------------------

k_seq      <- seq(100, 180, length.out = 40)
lambda_seq <- seq(0.2, 2.0, length.out = 40)
pred_grid  <- expand.grid(K_days = k_seq, lambda_0 = lambda_seq)

pred_y10 <- matrix(predict(fit_y10_gam, newdata = pred_grid), nrow = 40, ncol = 40)
pred_y25 <- matrix(predict(fit_y25_gam, newdata = pred_grid), nrow = 40, ncol = 40)

# Clip predictions to physical probability bounds [0, 1]
pred_y10 <- pmin(1, pmax(0, pred_y10))
pred_y25 <- pmin(1, pmax(0, pred_y25))

# Side-by-side contour plots with Sobol sample locations overlaid
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.5, 1.5))

z10 <- matrix(pred_y10,40,40)
filled.contour(
  x = k_seq, y = lambda_seq, z = z10,
  color.palette = hcl.colors,
  xlab = "Active Season Length K (days)",
  ylab = expression(paste("Baseline Attachment Rate ", lambda[0])),
  main = "GAM Response Surface: Year 10 Prevalence",
  plot.axes = {
    axis(1); axis(2)
    contour(k_seq, lambda_seq, z10, add = TRUE, drawlabels = TRUE)
    points(sensitivity_df$K_days, sensitivity_df$lambda_0, pch = 16, cex = 0.6, col = "black")
  }
)

z25 <- matrix(pred_y25,40,40)
filled.contour(
  x = k_seq, y = lambda_seq, z = z25,
  color.palette = hcl.colors,
  xlab = "Active Season Length K (days)",
  ylab = expression(paste("Baseline Attachment Rate ", lambda[0])),
  main = "GAM Response Surface: Year 25 Prevalence",
  plot.axes = {
    axis(1); axis(2)
    contour(k_seq, lambda_seq, z25, add = TRUE, drawlabels = TRUE)
    points(sensitivity_df$K_days, sensitivity_df$lambda_0, pch = 16, cex = 0.6, col = "black")
  }
)