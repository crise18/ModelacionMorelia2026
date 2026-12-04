library(ggplot2)
library(dplyr)
library(tidyr)

# ------------------------------------------------------------------------------
# 1. FUNCIÓN ENCAPSULADA DEL MOTOR DE SIMULACIÓN (MISMA DINÁMICA EXACTA)
# ------------------------------------------------------------------------------
correr_simulacion <- function(params, nombre_escenario, seed = 421) {
  set.seed(seed)
  
  H_current <- 40
  S_Q_init  <- 2000
  I_Q_init  <- 200
  
  res_anual <- data.frame(
    Escenario           = nombre_escenario,
    Anio                = 1:params$n_years,
    Prevalencia_Inicial = numeric(params$n_years),
    Total_Ticks_Inicio  = numeric(params$n_years),
    Hospederos          = numeric(params$n_years)
  )
  
  for (g in 1:params$n_years) {
    M_hosts <- if (H_current > 0) {
      rlnorm(H_current, meanlog = params$mu_M, sdlog = params$sigma_M)
    } else {
      numeric(0)
    }
    
    S_Q_vec <- numeric(params$K_days + 1)
    I_Q_vec <- numeric(params$K_days + 1)
    S_D_vec <- numeric(params$K_days + 1)
    I_D_vec <- numeric(params$K_days + 1)
    
    S_Q_vec[1] <- S_Q_init
    I_Q_vec[1] <- I_Q_init
    S_D_vec[1] <- 0
    I_D_vec[1] <- 0
    
    S_H_mat <- matrix(0, nrow = params$K_days + 1, ncol = H_current)
    I_H_mat <- matrix(0, nrow = params$K_days + 1, ncol = H_current)
    
    # Guardar métricas al inicio de la generación g
    tot_init <- S_Q_init + I_Q_init
    res_anual$Prevalencia_Inicial[g] <- if (tot_init == 0) 0 else I_Q_init / tot_init
    res_anual$Total_Ticks_Inicio[g]  <- tot_init
    res_anual$Hospederos[g]          <- H_current
    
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
      n_h <- s_h + i_h
      
      sat_factor   <- exp(params$alpha * (n_h - M_hosts)) / (1 + exp(params$alpha * (n_h - M_hosts)))
      lambda_j     <- pmax(0, params$lambda_0 * (1 - sat_factor))
      total_lambda <- sum(lambda_j)
      total_q      <- s_q + i_q
      
      if (total_q > 0 && total_lambda > 0) {
        p_att      <- 1 - exp(-total_lambda / total_q)
        host_probs <- lambda_j / total_lambda
        probs_all  <- c(p_att * host_probs, 1 - p_att)
        
        att_S <- as.vector(rmultinom(1, size = s_q, prob = probs_all))
        att_I <- as.vector(rmultinom(1, size = i_q, prob = probs_all))
        
        W_k   <- att_S[1:H_current]; W_rem <- att_S[H_current + 1]
        Z_k   <- att_I[1:H_current]; Z_rem <- att_I[H_current + 1]
      } else {
        W_k <- rep(0, H_current); W_rem <- s_q
        Z_k <- rep(0, H_current); Z_rem <- i_q
      }
      
      mort_S <- rbinom(1, size = W_rem, prob = params$mu_Q)
      mort_I <- rbinom(1, size = Z_rem, prob = params$mu_Q)
      
      S_Q_vec[k + 1] <- W_rem - mort_S
      I_Q_vec[k + 1] <- Z_rem - mort_I
      
      p_inf_host <- 1 - (1 - params$pi_inf)^i_h
      V_k <- rbinom(H_current, size = s_h, prob = p_inf_host)
      U_S <- rbinom(H_current, size = s_h, prob = params$nu)
      U_I <- rbinom(H_current, size = i_h, prob = params$nu)
      
      S_H_mat[k + 1, ] <- pmax(0, s_h + W_k - V_k - U_S)
      I_H_mat[k + 1, ] <- pmax(0, i_h + Z_k + V_k - U_I)
      
      S_D_vec[k + 1] <- S_D_vec[k] + sum(U_S)
      I_D_vec[k + 1] <- I_D_vec[k] + sum(U_I)
    }
    
    S_D_end <- S_D_vec[params$K_days + 1]
    I_D_end <- I_D_vec[params$K_days + 1]
    
    eggs_from_S <- rpois(1, lambda = params$eta * S_D_end)
    eggs_from_I <- rpois(1, lambda = params$eta * I_D_end)
    
    I_E_gen <- rbinom(1, size = eggs_from_I, prob = params$f_vert)
    S_E_gen <- eggs_from_S + (eggs_from_I - I_E_gen)
    
    if (g < params$n_years) {
      S_Q_init <- rbinom(1, size = S_E_gen, prob = params$s_E)
      I_Q_init <- rbinom(1, size = I_E_gen, prob = params$s_E)
      
      mu_H_next <- H_current * exp(params$r_host * (1 - H_current / params$K_H)) + params$m_H
      H_current <- rnbinom(1, mu = mu_H_next, size = params$theta_H)
    }
  }
  
  return(res_anual)
}

# ------------------------------------------------------------------------------
# 2. DEFINICIÓN DE ESCENARIOS Y EJECUCIÓN
# ------------------------------------------------------------------------------
params_base <- list(
  n_years = 25, K_days = 140, lambda_0 = 0.20, alpha = 0.08,
  pi_inf = 0.02, nu = 1 / 14, mu_Q = 0.015, eta = 100,
  f_vert = 0.05, s_E = 0.10, K_H = 60, r_host = 1.2,
  theta_H = 3.5, m_H = 2.0, mu_M = log(25), sigma_M = 0.60
)

# Escenario 2: Supera el umbral crítico de transmisión
params_endemico <- modifyList(params_base, list(
  lambda_0 = 0.95,
  pi_inf   = 0.07,
  f_vert   = 0.15
))

# Escenario 3: Alta transmisión + hospederos toleran mayor carga (mu_M = log(60))
params_hiper <- modifyList(params_endemico, list(
  lambda_0 = 1.20,
  mu_M     = log(60)
))

df_comparacion <- bind_rows(
  correr_simulacion(params_base,     "1. Base (Extinción)"),
  correr_simulacion(params_endemico, "2. Endémico Sostenido"),
  correr_simulacion(params_hiper,    "3. Hiperinfestación")
)

# ------------------------------------------------------------------------------
# 3. GRÁFICA COMPARATIVA EN GGPLOT2
# ------------------------------------------------------------------------------
df_comp_largo <- df_comparacion %>%
  pivot_longer(
    cols      = c(Prevalencia_Inicial, Total_Ticks_Inicio),
    names_to  = "Metrica",
    values_to = "Valor"
  ) %>%
  mutate(
    Metrica = recode(
      Metrica,
      "Prevalencia_Inicial" = "Prevalencia de Infección (I_Q / Total)",
      "Total_Ticks_Inicio"  = "Abundancia Total de Garrapatas (S_Q + I_Q)"
    )
  )

ggplot(df_comp_largo, aes(x = Anio, y = Valor, color = Escenario)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2) +
  facet_wrap(~ Metrica, scales = "free_y", ncol = 1) +
  scale_color_manual(values = c("#440154", "#21908C", "#FDE725")) +
  theme_minimal(base_size = 12) +
  labs(
    title    = "Comparación de Regímenes Epidemiológicos (25 Años)",
    subtitle = "Efecto de cruzar el umbral crítico de adhesión, co-alimentación y carga máxima",
    x        = "Año / Generación (g)",
    y        = "Valor",
    color    = "Escenario"
  ) +
  theme(
    legend.position = "top",
    strip.text      = element_text(face = "bold", size = 11)
  )