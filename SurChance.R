# Counterfactual Survival Chance Calculation

SurChance <- function(data, a, a_star, t, A, L_base = c(), L, L_factor = c(), Mediator, Event, Time, visit_list){
  # data <- tteds_alys
  # a <- 1
  # a_star <- 0
  # t <- 252
  # A <- 'TRTPG1'
  # L_base <- c('WEIGHTKG_0')
  # L <- c()
  # L_factor <- c('SEX')
  # Mediator <- c('WEIGHTKG_252', 'WEIGHTKG_504', 'WEIGHTKG_1239')
  # Event <- 'eventFL'
  # Time <- 'ADY'
  # visit_list <- c(252, 504, 1239)
  
  # Adjustment when prediction value is 1 or 0.
  epsilon <- 1e-10
  
  # Find the closest visit time prior to (and including) time t
  t_last <- if(t < visit_list[[1]]) 0 else max(visit_list[visit_list <= t])
  
  # The visits list before t (including)
  visit_list_bt <- visit_list[visit_list <= t]
  k <- length(visit_list_bt)
  Mediator_sub <- if(k == 0) c() else Mediator[1:k]
  
  # Variable name for Q
  Q_names <- paste0("Q", 0:k)                 
  Q_m_names <- paste0("Q", 1:k, "_m")      
  Q_l_names <- paste0("Q", 0:(k-1), "_l")
  
  ## ----- Qk = P(T>t|T>the latest visit, A=a, m, l) -----------
  
  # Create analysis data
  Qk_data <- data %>%
    filter(!!sym(A) == a & !!sym(Time) > t_last)
  
  # Check if there are any events.
  n_events <- sum(Qk_data[["eventFL"]] == 1, na.rm = TRUE)
  
  if (n_events == 0) {
    # No events - everyone survived, so survival probability = 1
    pred.Qk_full <- rep(1, nrow(data))
    data[[Q_names[k+1]]] <- pred.Qk_full
    data <- data %>%
      mutate(!!sym(Q_names[k+1]) := ifelse(.data[[Time]] > t_last, 1, NA))
  } else {
    # Cox model:
    Qk_formula <- as.formula(paste0("Surv(", Time, ", ", Event, ") ~ ", paste(c(Mediator_sub, L, L_base, paste0("factor(", L_factor, ")")), collapse = " + ")))
    
    Qk.fit <- withCallingHandlers(
      coxph(Qk_formula, data = Qk_data,
            control = coxph.control(
              eps = 1e-8,
              iter.max = 20,
              toler.chol = 1e-10
            )),
      warning = function(w) {
        if (grepl("did not converge", w$message)) {
          stop("Cox model did not converge")
        }
      }
    )
    
    coef.Qk <- coef(Qk.fit)
    
    # Breslow estimator for cumulative baseline hazard:
    baseCH <- basehaz(Qk.fit, centered = FALSE)
    lambda0_t <- stepfun(baseCH$time, c(0, baseCH$hazard), right = FALSE)(t)
    
    # The prediction value of Qk for all subject with t>the latest visit
    pred_formula <- as.formula(paste0("~ ", paste(c(Mediator_sub, L, L_base, paste0("factor(", L_factor, ")")), collapse = " + ")))
    dmat.Qk <- model.matrix(pred_formula, data = data)[, -1, drop = FALSE]
    pred.Qk <- as.numeric(exp(-lambda0_t * exp(dmat.Qk %*% as.matrix(coef.Qk))))
    
    valid_row <- as.numeric(rownames(dmat.Qk))
    pred.Qk_full <- rep(NA, nrow(data))
    pred.Qk_full[valid_row] <- pred.Qk
    
    # Update analysis dataset
    data[[Q_names[k+1]]] <- as.numeric(pred.Qk_full)
    data <- data %>%
      mutate(!!sym(Q_names[k+1]) := ifelse(.data[[Time]] > t_last, .data[[Q_names[k+1]]], NA))
  }

  ## ------- Previous visit loop ------------
  if (k > 0) {
    for (k in length(visit_list_bt):1){
      # k <- 2
      k_visit <- visit_list[[k]]
      k_1_visit <- ifelse(k == 1, 0, visit_list[[k-1]])
      
      ## (a) Qk_m = E{Qk|T>the latest visit, A=a_star, M1 to Mk-1, L0 to Lk} --------------------------
      
      if (mean(data[[Q_names[k+1]]], na.rm = TRUE) == 1){
        # When evaluate survival chance is 1, set the prediction to 1 directly instead of using GLM.
        data <- data %>%
          mutate(!!Q_m_names[k] := ifelse(.data[[Time]] > k_visit, 1, NA))
      } else {
        Mediator_sub <- if (k == 1) c() else Mediator[1:(k-1)]
        Qk_m.data <- data %>%
          filter(!!sym(A) == a_star & !!sym(Time) > k_visit)
        
        # Adjust the outcome variable for boundary values
        Qk_m.data <- Qk_m.data %>%
          mutate(!!sym(Q_names[k+1]) := case_when(
            !!sym(Q_names[k+1]) == 1 ~ 1 - epsilon,
            !!sym(Q_names[k+1]) == 0 ~ 0 + epsilon,
            TRUE ~ !!sym(Q_names[k+1])
          ))
        
        Qk_m.formula <- as.formula(paste0(Q_names[k+1], ' ~ ', paste(c(Mediator_sub, L[c(1:(k+1))], L_base, paste0("factor(", L_factor, ")")), collapse = " + ")))
        Qk_m.fit <- glm(Qk_m.formula,
                        # family = quasibinomial(link = "logit"),
                        family = gaussian(link = "logit"),
                        data = Qk_m.data)
        
        coef.Qk_m <- coef(Qk_m.fit)
        
        # The prediction value of Qk_m for all subject with t>the latest visit
        pred_formula <- as.formula(paste0("~ ", paste(c(Mediator_sub, L[c(1:(k+1))], L_base, paste0("factor(", L_factor, ")")), collapse = " + ")))
        dmat.Qk_m <- model.matrix(pred_formula, data = data)
        pred.Qk_m <- as.numeric(1/(1 + exp(- dmat.Qk_m %*% as.matrix(coef.Qk_m))))
        
        valid_row <- as.numeric(rownames(dmat.Qk_m))
        pred.Qk_m_full <- rep(NA, nrow(data))
        pred.Qk_m_full[valid_row] <- pred.Qk_m
        
        data[[Q_m_names[k]]] <- as.numeric(pred.Qk_m_full)
        
        data <- data %>%
          mutate(!!sym(Q_m_names[k]) := ifelse(.data[[Time]] > k_visit, .data[[Q_m_names[k]]], NA))
      }
      
      ## (b) Q(k-1)_l = E{Qk_m|A = 1, T>the latest visit, M1 to Mk-1, L0 to Lk-1} ---------------------------
      
      if (mean(data[[Q_m_names[k]]], na.rm = TRUE) == 1){
        # When all the predicted value from previous step is 1, set the prediction to 1 directly instead of using GLM.
        data <- data %>%
          mutate(!!Q_l_names[k] := ifelse(.data[[Time]] > k_1_visit, 1, NA))
      } else {
        Mediator_sub <- if (k == 1) c() else Mediator[1:(k-1)]
        L_sub <- L[1:k]
        
        Qk_1_l.data <- data %>%
          filter(!!sym(A) == a & !!sym(Time) > k_visit)
        
        # Adjust the outcome variable for boundary values
        Qk_1_l.data <- Qk_1_l.data %>%
          mutate(!!sym(Q_m_names[k]) := case_when(
            !!sym(Q_m_names[k]) == 1 ~ 1 - epsilon,
            !!sym(Q_m_names[k]) == 0 ~ 0 + epsilon,
            TRUE ~ !!sym(Q_m_names[k])
          ))
                   
        # GLM model
        Qk_1_l.formula <- as.formula(paste0(Q_m_names[k], ' ~ ', paste(c(Mediator_sub, L_sub, L_base, paste0("factor(", L_factor, ")")), collapse = " + ")))
        Qk_1_l.fit <- glm(Qk_1_l.formula,
                          #family = quasibinomial(link = "logit"),
                          family = gaussian(link = "logit"),
                          data = Qk_1_l.data)
        
        coef.Qk_1_l <- coef(Qk_1_l.fit)
        
        # The prediction value of Qk-1_l for all subject are event free at visit k-1
        pred_formula <- as.formula(paste0("~ ", paste(c(Mediator_sub, L_sub, L_base, paste0("factor(", L_factor, ")")), collapse = " + ")))
        dmat.Qk_1_l <- model.matrix(pred_formula, data = data)
        pred.Qk_1_l <- as.numeric(1/(1 + exp(-dmat.Qk_1_l %*% as.matrix(coef.Qk_1_l))))
        
        valid_row <- as.numeric(rownames(dmat.Qk_1_l))
        pred.Qk_1_l_full <- rep(NA, nrow(data))
        pred.Qk_1_l_full[valid_row] <- pred.Qk_1_l
        
        data[[Q_l_names[k]]] <- pred.Qk_1_l_full
        
        data <- data %>%
          mutate(!!sym(Q_l_names[k]) := ifelse(.data[[Time]] > k_1_visit, .data[[Q_l_names[k]]], NA))
      }
      
      ## (c) Qk-1 = P(T>t|A=1, T>k-1 visit, M1 to Mk-1, L0 to Lk-1) * Q(k-1)_l ---------------------------------
      Mediator_sub <- if (k == 1) c() else Mediator[1:(k-1)]
      L_sub <- L[1:k]
      
      Qk_1_data <- data %>%
        filter(!!sym(A) == a & !!sym(Time) > k_1_visit)
      
      Qk_1_formula <- as.formula(paste0("Surv(", Time, ", ", Event, ") ~ ", paste(c(Mediator_sub, L_sub, L_base, paste0("factor(", L_factor, ")")), collapse = " + ")))
      Qk_1.fit <- coxph(Qk_1_formula, data = Qk_1_data,
                        control = coxph.control(
                          eps = 1e-8,        # Match SAS GCONV=1e-8
                          iter.max = 20,     # Match SAS default
                          toler.chol = 1e-10 # Numerical tolerance
                        ))
      
      coef.Qk_1 <- coef(Qk_1.fit)
      
      # Breslow estimator for cumulative baseline hazard:
      baseCH <- basehaz(Qk_1.fit, centered = FALSE)
      lambda0_t <- stepfun(baseCH$time, c(0, baseCH$hazard), right = FALSE)(visit_list[[k]])
      
      # The prediction value of Qk-1 for all subject who are event free at visit k-1
      pred_formula <- as.formula(paste0("~ ", paste(c(Mediator_sub, L_sub, L_base, paste0("factor(", L_factor, ")")), collapse = " + ")))
      dmat.Qk_1 <- model.matrix(pred_formula, data = data)[, -1, drop = FALSE]
      pred.Qk_1 <- as.numeric(exp(-lambda0_t * exp(dmat.Qk_1 %*% as.matrix(coef.Qk_1))))
      
      valid_row <- as.numeric(rownames(dmat.Qk_1))
      pred.Qk_1_full <- rep(NA, nrow(data))
      pred.Qk_1_full[valid_row] <- pred.Qk_1
      
      data[[Q_names[k]]] <- as.numeric(pred.Qk_1_full)*data[[Q_l_names[k]]]
      
      data <- data %>%
        mutate(!!sym(Q_names[k]) := ifelse(.data[[Time]] > k_1_visit, .data[[Q_names[k]]], NA))
      
    }
  }
  
  ## ---------The Sa,a_star(t) = E(Q0) ------------
  St <- mean(data$Q0, na.rm = TRUE)
  
  return(St)
}
