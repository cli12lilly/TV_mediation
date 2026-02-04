# Result summary at one time point and Bootstrap confidence interval:

resultSummary <- function(data, a, a_star, t, A, L_base = c(), L, L_factor = c(), Mediator, Event, Time, visit_list, CIflag, nBoot = 1000){
  # data <- tteds_alys
  # a <- 1
  # a_star <- 0
  # t <- 560
  # A <- 'TRTPG1'
  # L_base <- c('WEIGHTKG_0')
  # L <- c()
  # L_factor <- c('SEX')
  # Mediator <- c('WEIGHTKG_252', 'WEIGHTKG_504', 'WEIGHTKG_1239')
  # Event <- 'eventFL'
  # Time <- 'ADY'
  # visit_list <- c(252, 504, 1239)
  # CIflag <- TRUE
  # nBoot <- 1000
  
  ## ---- Estimation of survival chance at time point t:
  S10 <- SurChance(data = data,
                   a = a,
                   a_star = a_star,
                   t = t,
                   A = A,
                   L_base = L_base,
                   L = L,
                   L_factor = L_factor,
                   Mediator = Mediator,
                   Event = Event,
                   Time = Time,
                   visit_list = visit_list)
  
  S00 <- SurChance(data = data,
                   a = a_star,
                   a_star = a_star,
                   t = t,
                   A = A,
                   L_base = L_base,
                   L = L,
                   L_factor = L_factor,
                   Mediator = Mediator,
                   Event = Event,
                   Time = Time,
                   visit_list = visit_list)
  
  S11 <- SurChance(data = data,
                   a = a,
                   a_star = a,
                   t = t,
                   A = A,
                   L_base = L_base,
                   L = L,
                   L_factor = L_factor,
                   Mediator = Mediator,
                   Event = Event,
                   Time = Time,
                   visit_list = visit_list)
  
  result <- data.frame(S10 = S10,
                       S00 = S00,
                       S11 = S11,
                       TE = S11 - S00,
                       NDE = S10 - S00,
                       NIE = S11 - S10,
                       MedProp = (S11 - S10)/(S11 - S00))
  
  ## -------Bootstrap confidence interval
  # if(CIflag){
  #   
  #   set.seed(123)
  #   
  #   # Calculate survival chances on bootstrap samples:
  #   bs_results <- data.frame()
  #   
  #   for (i in 1:nBoot) {
  #     #if (i %% 100 == 0) message("Bootstrap iteration: ", i, "/", n_boot)
  #     print(i)
  #     
  #     # Create bootstrap sample:
  #     bs_sp <- data %>%
  #       group_by(!!sym(A), SEX) %>%
  #       slice_sample(prop = 1, replace = TRUE) %>%
  #       ungroup()
  #     
  #     # Run the SurChance() on each bootstrap sample:
  #     S10_bs <- SurChance(data = bs_sp,
  #                         a = a,
  #                         a_star = a_star,
  #                         t = t,
  #                         A = A,
  #                         L_base = L_base,
  #                         L = L,
  #                         L_factor = L_factor,
  #                         Mediator = Mediator,
  #                         Event = Event,
  #                         Time = Time,
  #                         visit_list = visit_list)
  #     
  #     S00_bs <- SurChance(data = bs_sp,
  #                         a = a_star,
  #                         a_star = a_star,
  #                         t = t,
  #                         A = A,
  #                         L_base = L_base,
  #                         L = L,
  #                         L_factor = L_factor,
  #                         Mediator = Mediator,
  #                         Event = Event,
  #                         Time = Time,
  #                         visit_list = visit_list)
  #     
  #     S11_bs <- SurChance(data = bs_sp,
  #                         a = a,
  #                         a_star = a,
  #                         t = t,
  #                         A = A,
  #                         L_base = L_base,
  #                         L = L,
  #                         L_factor = L_factor,
  #                         Mediator = Mediator,
  #                         Event = Event,
  #                         Time = Time,
  #                         visit_list = visit_list)
  #     
  #     # Summarize the result from one bootstrap sample:
  #     sub_bs_results <- data.frame(S10 = S10_bs,
  #                                  S00 = S00_bs,
  #                                  S11 = S11_bs) %>%
  #       mutate(TE = S11 - S00,
  #              NDE = S10 - S00,
  #              NIE = S11 - S10,
  #              MedProp = (S11 - S10)/(S11 - S00))
  #     
  #     bs_results <- rbind(bs_results, sub_bs_results)
  #   }
  #   
  #   # Calculate CIs by 2.5% and 97.5% percentile:
  #   result <- result %>%
  #     mutate(TE_lower = quantile(bs_results$TE, 0.025),
  #            TE_upper = quantile(bs_results$TE, 0.975),
  #            NDE_lower = quantile(bs_results$NDE, 0.025),
  #            NDE_upper = quantile(bs_results$NDE, 0.975),
  #            NIE_lower = quantile(bs_results$NIE, 0.025),
  #            NIE_upper = quantile(bs_results$NIE, 0.975),
  #            MedProp_lower = quantile(bs_results$MedProp, 0.025),
  #            MedProp_upper = quantile(bs_results$MedProp, 0.975)
  #     )
  # }
  
  if(CIflag){
    
    set.seed(123)
    
    # Calculate survival chances on bootstrap samples:
    bs_results <- data.frame()
    
    for (i in 1:nBoot) {
      print(i)
      
      # Create bootstrap sample:
      bs_sp <- data %>%
        group_by(!!sym(A)) %>%
        slice_sample(prop = 1, replace = TRUE) %>%
        ungroup()
      
      # Wrap entire iteration in tryCatch
      sub_bs_results <- tryCatch({
        # Run the SurChance() on each bootstrap sample:
        S10_bs <- SurChance(data = bs_sp,
                            a = a,
                            a_star = a_star,
                            t = t,
                            A = A,
                            L_base = L_base,
                            L = L,
                            L_factor = L_factor,
                            Mediator = Mediator,
                            Event = Event,
                            Time = Time,
                            visit_list = visit_list)
        
        S00_bs <- SurChance(data = bs_sp,
                            a = a_star,
                            a_star = a_star,
                            t = t,
                            A = A,
                            L_base = L_base,
                            L = L,
                            L_factor = L_factor,
                            Mediator = Mediator,
                            Event = Event,
                            Time = Time,
                            visit_list = visit_list)
        
        S11_bs <- SurChance(data = bs_sp,
                            a = a,
                            a_star = a,
                            t = t,
                            A = A,
                            L_base = L_base,
                            L = L,
                            L_factor = L_factor,
                            Mediator = Mediator,
                            Event = Event,
                            Time = Time,
                            visit_list = visit_list)
        
        # Summarize the result from one bootstrap sample:
        data.frame(S10 = S10_bs,
                   S00 = S00_bs,
                   S11 = S11_bs) %>%
          mutate(TE = S11 - S00,
                 NDE = S10 - S00,
                 NIE = S11 - S10,
                 MedProp = (S11 - S10)/(S11 - S00))
        
      }, error = function(e) {
        message("Bootstrap iteration ", i, " skipped: ", e$message)
        return(NULL)  # Return NULL to skip this iteration
      })
      
      # Only add to results if iteration succeeded
      if (!is.null(sub_bs_results)) {
        bs_results <- rbind(bs_results, sub_bs_results)
      }
    }
    
    # Report how many succeeded
    message("Successful bootstrap iterations: ", nrow(bs_results), " out of ", nBoot)
    
    # Calculate CIs by 2.5% and 97.5% percentile:
    result <- result %>%
      mutate(TE_lower = quantile(bs_results$TE, 0.025),
             TE_upper = quantile(bs_results$TE, 0.975),
             NDE_lower = quantile(bs_results$NDE, 0.025),
             NDE_upper = quantile(bs_results$NDE, 0.975),
             NIE_lower = quantile(bs_results$NIE, 0.025),
             NIE_upper = quantile(bs_results$NIE, 0.975),
             MedProp_lower = quantile(bs_results$MedProp, 0.025),
             MedProp_upper = quantile(bs_results$MedProp, 0.975)  # Fixed typo: was Medprop
      )
  }
  
  return(result)
}
