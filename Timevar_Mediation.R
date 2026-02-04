
## ---------- Wrap-up function
TimevarMediation <- function(data, a, a_star, t_seq, A, L_base = c(), L, L_factor = c(), Mediator, Event, Time, visit_list, CIflag, nBoot){
  # data <- tteds_alys
  # a <- 1
  # a_star <- 0
  # t_seq <- seq(7, 1232, 7)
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
  
  results <- data.frame()
  
  for (t in t_seq){
    
    # Survival chance calculation:
    sub_results <- resultSummary(data = data,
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
                                 visit_list = visit_list,
                                 CIflag = CIflag,
                                 nBoot = nBoot) %>%
      mutate(t = t)
    
    results <- rbind(results, sub_results)
    
  }
  
  return(results)
}
