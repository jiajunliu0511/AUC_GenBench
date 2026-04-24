est_fun_sim <- function(data, method, cw1.nY.int, cw1.nY.nint, adjust_Y, interaction, truep, sm, om, fit="separate", Y_t_sep, Y_t_tog, Y_f_sep, Y_f_tog){
  
  # naive: method="naive"
  if (identical(method, "naive")){
    dat <- data %>% filter(S==1)
    auc_est <- est_naive(dat)
  }
  
  if (method %in% c("ipsw","aipsw")){
    dat <- data %>% filter(S==1)
    # get ipsw
    if (identical(truep, "TRUE")){
      w.initial <- 1/dat$p # initial weights calculated based on true ps for observed subjects
      w <- w.initial/sum(w.initial) # normalized weights
    }
    if(identical(truep, "FALSE")){
      if (sm == "TRUE"){
        ps <- glm(S_correct, data = data, family = binomial(link = "logit")) %>% predict(data, "response")
        w.initial <- 1/ps[data$S==1] # initial weights
        w <- w.initial/sum(w.initial) # normalized weights
      }else{
        ps <- glm(S_incorrect, data = data, family = binomial(link = "logit")) %>% predict(data, "response")
        w.initial <- 1/ps[data$S==1] # initial weights
        w <- w.initial/sum(w.initial) # normalized weights
      }
    }
    # get estimate
    if(method == "ipsw"){
      datt <- cbind(dat,w)
      auc_est <- est_weighted(datt)
    }
    if(method == "aipsw"){
      auc_est <- est_dr(data, # data in ACW/AIPSW should be mix
                         om = om, 
                         fit = fit, 
                         w = w,
                         Y_t_sep = Y_t_sep, # when fit="separate" and om=TRUE
                         Y_t_tog = Y_t_tog, # when fit="together" and om=TRUE
                         Y_f_sep = Y_f_sep, # when fit="separate" and om=FALSE
                         Y_f_tog = Y_f_tog  # when fit="together" and om=FALSE
      )
    }
  }
  
  if (method == "om_rwd"){
    cohort <- data %>% filter(S==1)
    rwd <- data %>% filter(S==0)
    auc_est <- est_om_aug(fitdata=cohort, newdata=rwd, om=om, Y_t_sep, Y_f_sep)
  }
  
  # cw weights estimation (4 scenarios) for CW, ACW, OM
  if (method %in% c("cw","om","acw")){
    if (identical(adjust_Y, "TRUE")){
      # calibrate Y + interaction
      if (identical(interaction, "TRUE")){
        cw1 <- cw1.Y.int
      }
      # calibrate Y + without interaction
      if (identical(interaction, "FALSE")){
        cw1 <- cw1.Y.nint
      }
    }
    if (identical(adjust_Y, "FALSE")){
      # not calibrate Y + interaction
      if (identical(interaction, "TRUE")){
        cw1 <- cw1.nY.int
      }
      # not calibrate Y + without interaction
      if (identical(interaction, "FALSE")){
        cw1 <- cw1.nY.nint
      }
    }
    
    if (identical(method, "cw")) {
      # cw: method="cw", interaction = TRUE/FALSE, adjust_Y = TRUE/FALSE
      dat <- data %>% filter(S==1)
      dat$w <- cw1
      auc_est <- est_weighted(dat)
    }
    if (identical(method, "om")) {
      # om: method="om" 
      dat <- data %>% filter(S==1)
      auc_est <- est_om(data = dat, 
                        om = om, # om specification: om= TRUE/FALSE
                        fit = fit, # fit="together"/"separate"
                        w = cw1, # adjust_Y=TRUE/FALSE, interaction=TRUE/FALSE
                        Y_t_sep = Y_t_sep, # when fit="separate" and om=TRUE
                        Y_t_tog = Y_t_tog, # when fit="together" and om=TRUE
                        Y_f_sep = Y_f_sep, # when fit="separate" and om=FALSE
                        Y_f_tog = Y_f_tog  # when fit="together" and om=FALSE
      ) 
    }
    if (identical(method, "acw")) {
      # acw: method="acw", om=TRUE/FALSE, fit="together"/"separate", adjust_Y=TRUE/FALSE, interaction=TRUE/FALSE
      auc_est <- est_dr(data, # data in ACW should be mix
                         om = om, 
                         fit = fit, 
                         w = cw1,
                         Y_t_sep = Y_t_sep, # when fit="separate" and om=TRUE
                         Y_t_tog = Y_t_tog, # when fit="together" and om=TRUE
                         Y_f_sep = Y_f_sep, # when fit="separate" and om=FALSE
                         Y_f_tog = Y_f_tog  # when fit="together" and om=FALSE
      ) 
    }
    
  }
  
  return(auc_est)
  
}
