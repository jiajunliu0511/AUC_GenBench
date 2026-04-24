est_weighted <- function(data){ # ipsw, cw
  # data = D, Y, w
  res_w <- matrix(data$w, nrow = nrow(data), ncol = nrow(data), byrow = TRUE)
  wij <- res_w * t(res_w) # wi * wj
  
  res_D_obs <- matrix(data$D, nrow = nrow(data), ncol = nrow(data), byrow = TRUE)
  res_D <- res_D_obs * (1 - t(res_D_obs)) # Di * (1-Dj)
  
  res_Y <- matrix(data$Y, nrow = nrow(data), ncol = nrow(data), byrow = TRUE)
  ind_Y <- (res_Y > t(res_Y)) # Yi>Yj
  
  I_num <- sum(ind_Y * res_D * wij)
  I_den <- sum(res_D * wij)
  
  return(I_num/I_den)
}
est_om <- function(data, om, fit, Y_t_sep, Y_t_tog, Y_f_sep, Y_f_tog, w){
  # Prepare the weights
  data$w <- w
  
  # Create a function to adjust the design matrix based on D's value (useful in later fitted outcomes)
  adjust_design_matrix <- function(design_matrix, D_value) {
    # Set D to the specified value
    design_matrix[, "D"] <- D_value
    
    # Adjust interaction terms automatically
    for (term in terms_related_to_D) {
      if (grepl(":", term)) {  # Only adjust interaction terms
        interaction_vars <- unlist(strsplit(term, ":"))
        design_matrix[, term] <- design_matrix[, interaction_vars[1]] * D_value
      }
    }
    
    return(design_matrix)
  }
  
  # Prepare fitted outcomes
  if (om == "TRUE"){
    if (fit == "separate"){ # X1+X2+X3+X1:X2+X1:X3+X2:X3+I(X1^2) + I(X2^2) + I(X3^2)
      # form <- Y_t_sep #
      # m0 <- glm(formula = form, data = data %>% filter(D == 0), family = gaussian(link = "identity")) %>% predict(newdata = data, type = "response")
      # m1 <- glm(formula = form, data = data %>% filter(D == 1), family = gaussian(link = "identity")) %>% predict(newdata = data, type = "response")
      form <- Y_t_sep
      m0 <- glm(formula = form$D0, data = data %>% filter(D == 0), family = gaussian(link = "identity")) %>% predict(newdata = data, type = "response")
      m1 <- glm(formula = form$D1, data = data %>% filter(D == 1), family = gaussian(link = "identity")) %>% predict(newdata = data, type = "response")
    }
    if (fit == "together"){ # [X1+X2+X3+X1:X2+X1:X3+X2:X3+I(X1^2) + I(X2^2) + I(X3^2)]*D assume same variance
      form <- Y_t_tog
      mod <- glm(formula = form, data = data, family = gaussian(link = "identity"))
      coefficients <- coef(mod)
      
      # Extract terms related to D dynamically
      model_terms <- attr(terms(mod), "term.labels")  # Extract all terms in the model
      terms_related_to_D <- grep("D", model_terms, value = TRUE)  # Find terms containing "D"
      
      # Create design matrices for D = 1 and D = 0
      design_matrix_D1 <- adjust_design_matrix(model.matrix(mod), D_value = 1)
      design_matrix_D0 <- adjust_design_matrix(model.matrix(mod), D_value = 0)
      
      # Get fitted outcomes
      m1 <- design_matrix_D1 %*% coefficients
      m0 <- design_matrix_D0 %*% coefficients
    }
  }
  if (om == "FALSE"){
    if (fit == "separate"){
      form <- Y_f_sep # X1+X2+X3 
      m0 <- glm(formula = form, data = data %>% filter(D == 0), family = gaussian(link = "identity")) %>% predict(newdata = data, type = "response")
      m1 <- glm(formula = form, data = data %>% filter(D == 1), family = gaussian(link = "identity")) %>% predict(newdata = data, type = "response")
    }
    if (fit == "together"){
      form <- Y_f_tog # X1*D+X2*D+X3*D
      mod <- glm(formula = form, data = data, family = gaussian(link = "identity"))
      coefficients <- coef(mod)
      
      # Extract terms related to D dynamically
      model_terms <- attr(terms(mod), "term.labels")  # Extract all terms in the model
      terms_related_to_D <- grep("D", model_terms, value = TRUE)  # Find terms containing "D"
      
      # Create design matrices for D = 1 and D = 0
      design_matrix_D1 <- adjust_design_matrix(model.matrix(mod), D_value = 1)
      design_matrix_D0 <- adjust_design_matrix(model.matrix(mod), D_value = 0)
      
      # Get fitted outcomes
      m1 <- design_matrix_D1 %*% coefficients
      m0 <- design_matrix_D0 %*% coefficients
    }
  }
  
  # Prepare sample variance
  v1 <- data %>% filter(D == 1) %>%
    mutate(m1_fitted = m1[data$D==1], residuals_squared = (Y-m1_fitted)^2) %>%
    summarise(mean_residuals_squared = mean(residuals_squared)) %>%
    pull(mean_residuals_squared)
  v0 <- data %>% filter(D == 0) %>%
    mutate(m0_fitted = m0[data$D==0], residuals_squared = (Y-m0_fitted)^2) %>%
    summarise(mean_residuals_squared = mean(residuals_squared)) %>%
    pull(mean_residuals_squared)
  
  # Calculate the estimate of AUC
  res_D_obs <- matrix(data$D, nrow = nrow(data), ncol = nrow(data), byrow = TRUE)
  res_D <- res_D_obs * (1-t(res_D_obs)) # pairwise Di=1 and Dj=0
  
  res_m1 <- matrix(m1, nrow = nrow(data), ncol = nrow(data), byrow = TRUE)
  res_m0 <- matrix(m0, nrow = nrow(data), ncol = nrow(data), byrow = FALSE)
  pij <- pnorm((res_m1 - res_m0) / sqrt(v1+v0)) 
  
  res_w <- matrix(data$w, nrow = nrow(data), ncol = nrow(data), byrow = TRUE)
  wij <- res_w * t(res_w)
  
  I_num <- sum(res_D * wij * pij)
  I_den <- sum(res_D * wij)
  return(I_num/I_den)

}
est_om_aug <- function(fitdata, newdata, om, Y_t_sep, Y_f_sep){
  
  # Prepare fitted outcomes
  if (om == "TRUE"){
    form <- Y_t_sep # 
    m0 <- glm(formula = form$D0, data = fitdata %>% filter(D == 0), family = gaussian(link = "identity")) %>% predict(newdata = newdata, type = "response")
    m1 <- glm(formula = form$D1, data = fitdata %>% filter(D == 1), family = gaussian(link = "identity")) %>% predict(newdata = newdata, type = "response")
    m0_cohort <- glm(formula = form$D0, data = fitdata %>% filter(D == 0), family = gaussian(link = "identity")) %>% predict(newdata = fitdata, type = "response")
    m1_cohort <- glm(formula = form$D1, data = fitdata %>% filter(D == 1), family = gaussian(link = "identity")) %>% predict(newdata = fitdata, type = "response")
  }
  if (om == "FALSE"){
    form <- Y_f_sep # X1+X2+X3 
    if(typeof(Y_f_sep) != "list"){form <- list(D0=Y_f_sep,D1=Y_f_sep)}
    m0 <- glm(formula = form$D0, data = fitdata %>% filter(D == 0), family = gaussian(link = "identity")) %>% predict(newdata = newdata, type = "response")
    m1 <- glm(formula = form$D1, data = fitdata %>% filter(D == 1), family = gaussian(link = "identity")) %>% predict(newdata = newdata, type = "response")
    m0_cohort <- glm(formula = form$D0, data = fitdata %>% filter(D == 0), family = gaussian(link = "identity")) %>% predict(newdata = fitdata, type = "response")
    m1_cohort <- glm(formula = form$D1, data = fitdata %>% filter(D == 1), family = gaussian(link = "identity")) %>% predict(newdata = fitdata, type = "response")
  }
  # (for unbiased sample variance)
  mp0 <- model.matrix(form$D0, data = data.frame(X1 = 0, X2 = 0, X3 = 0, Y=0))
  mp1 <- model.matrix(form$D1, data = data.frame(X1 = 0, X2 = 0, X3 = 0, Y=0))
  p0 <- ncol(mp0)
  p1 <- ncol(mp1)
  n0 <- nrow(fitdata %>% filter(D == 0))
  n1 <- nrow(fitdata %>% filter(D == 1))
  # Prepare sample variance
  v1 <- fitdata %>% filter(D == 1) %>%
    mutate(
      m1_fitted = m1_cohort[fitdata$D==1], 
      residuals_squared = (Y-m1_fitted)^2
      ) %>%
    # summarise(mean_residuals_squared = mean(residuals_squared)) %>%
    # pull(mean_residuals_squared)
    summarise(sum_residuals_squared = sum(residuals_squared)) %>%
    pull(sum_residuals_squared) %>%
    `/`(n1-p1)
  
  v0 <- fitdata %>% filter(D == 0) %>%
    mutate(
      m0_fitted = m0_cohort[fitdata$D==0], 
      residuals_squared = (Y-m0_fitted)^2
      ) %>%
    # summarise(mean_residuals_squared = mean(residuals_squared)) %>%
    # pull(mean_residuals_squared)
    summarise(sum_residuals_squared = sum(residuals_squared)) %>%
    pull(sum_residuals_squared) %>%
    `/`(n0-p0)
  
  # Calculate the estimate
  rep_D_obs <- matrix(newdata$D, nrow = nrow(newdata), ncol = nrow(newdata), byrow = TRUE)
  res_D <- rep_D_obs * (1 - t(rep_D_obs))  
  
  res_m1 <- matrix(m1, nrow = nrow(newdata), ncol = nrow(newdata), byrow = TRUE)
  res_m0 <- matrix(m0, nrow = nrow(newdata), ncol = nrow(newdata), byrow = FALSE)
  pij <- pnorm((res_m1 - res_m0) / sqrt(v1+v0)) 
  
  res <- sum(pij * res_D) / sum(res_D)
  return(res)
  
}

est_dr <- function(data, om, fit, Y_t_sep, Y_t_tog, Y_f_sep, Y_f_tog, w){ 
  # data = mixture of sample_X and RWD; need est_weighted()
  cohort <- data[data$S==1,]
  rwd <- data[data$S==0,]
  # cw term - only use validation cohort data
  t1 <- est_weighted(data = cbind(cohort,w))
  
  # om term - only use validation cohort data
  t2 <- est_om(data = cohort, om = om, fit = fit, Y_t_sep, Y_t_tog, Y_f_sep, Y_f_tog, w=w)
  
  # aug term - sum over RWD but om's coefs are from cohort
  t3 <- est_om_aug(fitdata=cohort, newdata=rwd, om=om, Y_t_sep, Y_f_sep)
  
  auc <- t1 - t2 + t3
  return(auc)
}

