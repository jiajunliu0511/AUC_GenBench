#setwd(dirname(rstudioapi::getSourceEditorContext()$path))
library(tidyverse)
library(nleqslv)
library(tictoc)
library(pROC)
library(Metrics)
library(parallel)
RNGkind("L'Ecuyer-CMRG")
set.seed(2025)

# Functions Preparation --------------------------------------------------------
# Notes: require the biomarker to be Y; outcome to be D; covariates to be X
## function for general use: est_fun.R
## function for simulation: est_fun_sim.R need pre-estimate cw under four scenarios
source("gen_superpop_new.R")
source("cw_est1.R") # caliweight.lg()
source("cw_est2.R") # caliweight.op()
source("est_naive.R") # est_naive
source("est_dr.R") # est_acw(), est_om, est_weighted, est_om_aug
source("est_fun_sim.R") # simulation
source("trun_cw.R") # truncation for CW

print(Sys.getenv("SLURM_ARRAY_TASK_ID"))
if (is.na(as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID")))) {
  test <- TRUE
  if (!exists("case")) {
    case <- 1
  }
  n_c <- 8
  n_b <- 2
  n <- 800 # number of patients being sampled each iteration = 400
  N_i <- 50000 # each iteration, generate 5000 subjects in sup
  M_i <- 8000 # generate RWD
  Times <- 5
} else {
  test <- FALSE
  case <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))
  n_b <- 100
  n_c <- as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK"))
  n <- 800 # number of patients being sampled each iteration = 400
  N_i <- 50000 # each iteration, generate 5000 subjects in sup
  M_i <- 8000 # generate RWD
  Times <- 1000 # now testing, after 800
}
print(str_glue("case = {case}"))
print(str_glue("test = {test}"))
print(str_glue("n_cores = {n_c}"))
print(str_glue("Times = {Times}"))
# case=2 # severe case, try on computer
load("data/setup.RData")
list2env(setup[case,], envir = .GlobalEnv)

if (!dir.exists("output")) {dir.create("output")}
if (!dir.exists("output/cache")) {dir.create("output/cache")}
writeLines("", str_glue("output/cache/prog_{case}.txt"))

# true AUC
# sup <- get(load("data/data_sup_new.RData"))
# auc_true <- est_naive(sup)

# Model Specification ----------------------------------------------------------
## sampling model --------------------------------------------------------------
# S_sample <- as.formula(paste0("S ~ ", paste0(c("X1","I(X3^2)","I(X2^2)","X1:X3"), collapse = " + "))) # before march 13
S_sample <- as.formula(paste0("S ~ ", paste0(c("I(X1^2)","I(X2^2)","X1:X3"), collapse = " + "))) # after march 13

if(case == 1){ # SRS: we use intercept model to fit SS
  S_correct <- as.formula(paste0("S ~ ", c("1"), collapse = " + "))
}else{
  S_correct <- S_sample
}
# S_incorrect <- as.formula(paste0("S ~ ", paste0(c("X1","X2","X3"), collapse = " + ")))
# S_incorrect <- as.formula(paste0("S ~ ", paste0(c("X2","X1:X2","I(X3^2)"), collapse = " + "))) # try later
S_incorrect <- as.formula(paste0("S ~ ", paste0(c("X2:X3","I(X3^2)"), collapse = " + "))) # try later
v_model <- as.formula(paste("~", paste(attr(terms(S_sample), "term.labels"), collapse = " + "))) # remove S in formula

## beta
beta <- unlist(beta)

## outcome model ---------------------------------------------------------------
## for manuscript and DGP (gamma)
Y_correct <- as.formula(paste0("Y ~ ", paste0(c("X1","X3","X2:X3","I(X2^2)","D","D:I(X1^2)","D:X1:X3"), collapse = " + ")))
Y_incorrect <- as.formula(paste0("Y ~ ", paste0(c("X1","X2","X3","D"), collapse = " + ")))

## for simulation
Y_correct_sep_D1 <- as.formula(paste0("Y ~ ", paste0(c("X1", "X3", "X2:X3", "I(X2^2)", "I(X1^2)", "X1:X3"), collapse = " + ")))
Y_correct_sep_D0 <- as.formula(paste0("Y ~ ", paste0(c("X1", "X3", "X2:X3", "I(X2^2)"), collapse = " + ")))
Y_correct_sep <- list(D0=Y_correct_sep_D0, D1=Y_correct_sep_D1)

Y_correct_full_sep_D1 <- Y_correct_full_sep_D0 <- as.formula(paste0("Y ~ ", paste0(c("X1","X2","X3",
                                                         "X1:X2","X1:X3","X2:X3",
                                                         "I(X1^2)","I(X2^2)","I(X3^2)"), collapse = " + ")))
Y_correct_full_sep <- list(D0=Y_correct_full_sep_D0, D1=Y_correct_full_sep_D1)

Y_incorrect_sep <- as.formula(paste0("Y ~ ", paste0(c("X2","X3","X2:X3"), collapse = " + ")))

# Simulation -------------------------------------------------------------------
dims <- list(1, 3, 2, 6, 3, 6, 6)
sim.est <- sim.se <- sim.cl <- sim.cu <- lapply(dims, function(ncol) matrix(NA, nrow = Times, ncol = ncol))
boot.est.res <- list()

run_sim <- function(i){
  res_list <- NULL
  se_list <- NULL
  cll_list <- NULL
  clu_list <- NULL
  
  tryCatch({
    # superpopulation
    sup_i <- gen_superpop(N_i)
    
    # biased sampling - validation cohort
    X_matrix <- model.matrix(v_model, data = sup_i) # v_model is defined outside, and based on S_correct
    sup_i <- sup_i %>%
      mutate(
        f = as.numeric(X_matrix %*% beta),
        p = plogis(f),
        S = rbinom(n(), 1, p) # S as an indicator of sample or not
      )
    sample_Xi <- sup_i %>% filter(S==1) %>% slice_sample(replace = FALSE, n = n)
    
    # RWD
    rwd_i <- gen_superpop(M_i) %>% mutate(f=NA, p=NA, Y=NA, S=0) # RWD does not contain Y, but have D and X
    
    # cohort + RWD
    dat_mix <- rbind(sample_Xi,rwd_i)
    
    # calibration weights (method 1)
    # sup_xi <- rwd_i %>% select(X1, X2, X3) %>% as.matrix() # use RWD as anchored population
    # M_int_nYi <- apply(cbind(sup_xi[,1:3],
    #                          sup_xi[,1:3]^2,
    #                          sup_xi[,1]*sup_xi[,2],
    #                          sup_xi[,1]*sup_xi[,3],
    #                          sup_xi[,2]*sup_xi[,3]),2,mean) # anchor information
    # 
    # M_nint_nYi <- apply(cbind(sup_xi[,1:3],
    #                           sup_xi[,1:3]^2),2,mean)
    # Zi <- sample_Xi %>% select(X1, X2, X3) %>% as.matrix() # covariates to be calibrated
    # 
    # cw1_int <- caliweight.lg(X = Zi,
    #                             gtilde = M_int_nYi,
    #                             calibrate = "interaction_nY")
    # cw1_nint <- caliweight.lg(X = Zi,
    #                              gtilde = M_nint_nYi,
    #                              calibrate = "non-interaction")
    
    # calibration weights (method 2)
    sample_df <- sample_Xi %>% select(X1, X2, X3) %>% as.data.frame()
    sup_xi_df <- rwd_i %>% select(X1, X2, X3) %>% as.data.frame()
    nX <- 3
    varX <- paste0("X",1:nX)
    
    M_nint <- c(mean(sup_xi_df$X1), mean(sup_xi_df$X1^2),
                mean(sup_xi_df$X2), mean(sup_xi_df$X2^2),
                mean(sup_xi_df$X3), mean(sup_xi_df$X3^2))
    gf_nint <- function(x){
      res <- as.vector(c(x[1], x[1]^2,
                         x[2], x[2]^2,
                         x[3], x[3]^2))
      return(as.numeric(res))
    }
    M_int <- c(mean(sup_xi_df$X1), mean(sup_xi_df$X1^2),
               mean(sup_xi_df$X2), mean(sup_xi_df$X2^2),
               mean(sup_xi_df$X3), mean(sup_xi_df$X3^2),
               mean(sup_xi_df$X1 * sup_xi_df$X2), 
               mean(sup_xi_df$X1 * sup_xi_df$X3), 
               mean(sup_xi_df$X2 * sup_xi_df$X3))
    gf_int <- function(x){
      res <- as.vector(c(x[1], x[1]^2,
                         x[2], x[2]^2,
                         x[3], x[3]^2,
                         x[1]*x[2], 
                         x[1]*x[3],
                         x[2]*x[3]))
      return(as.numeric(res))
    }
    cw1_nint <- caliweight.op(sample_df,varX,gf_nint,M_nint)
    cw1_int <- caliweight.op(sample_df,varX,gf_int,M_int)
    
    # truncation for cw
    cw1.nY.int <- trun_cw(cw1_int)
    cw1.nY.nint <- trun_cw(cw1_nint)
    
    # point estimates results
    res_list <- list(
      naive <- est_fun_sim(data = dat_mix, method = "naive")[1],
      ipsw <- cbind(
        est_fun_sim(data = dat_mix, method="ipsw", truep = "TRUE"),
        est_fun_sim(data = dat_mix, method="ipsw", truep = "FALSE", sm = "TRUE"),
        est_fun_sim(data = dat_mix, method="ipsw", truep = "FALSE", sm = "FALSE")
        ),
      cw <- cbind(
        est_fun_sim(data = dat_mix, method="cw",adjust_Y = "FALSE", interaction = "TRUE", cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint),
        est_fun_sim(data = dat_mix, method="cw",adjust_Y = "FALSE", interaction = "FALSE", cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint)
        ),
      om <- cbind(
        # correct OM - oracle model
        est_fun_sim(data = dat_mix, method = "om", om = "TRUE", fit = "separate", adjust_Y="FALSE", interaction="TRUE", Y_t_sep = Y_correct_sep,cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint),
        est_fun_sim(data = dat_mix, method = "om", om = "TRUE", fit = "separate", adjust_Y="FALSE", interaction="FALSE", Y_t_sep = Y_correct_sep,cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint),
        #            - full model
        est_fun_sim(data = dat_mix, method = "om", om = "TRUE", fit = "separate", adjust_Y="FALSE", interaction="TRUE", Y_t_sep = Y_correct_full_sep,cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint),
        est_fun_sim(data = dat_mix, method = "om", om = "TRUE", fit = "separate", adjust_Y="FALSE", interaction="FALSE", Y_t_sep = Y_correct_full_sep,cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint),

        # wrong OM
        est_fun_sim(data = dat_mix, method = "om", om = "FALSE", fit = "separate", adjust_Y="FALSE", interaction="TRUE", Y_f_sep = Y_incorrect_sep,cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint),
        est_fun_sim(data = dat_mix, method = "om", om = "FALSE", fit = "separate", adjust_Y="FALSE", interaction="FALSE", Y_f_sep = Y_incorrect_sep,cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint)
      ),
      om_rwd <- cbind(
        # correct OM - oracle model
        est_fun_sim(data = dat_mix, method = "om_rwd", om = "TRUE", Y_t_sep = Y_correct_sep),
        #            - full model
        est_fun_sim(data = dat_mix, method = "om_rwd", om = "TRUE", Y_t_sep = Y_correct_full_sep),
        # wrong OM
        est_fun_sim(data = dat_mix, method = "om_rwd", om = "FALSE",Y_f_sep = Y_incorrect_sep)
      ),
      acw <- cbind(
        # correct OM - oracle model
        est_fun_sim(data = dat_mix, method = "acw", # choose acw method
                    adjust_Y = "FALSE", interaction = "TRUE", cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint, # choose cw weights
                    om = "TRUE", fit = "separate", Y_t_sep = Y_correct_sep, Y_f_sep = Y_incorrect_sep),# choose om model
        est_fun_sim(data = dat_mix, method = "acw",
                    adjust_Y = "FALSE", interaction = "FALSE",cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint,
                    om = "TRUE", fit = "separate", Y_t_sep = Y_correct_sep, Y_f_sep = Y_incorrect_sep),
        # correct OM - full model
        est_fun_sim(data = dat_mix, method = "acw",
                    adjust_Y = "FALSE", interaction = "TRUE",cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint,
                    om = "TRUE", fit = "separate", Y_t_sep = Y_correct_full_sep, Y_f_sep = Y_incorrect_sep),
        est_fun_sim(data = dat_mix, method = "acw",
                    adjust_Y = "FALSE", interaction = "FALSE",cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint,
                    om = "TRUE", fit = "separate", Y_t_sep = Y_correct_full_sep, Y_f_sep = Y_incorrect_sep),
        # wrong OM
        est_fun_sim(data = dat_mix, method = "acw",
                    adjust_Y = "FALSE", interaction = "TRUE",cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint,
                    om = "FALSE", fit = "separate", Y_t_sep = Y_correct_sep, Y_f_sep = Y_incorrect_sep),
        est_fun_sim(data = dat_mix, method = "acw",
                    adjust_Y = "FALSE", interaction = "FALSE",cw1.nY.int=cw1.nY.int, cw1.nY.nint=cw1.nY.nint,
                    om = "FALSE", fit = "separate", Y_t_sep = Y_correct_sep, Y_f_sep = Y_incorrect_sep)
      ),
      aipsw <- cbind(
        # only consider oracle model so far
        # correct SM, correct OM
        est_fun_sim(data = dat_mix, method = "aipsw", # choose acw method
                    truep = "FALSE", sm = "TRUE",
                    om = "TRUE", fit = "separate", Y_t_sep = Y_correct_sep),
        est_fun_sim(data = dat_mix, method = "aipsw", # choose acw method
                    truep = "FALSE", sm = "TRUE",
                    om = "TRUE", fit = "separate", Y_t_sep = Y_correct_full_sep),
        # correct SM, incorrect OM 
        est_fun_sim(data = dat_mix, method = "aipsw", # choose acw method
                    truep = "FALSE", sm = "TRUE",
                    om = "FALSE", fit = "separate", Y_f_sep = Y_incorrect_sep),
        # incorrect SM, correct OM
        est_fun_sim(data = dat_mix, method = "aipsw", # choose acw method
                    truep = "FALSE", sm = "FALSE",
                    om = "TRUE", fit = "separate", Y_t_sep = Y_correct_sep),
        est_fun_sim(data = dat_mix, method = "aipsw", # choose acw method
                    truep = "FALSE", sm = "FALSE",
                    om = "TRUE", fit = "separate", Y_t_sep = Y_correct_full_sep),
        # incorrect SM, incorrect OM
        est_fun_sim(data = dat_mix, method = "aipsw", # choose acw method
                    truep = "FALSE", sm = "FALSE",
                    om = "FALSE", fit = "separate", Y_f_sep = Y_incorrect_sep)
      )
      
    )
    
    # bootstrap
    pe_boot <- map_dfr(1:n_b, ~{
      dat_boot <- dat_mix %>% 
        group_by(S) %>% 
        slice_sample(prop = 1, replace = TRUE) %>% 
        ungroup()
      
      # calibration weights (method 1)
      # sup_xi_boot <- dat_boot %>% filter(S==0) %>% select(X1, X2, X3) %>% as.matrix() # use RWD as anchored population
      # M_int_nYi_boot <- apply(cbind(sup_xi_boot[,1:3],
      #                          sup_xi_boot[,1:3]^2,
      #                          sup_xi_boot[,1]*sup_xi_boot[,2],
      #                          sup_xi_boot[,1]*sup_xi_boot[,3],
      #                          sup_xi_boot[,2]*sup_xi_boot[,3]),2,mean) # anchor information
      # 
      # M_nint_nYi_boot <- apply(cbind(sup_xi_boot[,1:3],
      #                                sup_xi_boot[,1:3]^2),2,mean)
      # Zi_boot <- dat_boot %>% filter(S==1) %>% select(X1, X2, X3) %>% as.matrix() # covariates to be calibrated
      # 
      # cw1.nY.int.i.boot <- caliweight.lg(X = Zi_boot,
      #                               gtilde = M_int_nYi_boot,
      #                               calibrate = "interaction_nY")
      # cw1.nY.nint.i.boot <- caliweight.lg(X = Zi_boot,
      #                                gtilde = M_nint_nYi_boot,
      #                                calibrate = "non-interaction")
      
      # calibration weights (method 2)
      sample_df_boot <- dat_boot %>% filter(S==1) %>% select(X1, X2, X3) %>% as.data.frame()
      sup_xi_df_boot <- dat_boot %>% filter(S==0) %>% select(X1, X2, X3) %>% as.data.frame()
      nX <- 3
      varX <- paste0("X",1:nX)
      
      M_nint_boot <- c(mean(sup_xi_df_boot$X1), mean(sup_xi_df_boot$X1^2),
                  mean(sup_xi_df_boot$X2), mean(sup_xi_df_boot$X2^2),
                  mean(sup_xi_df_boot$X3), mean(sup_xi_df_boot$X3^2))
      gf_nint <- function(x){
        res <- as.vector(c(x[1], x[1]^2,
                           x[2], x[2]^2,
                           x[3], x[3]^2))
        return(as.numeric(res))
      }
      M_int_boot <- c(mean(sup_xi_df_boot$X1), mean(sup_xi_df_boot$X1^2),
                 mean(sup_xi_df_boot$X2), mean(sup_xi_df_boot$X2^2),
                 mean(sup_xi_df_boot$X3), mean(sup_xi_df_boot$X3^2),
                 mean(sup_xi_df_boot$X1 * sup_xi_df_boot$X2), 
                 mean(sup_xi_df_boot$X1 * sup_xi_df_boot$X3), 
                 mean(sup_xi_df_boot$X2 * sup_xi_df_boot$X3))
      gf_int <- function(x){
        res <- as.vector(c(x[1], x[1]^2,
                           x[2], x[2]^2,
                           x[3], x[3]^2,
                           x[1]*x[2], 
                           x[1]*x[3],
                           x[2]*x[3]))
        return(as.numeric(res))
      }
      cw1_nint.boot <- caliweight.op(sample_df_boot,varX,gf_nint,M_nint_boot)
      cw1_int.boot <- caliweight.op(sample_df_boot,varX,gf_int,M_int_boot)
      
      # truncation for cw
      cw1.nY.int.boot <- trun_cw(cw1_int.boot)
      cw1.nY.nint.boot <- trun_cw(cw1_nint.boot)
      
      res_boot <- cbind(
        est_fun_sim(data = dat_boot, method = "naive")[1],
        
        est_fun_sim(data = dat_boot, method="ipsw", truep = "TRUE"),
        est_fun_sim(data = dat_boot, method="ipsw", truep = "FALSE", sm = "TRUE"),
        est_fun_sim(data = dat_boot, method="ipsw", truep = "FALSE", sm = "FALSE"),
        
        est_fun_sim(data = dat_boot, method="cw",adjust_Y = "FALSE", interaction = "TRUE", cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot),
        est_fun_sim(data = dat_boot, method="cw",adjust_Y = "FALSE", interaction = "FALSE", cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot),
       
        est_fun_sim(data = dat_boot, method = "om", om = "TRUE", fit = "separate", adjust_Y="FALSE", interaction="TRUE", Y_t_sep = Y_correct_sep,cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot),
        est_fun_sim(data = dat_boot, method = "om", om = "TRUE", fit = "separate", adjust_Y="FALSE", interaction="FALSE", Y_t_sep = Y_correct_sep,cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot),
        est_fun_sim(data = dat_boot, method = "om", om = "TRUE", fit = "separate", adjust_Y="FALSE", interaction="TRUE", Y_t_sep = Y_correct_full_sep,cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot),
        est_fun_sim(data = dat_boot, method = "om", om = "TRUE", fit = "separate", adjust_Y="FALSE", interaction="FALSE", Y_t_sep = Y_correct_full_sep,cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot),
        est_fun_sim(data = dat_boot, method = "om", om = "FALSE", fit = "separate", adjust_Y="FALSE", interaction="TRUE", Y_f_sep = Y_incorrect_sep,cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot),
        est_fun_sim(data = dat_boot, method = "om", om = "FALSE", fit = "separate", adjust_Y="FALSE", interaction="FALSE", Y_f_sep = Y_incorrect_sep,cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot),
        
        est_fun_sim(data = dat_boot, method = "om_rwd", om = "TRUE", Y_t_sep = Y_correct_sep),
        est_fun_sim(data = dat_boot, method = "om_rwd", om = "TRUE", Y_t_sep = Y_correct_full_sep),
        est_fun_sim(data = dat_boot, method = "om_rwd", om = "FALSE",Y_f_sep = Y_incorrect_sep),
        
        est_fun_sim(data = dat_boot, method = "acw", 
                      adjust_Y = "FALSE", interaction = "TRUE", cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot, # choose cw weights
                      om = "TRUE", fit = "separate", Y_t_sep = Y_correct_sep, Y_f_sep = Y_incorrect_sep),# choose om model
        est_fun_sim(data = dat_boot, method = "acw",
                      adjust_Y = "FALSE", interaction = "FALSE",cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot,
                      om = "TRUE", fit = "separate", Y_t_sep = Y_correct_sep, Y_f_sep = Y_incorrect_sep),
        est_fun_sim(data = dat_boot, method = "acw",
                      adjust_Y = "FALSE", interaction = "TRUE",cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot,
                      om = "TRUE", fit = "separate", Y_t_sep = Y_correct_full_sep, Y_f_sep = Y_incorrect_sep),
        est_fun_sim(data = dat_boot, method = "acw",
                      adjust_Y = "FALSE", interaction = "FALSE",cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot,
                      om = "TRUE", fit = "separate", Y_t_sep = Y_correct_full_sep, Y_f_sep = Y_incorrect_sep),
        est_fun_sim(data = dat_boot, method = "acw",
                      adjust_Y = "FALSE", interaction = "TRUE",cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot,
                      om = "FALSE", fit = "separate", Y_t_sep = Y_correct_sep, Y_f_sep = Y_incorrect_sep),
        est_fun_sim(data = dat_boot, method = "acw",
                      adjust_Y = "FALSE", interaction = "FALSE",cw1.nY.int=cw1.nY.int.boot, cw1.nY.nint=cw1.nY.nint.boot,
                      om = "FALSE", fit = "separate", Y_t_sep = Y_correct_sep, Y_f_sep = Y_incorrect_sep),
        
        est_fun_sim(data = dat_boot, method = "aipsw", truep = "FALSE", sm = "TRUE", om = "TRUE", fit = "separate", Y_t_sep = Y_correct_sep),
        est_fun_sim(data = dat_boot, method = "aipsw", truep = "FALSE", sm = "TRUE", om = "TRUE", fit = "separate", Y_t_sep = Y_correct_full_sep),
        est_fun_sim(data = dat_boot, method = "aipsw", truep = "FALSE", sm = "TRUE", om = "FALSE", fit = "separate", Y_f_sep = Y_incorrect_sep),
        est_fun_sim(data = dat_boot, method = "aipsw", truep = "FALSE", sm = "FALSE", om = "TRUE", fit = "separate", Y_t_sep = Y_correct_sep),
        est_fun_sim(data = dat_boot, method = "aipsw", truep = "FALSE", sm = "FALSE", om = "TRUE", fit = "separate", Y_t_sep = Y_correct_full_sep),
        est_fun_sim(data = dat_boot, method = "aipsw", truep = "FALSE", sm = "FALSE", om = "FALSE", fit = "separate", Y_f_sep = Y_incorrect_sep)
        )
      as.data.frame(res_boot)
    })
    se_boot <- apply(pe_boot, 2, sd)
    se_list <- list(
      matrix(se_boot[1]),
      matrix(se_boot[2:4],nrow = 1),
      matrix(se_boot[5:6],nrow = 1),
      matrix(se_boot[7:12],nrow = 1),
      matrix(se_boot[13:15],nrow = 1),
      matrix(se_boot[16:21],nrow = 1),
      matrix(se_boot[22:27],nrow = 1)
    )
    cll_list <- Map(function(res,se) res - qnorm(0.975)*se, res_list, se_list)
    clu_list <- Map(function(res,se) res + qnorm(0.975)*se, res_list, se_list)
  }, error = function(e){
    error_msg <- conditionMessage(e)
    save(
      error_msg, 
      file = str_glue("output/cache/err_{case}_{i}.RData")
    )
  })
  # output
  cat(i, "\n", file = str_glue("output/cache/prog_{case}.txt"), 
      append = TRUE)
  return(list(res_list=res_list, se_list=se_list, pe_boot=pe_boot, cll_list = cll_list,clu_list = clu_list))
}

# execute the simulation ----
tic("timer")
sim_results <- mclapply(1:Times, run_sim, mc.cores = n_c)
timer <- toc()
RunTime <- unname(timer$toc - timer$tic)
save(sim_results, RunTime, file = str_glue("output/cache/raw_{case}.RData"))

# summarize simulation results ----
for (i in seq_along(sim_results)) {
  if (!is.null(sim_results[[i]])) {
    # store bootstrap PE for each iteration, # element = Times, # row = n_b
    boot.est.res[[i]] <- sim_results[[i]]$pe_boot
    # store est for each iteration, # element = types of methods, # row = Times
    for (j in seq_along(sim.est)) {
      sim.est[[j]][i, ] <- sim_results[[i]]$res_list[[j]]
    }
    # store se for each iteration, derived from bootstrap, # element = types of methods, # row = Times
    for (j in seq_along(sim.est)) {
      sim.se[[j]][i, ] <- sim_results[[i]]$se_list[[j]]
    }
    # store ci
    for (j in seq_along(sim.est)) {
      sim.cl[[j]][i, ] <- sim_results[[i]]$cll_list[[j]]
    }
    for (j in seq_along(sim.est)) {
      sim.cu[[j]][i, ] <- sim_results[[i]]$clu_list[[j]]
    }
  }
}

name <- function(lt){
  colnames(lt[[1]]) <- "naive"
  colnames(lt[[2]]) <- c("ipsw truep","ipsw T","ipsw F")
  colnames(lt[[3]]) <- c("cw interaction","cw moment")
  colnames(lt[[4]]) <- c("om T(oracle)_interaction","om T(oracle)_moment",
                         "om T(full)_interaction","om T(full)_moment",
                         "om F_interaction","om F_moment")
  colnames(lt[[5]]) <- c("om_rwd T(oracle)",
                         "om_rwd T(full)",
                         "om_rwd F")
  colnames(lt[[6]]) <- c("acw T(oracle)_interaction","acw T(oracle)_moment",
                         "acw T(full)_interaction","acw T(full)_moment",
                         "acw F_interaction","acw F_moment")
  colnames(lt[[7]]) <- c("aipsw smT omT(oracle)","aipsw smT omT(full)",
                         "aipsw smT omF",
                         "aipsw smF omT(oracle)","aipsw smF omT(full)",
                         "aipsw smF omF")
  return(lt)
}

sim.est <- name(sim.est)
sim.se <- name(sim.se)
sim.cl <- name(sim.cl)
sim.cu <- name(sim.cu)
save(sim.est, RunTime, file = str_glue("output/cache/raw_est_{case}.RData"))
save(sim.se, file = str_glue("output/cache/raw_se_{case}.RData"))
save(sim.cl, file = str_glue("output/cache/raw_cl_{case}.RData"))
save(sim.cu, file = str_glue("output/cache/raw_cu_{case}.RData"))
save(boot.est.res, file = str_glue("output/cache/raw_bootest_{case}.RData"))

# coverage probability ----
## std ----
sim.cp.std <- do.call(cbind,  Map(function(est,se){
  ifelse(auc_true > est - qnorm(0.975) * se & auc_true < est + qnorm(0.975) * se, 1,0)
}, sim.est, sim.se)) %>% as.data.frame()

## basic quantile ----
# pe: each iteration, each method, have n_b pe
bootCI_qt <- function(pe, alpha=0.05){

  M <- length(pe)
  sorted_boot <- pe %>% sort()
  r1 <- ceiling((M+1) * (alpha/2))
  r2 <- ceiling((M+1) * (1-alpha/2))

  r1 <- max(1,r1)
  r2 <- min(M,r2)

  cil <- sorted_boot[r1]
  ciu <- sorted_boot[r2]
  c <- ifelse((auc_true > cil) & (auc_true < ciu),1,0)
  return(c)
}

sim.cp.qt <- do.call(rbind, lapply(boot.est.res, function(mat){
  apply(mat, 2, function(col) bootCI_qt(pe = col, alpha = 0.05))
})) %>% as.data.frame()

## complex quantile ----
bootCI_qt_complex <- function(pe, est, alpha){
  M <- length(pe) # pe is a vector/column
  sorted_boot <- pe %>% sort()
  r1 <- ceiling((M+1) * (1-alpha/2))
  r2 <- ceiling((M+1) * (alpha/2))

  r1 <- min(M,r1)
  r2 <- max(1,r2)

  cil <- 2 * est - sorted_boot[r1]
  ciu <- 2 * est - sorted_boot[r2]
  c <- ifelse((auc_true > cil) & (auc_true < ciu),1,0)
  return(c)
}

sim.cp.qt.complex <- do.call(rbind, lapply(seq_along(boot.est.res),function(i){
  mat <- boot.est.res[[i]] # i = iteration index
  est_col <- do.call(cbind, sim.est)[i,] # sim.est.c = (Times, methods)
  res_matrix <- Map(function(col, est) bootCI_qt_complex(pe = col, est = est, alpha = 0.05), as.data.frame(mat) ,est_col)
  do.call(cbind, res_matrix)
})) %>% as.data.frame()

## bias correction quantile ----
bootCI_qt_bc <- function(pe, est, alpha){
  M <- length(pe) # pe is a vector/column
  sorted_boot <- pe %>% sort()
  
  prob <- sum(pe<=est)/M
  if(prob==0){
    w0 <- qnorm(max(prob,0.0001))
  }else if(prob==1){
    w0 <- qnorm(min(prob,0.9999))
  }else{
    w0 <- qnorm(prob)
  }
  
  r1 <- ceiling((M+1) * pnorm(2*w0 - qnorm(1-alpha/2)))
  r2 <- ceiling((M+1) * pnorm(2*w0 + qnorm(1-alpha/2)))
  
  r1 <- max(1,r1)
  r2 <- min(M,r2)
  
  cil <- sorted_boot[r1]
  ciu <- sorted_boot[r2]
  
  c <- ifelse((auc_true > cil) & (auc_true < ciu),1,0)
  return(c)
}

sim.cp.qt.bc <- do.call(rbind, lapply(seq_along(boot.est.res),function(i){
  mat <- boot.est.res[[i]] # i = iteration index
  est_col <- do.call(cbind, sim.est)[i,] # sim.est.c = (Times, methods)
  res_matrix <- Map(function(col, est) bootCI_qt_bc(pe = col, est = est, alpha = 0.05), mat, est_col)
  do.call(cbind, res_matrix)
})) %>% as.data.frame()

## store cp data frame into list ----
col_splits <- do.call(cbind,dims) %>% as.vector() # how to arrange
cp_transform <- function(dt, col_sp){
  ind_splits <- split(seq_len(ncol(dt)), rep(seq_along(col_sp), col_sp))
  sim.cp <- lapply(ind_splits, function(col){
    dt[,col, drop = FALSE]
  })
  return(sim.cp)
}
cp.res.std <- cp_transform(sim.cp.std, col_splits) # standard
cp.res.bq <- cp_transform(sim.cp.qt, col_splits) # basic quantile
cp.res.cq <- cp_transform(sim.cp.qt.complex, col_splits) # complex quantile
cp.res.bc <- cp_transform(sim.cp.qt.bc, col_splits) # bias correction quantile

# name the results ----
cp.res.std <- name(cp.res.std)
cp.res.bq <- name(cp.res.bq)
cp.res.cq <- name(cp.res.cq)
cp.res.bc <- name(cp.res.bc)
sim.cp <- list(cp.res.std=cp.res.std,
               cp.res.bq=cp.res.bq,
               cp.res.cq=cp.res.cq,
               cp.res.bc=cp.res.bc)

# save raw results ----
save(sim.cp, file = str_glue("output/cache/raw_cp_{case}.RData"))

# summary table ----
summarize_results <- function(mat, metrics = c("Mean", "SD", "MSE"), true_value = NULL) {
  summary_df <- data.frame(Method = colnames(mat))
  if ("Mean" %in% metrics) summary_df$Mean <- colMeans(mat, na.rm = TRUE)
  if ("SD" %in% metrics) summary_df$SD <- apply(mat, 2, sd, na.rm = TRUE)
  if ("MSE" %in% metrics && !is.null(true_value)) {
    summary_df$MSE <- colMeans((mat - true_value)^2, na.rm = TRUE)
  }
  return(summary_df)
}

## cp
cp_datasets <- list(std = cp.res.std, bq = cp.res.bq, cq = cp.res.cq, bc = cp.res.bc)
result_tables_cp <- lapply(names(cp_datasets), function(name) {
  df <- do.call(rbind, lapply(cp_datasets[[name]], summarize_results, metrics = c("Mean")))
  df$MethodType <- name  # Add a column to identify the source dataset
  colnames(df)[2] <- "CP"
  return(df)
})
result_table_cp <- do.call(rbind, result_tables_cp) %>% pivot_wider(names_from = MethodType,
                                                                    values_from = CP)

## se
result_table_se <- do.call(rbind, lapply(sim.se, summarize_results, metrics = c("Mean")))
colnames(result_table_se)[2] <- "SE"

## ci
result_table_cl <- do.call(rbind, lapply(sim.cl, summarize_results, metrics = c("Mean")))
colnames(result_table_cl)[2] <- "CIL"
result_table_cu <- do.call(rbind, lapply(sim.cu, summarize_results, metrics = c("Mean")))
colnames(result_table_cu)[2] <- "CIU"

## est
result_table_est <- do.call(rbind, lapply(sim.est, summarize_results, 
                                          metrics = c("Mean", "SD", "MSE"), true_value = auc_true))

## combine
result_table_est <- transform(result_table_est,
                              Group = sapply(strsplit(Method, " "), `[`, 1),
                              True = rep(auc_true, nrow(result_table_est)),
                              Bias = abs(Mean - auc_true),
                              RB_perc = abs(Mean - auc_true) / auc_true * 100,
                              SMSE = sqrt(MSE))

result_table <- cbind(result_table_est, SE = result_table_se$SE, CIL = result_table_cl$CIL,CIU = result_table_cu$CIU, CP = result_table_cp[2:5]) %>% select(
  Group, Method, True, Mean, Bias, RB_perc, SD, SE, CIL, CIU, MSE, SMSE, CP.std, CP.bq, CP.cq, CP.bc
  )
result_table_rd <- result_table %>% mutate(across(c(True, Mean, RB_perc, SD, SE, CIL, CIU, CP.std, CP.bq, CP.cq,CP.bc), ~ round(.,3)),
               across(c(Bias, SMSE), ~ round(.,4)),
               across(c(MSE), ~ round(.,5)))

save(result_table, file = str_glue("output/summary_{case}.RData"))
save(result_table_rd, file = str_glue("output/summary_rd_{case}.RData"))
