# packages
library(tidyverse)
library(pROC)
library(Metrics)
library(parallel)
library(tictoc)
source("gen_superpop_new.R")
source("est_naive.R")

N_i <- 50000
n <- 800
t <- 1000
S_sample <- as.formula(paste0("S ~ ", paste0(c("I(X1^2)","I(X2^2)","X1:X3"), collapse = " + ")))
v_model <- as.formula(paste("~", paste(attr(terms(S_sample), "term.labels"), collapse = " + "))) # remove S in formula

beta <- c(0.15, rep(0,3)) # no shift
beta <- c(0.15,0.3,-0.1,0.1) # moderate shift
beta <- c(0.15,0.45,-0.25,0.2) # severe shift

set.seed(2025)
naive <- c()
for (i in 1:t) {
  sup_i <- gen_superpop(N_i)
  X_matrix <- model.matrix(v_model, data = sup_i)
  sup_i <- sup_i %>%
    mutate(
      f = as.numeric(X_matrix %*% beta),
      p = plogis(f),
      S = rbinom(n(), 1, p) # S as an indicator of sample or not
    )
  sample_Xi <- sup_i %>% filter(S==1) %>% slice_sample(replace = FALSE, n = n)
  naive[i] <- est_naive(sample_Xi)[1]
}
auc_naive <- mean(naive, na.rm = TRUE)

naive_list <- mclapply(1:t, function(i){
  sup_i <- gen_superpop(N_i)
  X_matrix <- model.matrix(v_model, data = sup_i)
  sup_i <- sup_i %>%
    mutate(
      f = as.numeric(X_matrix %*% beta),
      p = plogis(f),
      S = rbinom(n(), 1, p) # S as an indicator of sample or not
    )
  sample_Xi <- sup_i %>% filter(S==1) %>% slice_sample(replace = FALSE, n = n)
  est_naive(sample_Xi)
}, mc.cores = detectCores())

auc_naive <- mean(unlist(naive_list), na.rm = TRUE)
abs(auc_naive-auc_true)
quantile(sup_i$p)
hist(sup_i$p)

