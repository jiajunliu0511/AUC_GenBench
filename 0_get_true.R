# get true auc
# packages
library(tidyverse)
library(pROC)
library(Metrics)
library(parallel)
source("gen_superpop_new.R")
source("est_naive.R")

# seed
set.seed(2025)

# output true auc
## method 1
n <- 1000
t <- 10000
auc_list <- list()
auc_list <- mclapply(1:t, function(i){
  di <- gen_superpop(n)
  est_naive(di)
}, mc.cores = detectCores())
auc_true <- mean(unlist(auc_list), na.rm = TRUE)

## method 2
N <- 500000
d <- gen_superpop(N)
auc_true <- est_naive(d)[1]
