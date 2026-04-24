gen_superpop <- function(N){

  X1 <- rnorm(N, mean = 1, sd = 0.5) # * sd = 1 # mean = 0.5, sd = 0.5
  X2 <- rnorm(N, mean = -1, sd = 0.5) # * sd = 1 # mean = -0.5, sd = 0.5
  X3 <- runif(N, min = 0, max = 1)
  
  # D ~ X (not SM or OM)
  alpha <- c(0.2, -0.25, -0.15, 0.25, 0.3)
  f <- alpha[1] + alpha[2]*X1 + alpha[3]*X2 + alpha[4]*X2*X3 + alpha[5]*X3^2
  p <- plogis(f)
  D <- rbinom(N,size = 1, prob = p)
  eps1 <- rnorm(sum(D),mean = 0, sd = 0.5) 
  eps0 <- rnorm(N-sum(D),mean = 0, sd = 0.5) 
  
  # Y ~ X + D (OM)
  # gamma <- c(0.2, -0.15, 0.2, 0.1, -0.1, 0.4, 0.4, 0.2) # 0.88
  gamma <- c(0.2, -0.15, 0.2, 0.1, -0.1, 0.15, 0.4, 0.2) # 0.88
  Y <- gamma[1] + gamma[2]*X1 + gamma[3]*X3 + gamma[4]*X2*X3 + gamma[5]*X2^2+ gamma[6]*D + gamma[7]*D*X1^2 + gamma[8]*D*X1*X3
  Y[D==1] <- Y[D==1]+eps1
  Y[D==0] <- Y[D==0]+eps0
  
  cbind(D,Y,X1,X2,X3) %>% data.frame()
}
## test AUC
# source("est_naive.R")
# set.seed(2025)
# N <- 500000
# sup <- gen_superpop(N)
# est_naive(sup)

## check Y and p
# hist(Y)
# hist(p)
# summary(Y)

## save the data
# setwd(dirname(rstudioapi::getSourceEditorContext()$path))
# set.seed(2025)
# N <- 500000
# sup <- gen_superpop(N)
# save(sup, file = "data_sup_new.RData")
