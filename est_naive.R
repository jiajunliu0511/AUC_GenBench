est_naive <- function(data){
  roc_object <- roc(data$D, data$Y, direction="<")
  roc_object$auc
}

# est_naive <- function(data){
#   d <- data$D
#   y <- data$Y
#   
#   n <- nrow(data) # number of rows
#   
#   innerSum_numerator <- function(j) { 
#     # The inner sum is a function of j, looping over each i from 1 to n
#     d[1:n] * (1-d[j]) * 1*(y[1:n]>y[j])
#   }
#   
#   innerSum_denominator <- function(j) { 
#     # The inner sum is a function of j, looping over each i from 1 to n
#     d[1:n] * (1-d[j])
#   }
#   
#   auc_hat <- sum(sapply(1:n,innerSum_numerator))/sum(sapply(1:n,innerSum_denominator))
#   return(auc_hat)
# }
