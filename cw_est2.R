caliweight.op <- function(df,varX,gf,M){
  
  require(Rsolnp)
  # na <- length(unique(df$A)) # number of treatment levels
  fn <- function(x){
    sum(x*log(x))
  } # set up estimating function
  constraints <- c(M,1)
  p <- NULL
  
  dfa <- df %>% select(all_of(varX)) # for binary treatment group
  gx_a <- apply(dfa, 1, gf) # first and second moment of each subjects
  
  eqn <- function(x){
    c <- NULL
    for (i in 1:nrow(gx_a)){
      c <- c(c, sum(x*gx_a[i,])) # for each layer in gx_a, we calculate the qi*g(X)
    }
    c <- c(c,sum(x)) ### last constraint sum of weights = 1 ###
    return(c)
  }
  nr <- nrow(dfa) # number of row in dfa
  x0 <- rep(1/nr,nr) # starting parameter vector
  sol <- solnp(pars = x0, fun = fn, eqfun = eqn, eqB = constraints,
               LB = rep(0,nr), UB = rep(1,nr), control = list(trace=0, tol=1e-6))
  p <- c(p, sol$pars)
  
  return(p)
}