trun_cw <- function(w){
  w[w>0.9999] <- 0.9999
  w[w<0.0001] <- 0.0001
  nw <- w/sum(w)
  return(nw)
}