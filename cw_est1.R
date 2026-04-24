caliweight.lg <- function(X,gtilde,calibrate){
  n <- nrow(X)
  k <- length(gtilde)
  if(identical(calibrate, "interaction")){
    d <- cbind(X,
               X^2,
               X[,1]*X[,2],
               X[,1]*X[,3],
               X[,1]*X[,4],
               X[,2]*X[,3],
               X[,2]*X[,4],
               X[,3]*X[,4])
  }
  if(identical(calibrate, "non-interaction")){
    d <- cbind(X,X^2)
  }
  if(identical(calibrate, "interaction_nY")){
    d <- cbind(X,
               X^2,
               X[,1]*X[,2],
               X[,1]*X[,3],
               X[,2]*X[,3])
  }
  
  fun<-function(lambda){
    f<-sapply(1:k, function(i) {
      sum(exp(d%*%lambda[1:k])*(d[,i]-gtilde[i]))
    })
  }
  sol<-nleqslv(rep(0,k),fun)
  lambda<-sol$x
  p<-exp(d%*%lambda[1:k])/sum(exp(d%*%lambda[1:k]))
  
  return(p)
}
