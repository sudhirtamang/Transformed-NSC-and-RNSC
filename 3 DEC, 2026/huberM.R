library(MASS)
library(FarmTest)
huberOp<-function(x,u,H){
  x<-as.vector(x)
  n=length(x)
  Mu=0
  for (i in 1:n) {
    Mu<-Mu+phi(x[i]-u,H)
  }
  Mu
} 
phi<-function(x,H){
  a=x
  if(abs(x)>H){
    if(x>H){
      a=H
    }else{
      a=-H
    }
  }
  a
}
HuberMu<-function(x,h=H1){
  x<-as.matrix(x)
  n=dim(x)[1]
  p=dim(x)[2]
  mu=numeric(p)
  Z=numeric(p)
  for (i in 1:p) {
    Z[i]=sum((x[,i]-mean(x[,i]))^4)/n
  }
  kap=sqrt(max(Z))
  L=(1/16)/(log(p)/n)
  K=4*kap*sqrt(L)
  H1=K*sqrt(n/log(p))
  for (i in 1:p) {
    X=x[,i]
    root1=uniroot(f=huberOp,c(min(X),max(X)),x=X,H=h,tol = 10e-4)
    mu[i]=root1$root
  }
  mu
}

Medd<-function(x,M=ceiling(2*log(p))){#test
  x<-as.matrix(x)
  n=dim(x)[1]
  p=dim(x)[2]
  lis1=findFac(n)$pos
  k=which.min(abs(lis1-M))
  k=lis1[k]
  i=n/k
  med1=matrix(0,i,p)
  for (j in 1:i) {
    med1[j,]=apply(x[((j-1)*k+1):(j*k),],2,mean)
  }
  mu=apply(med1, 2, median)
  mu
}

findFac <- function(x) {
  x <- as.integer(x)
  div <- seq_len(abs(x))
  factors <- div[x %% div == 0L]
  factors <- list(neg = -factors, pos = factors)
  return(factors)
}
Readplhuber<-function(x){
  x<-as.matrix(x)
  n=dim(x)[1]
  p=dim(x)[2]
  mu=sapply(1:p, function(i) {
    #h1=sqrt(var(x[,i]))
    huber.mean(x[,i])
  })
  mu
}