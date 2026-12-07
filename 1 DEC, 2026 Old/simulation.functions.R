
InvNorm<-function(x,c=NULL){
  f<-ecdf(x)
  n<-length(x)
  
  transform<-function(t){
    t.norm<-(f(t)-c/n)*n/(n-2*c+1)
    t.norm[t.norm<1e-6]<-(1-c)/(n-2*c+1)
    t.norm<-qnorm(t.norm)
    t.norm
  }
  x.norm<-transform(x)
  list(x.norm=x.norm,transform=transform)
}

getnorm.w<-function(x,W.parameter=NULL){
  f<-ecdf(x)
  n<-length(x)
  
  if(missing(W.parameter))W.parameter=1/n
  transform<-function(t){
    t.norm<-f(t)
    t.norm[t.norm<W.parameter]<-W.parameter
    t.norm[t.norm>1-W.parameter]<-1-W.parameter
    t.norm<-qnorm(t.norm)
    t.norm
  }
  
  x.norm<-transform(x)
  list(x.norm=x.norm,transform=transform)
}

Med.A1 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  Model1 <- pamr.huber(mydata,method = "median", hodmet="mean",h3=400, C1=10)
  CV1 <- pamr.cv1(Model1, mydata, method = "median", hodmet="mean", C1=10,h3=400, nfold = 10)
  a1=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a1[length(a1)]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[a1[length(a1)]]
  IC1=Model1$IC[a1[length(a1)]]
  c(er1,C1,IC1)
}


Med.A2 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  Model1 <- pamr.huber(mydata,method = "median", hodmet="mean",h3=400, C1=10)
  CV1 <- pamr.cv1(Model1, mydata, method = "median", hodmet="mean", C1=10,h3=400, nfold = 10)
  a1=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a1[length(a1)]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[a1[length(a1)]]
  IC1=Model1$IC[a1[length(a1)]]
  c(er1,C1,IC1)
}

Med.A3 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  Model1 <- pamr.huber(mydata,method = "median", hodmet="mean",h3=400, C1=10)
  CV1 <- pamr.cv1(Model1, mydata, method = "median", hodmet="mean", C1=10,h3=400, nfold = 10)
  a1=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a1[length(a1)]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[a1[length(a1)]]
  IC1=Model1$IC[a1[length(a1)]]
  c(er1,C1,IC1)
}

Med.A4 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  Model1 <- pamr.huber(mydata,method = "median", hodmet="mean",h3=400, C1=10)
  CV1 <- pamr.cv1(Model1, mydata, method = "median", hodmet="mean", C1=10,h3=400, nfold = 10)
  a1=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a1[length(a1)]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[a1[length(a1)]]
  IC1=Model1$IC[a1[length(a1)]]
  c(er1,C1,IC1)
}

Med.B1 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  Model1 <- pamr.huber(mydata,method = "median", hodmet="mean",h3=400, C1=15)
  CV1 <- pamr.cv1(Model1, mydata, method = "median", hodmet="mean", C1=15,h3=400, nfold = 10)
  a1=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a1[length(a1)]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[a1[length(a1)]]
  IC1=Model1$IC[a1[length(a1)]]
  c(er1,C1,IC1)
}

Med.B2 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  Model1 <- pamr.huber(mydata,method = "median", hodmet="mean",h3=400, C1=15)
  CV1 <- pamr.cv1(Model1, mydata, method = "median", hodmet="mean", C1=15,h3=400, nfold = 10)
  a1=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a1[length(a1)]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[a1[length(a1)]]
  IC1=Model1$IC[a1[length(a1)]]
  c(er1,C1,IC1)
}

Med.B3 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  Model1 <- pamr.huber(mydata,method = "median", hodmet="mean",h3=400, C1=15)
  CV1 <- pamr.cv1(Model1, mydata, method = "median", hodmet="mean", C1=15,h3=400, nfold = 10)
  a1=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a1[length(a1)]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[a1[length(a1)]]
  IC1=Model1$IC[a1[length(a1)]]
  c(er1,C1,IC1)
}

Med.B4 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  Model1 <- pamr.huber(mydata,method = "median", hodmet="mean",h3=400, C1=15)
  CV1 <- pamr.cv1(Model1, mydata, method = "median", hodmet="mean", C1=15,h3=400, nfold = 10)
  a1=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a1[length(a1)]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[a1[length(a1)]]
  IC1=Model1$IC[a1[length(a1)]]
  c(er1,C1,IC1)
}

RNSC.A1 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h1),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[j], C1=10)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="mean", h1[j], C1=10, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a1=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[a1], C1=10)
  Re <- pamr.predict0(Model1,X, method = "mean", threshold = Model1$threshold[er0[2,a1]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[er0[2,a1]]
  IC1=Model1$IC[er0[2,a1]]
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[j], C1=10)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h1[a1], h2[j], C1=10, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[a2], C1=10)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  
  X.norm <- matrix(0, p, n)
  Xt.norm <- matrix(0, p, n)
  for(i in 1:p){
    obj.norm <- InvNorm(Xt[i, ], c = 0)
    Xt.norm[i, ] <- obj.norm$x.norm
    X.norm[i, ] <- obj.norm$transform(X[i, ])
  }
  X <- X.norm
  Xt <- Xt.norm
  mydata <- list(x = Xt, y = Yt)
  
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=10)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=10, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er1,er2,er3,C1,IC1,C2,IC2,C3,IC3)
}


RNSC.A2 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h1),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[j], C1=10)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="mean", h1[j], C1=10, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a1=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[a1], C1=10)
  Re <- pamr.predict0(Model1,X, method = "mean", threshold = Model1$threshold[er0[2,a1]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[er0[2,a1]]
  IC1=Model1$IC[er0[2,a1]]
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[j], C1=10)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h1[a1], h2[j], C1=10, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[a2], C1=10)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  
  X.norm <- matrix(0, p, n)
  Xt.norm <- matrix(0, p, n)
  for(i in 1:p){
    obj.norm <- InvNorm(Xt[i, ], c = 0)
    Xt.norm[i, ] <- obj.norm$x.norm
    X.norm[i, ] <- obj.norm$transform(X[i, ])
  }
  X <- X.norm
  Xt <- Xt.norm
  mydata <- list(x = Xt, y = Yt)
  
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=10)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=10, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er1,er2,er3,C1,IC1,C2,IC2,C3,IC3)
}


RNSC.A3 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h1),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[j], C1=10)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="mean", h1[j], C1=10, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a1=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[a1], C1=10)
  Re <- pamr.predict0(Model1,X, method = "mean", threshold = Model1$threshold[er0[2,a1]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[er0[2,a1]]
  IC1=Model1$IC[er0[2,a1]]
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[j], C1=10)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h1[a1], h2[j], C1=10, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[a2], C1=10)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  
  X.norm <- matrix(0, p, n)
  Xt.norm <- matrix(0, p, n)
  for(i in 1:p){
    obj.norm <- InvNorm(Xt[i, ], c = 0)
    Xt.norm[i, ] <- obj.norm$x.norm
    X.norm[i, ] <- obj.norm$transform(X[i, ])
  }
  X <- X.norm
  Xt <- Xt.norm
  mydata <- list(x = Xt, y = Yt)
  
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=10)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=10, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er1,er2,er3,C1,IC1,C2,IC2,C3,IC3)
}


RNSC.A4 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h1),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[j], C1=10)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="mean", h1[j], C1=10, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a1=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[a1], C1=10)
  Re <- pamr.predict0(Model1,X, method = "mean", threshold = Model1$threshold[er0[2,a1]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[er0[2,a1]]
  IC1=Model1$IC[er0[2,a1]]
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[j], C1=10)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h1[a1], h2[j], C1=10, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[a2], C1=10)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  
  X.norm <- matrix(0, p, n)
  Xt.norm <- matrix(0, p, n)
  for(i in 1:p){
    obj.norm <- InvNorm(Xt[i, ], c = 0)
    Xt.norm[i, ] <- obj.norm$x.norm
    X.norm[i, ] <- obj.norm$transform(X[i, ])
  }
  X <- X.norm
  Xt <- Xt.norm
  mydata <- list(x = Xt, y = Yt)
  
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=10)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=10, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er1,er2,er3,C1,IC1,C2,IC2,C3,IC3)
}



RNSC.B1 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h1),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[j], C1=15)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="mean", h1[j], C1=15, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a1=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[a1], C1=15)
  Re <- pamr.predict0(Model1,X, method = "mean", threshold = Model1$threshold[er0[2,a1]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[er0[2,a1]]
  IC1=Model1$IC[er0[2,a1]]
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[j], C1=15)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h1[a1], h2[j], C1=15, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[a2], C1=15)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  
  X.norm <- matrix(0, p, n)
  Xt.norm <- matrix(0, p, n)
  for(i in 1:p){
    obj.norm <- InvNorm(Xt[i, ], c = 0)
    Xt.norm[i, ] <- obj.norm$x.norm
    X.norm[i, ] <- obj.norm$transform(X[i, ])
  }
  X <- X.norm
  Xt <- Xt.norm
  mydata <- list(x = Xt, y = Yt)
  
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=15)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=15, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er1,er2,er3,C1,IC1,C2,IC2,C3,IC3)
}

RNSC.B2 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h1),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[j], C1=15)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="mean", h1[j], C1=15, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a1=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[a1], C1=15)
  Re <- pamr.predict0(Model1,X, method = "mean", threshold = Model1$threshold[er0[2,a1]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[er0[2,a1]]
  IC1=Model1$IC[er0[2,a1]]
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[j], C1=15)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h1[a1], h2[j], C1=15, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[a2], C1=15)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  
  X.norm <- matrix(0, p, n)
  Xt.norm <- matrix(0, p, n)
  for(i in 1:p){
    obj.norm <- InvNorm(Xt[i, ], c = 0)
    Xt.norm[i, ] <- obj.norm$x.norm
    X.norm[i, ] <- obj.norm$transform(X[i, ])
  }
  X <- X.norm
  Xt <- Xt.norm
  mydata <- list(x = Xt, y = Yt)
  
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=15)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=15, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er1,er2,er3,C1,IC1,C2,IC2,C3,IC3)
}

RNSC.B3 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h1),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[j], C1=15)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="mean", h1[j], C1=15, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a1=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[a1], C1=15)
  Re <- pamr.predict0(Model1,X, method = "mean", threshold = Model1$threshold[er0[2,a1]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[er0[2,a1]]
  IC1=Model1$IC[er0[2,a1]]
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[j], C1=15)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h1[a1], h2[j], C1=15, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[a2], C1=15)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  
  X.norm <- matrix(0, p, n)
  Xt.norm <- matrix(0, p, n)
  for(i in 1:p){
    obj.norm <- InvNorm(Xt[i, ], c = 0)
    Xt.norm[i, ] <- obj.norm$x.norm
    X.norm[i, ] <- obj.norm$transform(X[i, ])
  }
  X <- X.norm
  Xt <- Xt.norm
  mydata <- list(x = Xt, y = Yt)
  
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=15)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=15, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er1,er2,er3,C1,IC1,C2,IC2,C3,IC3)
}

RNSC.B4 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h1),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[j], C1=15)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="mean", h1[j], C1=15, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a1=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="mean", h1[a1], C1=15)
  Re <- pamr.predict0(Model1,X, method = "mean", threshold = Model1$threshold[er0[2,a1]])
  er1=sum((as.numeric(Re)-Y)!=0)/n
  C1=Model1$C[er0[2,a1]]
  IC1=Model1$IC[er0[2,a1]]
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[j], C1=15)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h1[a1], h2[j], C1=15, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h1[a1], h2[a2], C1=15)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  
  X.norm <- matrix(0, p, n)
  Xt.norm <- matrix(0, p, n)
  for(i in 1:p){
    obj.norm <- InvNorm(Xt[i, ], c = 0)
    Xt.norm[i, ] <- obj.norm$x.norm
    X.norm[i, ] <- obj.norm$transform(X[i, ])
  }
  X <- X.norm
  Xt <- Xt.norm
  mydata <- list(x = Xt, y = Yt)
  
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=15)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=15, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er1,er2,er3,C1,IC1,C2,IC2,C3,IC3)
}

SOS.Logistic.A1 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  Model1<-dsda(x=Xt,y=Yt)
  CV1<-cv.dsda(x=Xt,y=Yt,lambda = Model1$lambda)
  Ind0=which(CV1$lambda.min==Model1$lambda)
  er1=predict.dsda(Model1,X)
  er1=sum((er1[,Ind0]-Y)!=0)/n
  C1=sum(Model1$beta[1:10,Ind0]!=0)
  IC1=sum(Model1$beta[-c(1:10),Ind0]!=0)
  Y=Y-1
  Yt=Yt-1
  Model1<-glmnet(Xt,Yt,family="binomial",  alpha = 1, standardize = TRUE)
  CV1=cv.glmnet(Xt,Yt,family="binomial",  alpha = 1, standardize = TRUE, lambda = Model1$lambda, nfold = 10)
  Ind0=which(CV1$lambda.min==Model1$lambda)
  res1=predict(Model1,X,type="response")
  er2=sum(round(res1[,Ind0])-Y!=0)/n
  C2=sum(Model1$beta[1:10,Ind0]!=0)
  IC2=sum(Model1$beta[-(1:10),Ind0]!=0)
  c(er1,er2,C1,IC1,C2,IC2)
}

SOS.Logistic.A2 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  Model1<-dsda(x=Xt,y=Yt)
  CV1<-cv.dsda(x=Xt,y=Yt,lambda = Model1$lambda)
  Ind0=which(CV1$lambda.min==Model1$lambda)
  er1=predict.dsda(Model1,X)
  er1=sum((er1[,Ind0]-Y)!=0)/n
  C1=sum(Model1$beta[1:10,Ind0]!=0)
  IC1=sum(Model1$beta[-c(1:10),Ind0]!=0)
  Y=Y-1
  Yt=Yt-1
  Model1<-glmnet(Xt,Yt,family="binomial",  alpha = 1, standardize = TRUE)
  CV1=cv.glmnet(Xt,Yt,family="binomial",  alpha = 1, standardize = TRUE, lambda = Model1$lambda, nfolds = 10)
  Ind0=which(CV1$lambda.min==Model1$lambda)
  res1=predict(Model1,X,type="response")
  er2=sum(round(res1[,Ind0])-Y!=0)/n
  C2=sum(Model1$beta[1:10,Ind0]!=0)
  IC2=sum(Model1$beta[-(1:10),Ind0]!=0)
  c(er1,er2,C1,IC1,C2,IC2)
}

SOS.Logistic.A3 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  Model1<-dsda(x=Xt,y=Yt)
  CV1<-cv.dsda(x=Xt,y=Yt,lambda = Model1$lambda)
  Ind0=which(CV1$lambda.min==Model1$lambda)
  er1=predict.dsda(Model1,X)
  er1=sum((er1[,Ind0]-Y)!=0)/n
  C1=sum(Model1$beta[1:10,Ind0]!=0)
  IC1=sum(Model1$beta[-c(1:10),Ind0]!=0)
  Y=Y-1
  Yt=Yt-1
  Model1<-glmnet(Xt,Yt,family="binomial",  alpha = 1, standardize = TRUE)
  CV1=cv.glmnet(Xt,Yt,family="binomial",  alpha = 1, standardize = TRUE, lambda = Model1$lambda, nfolds = 10)
  Ind0=which(CV1$lambda.min==Model1$lambda)
  res1=predict(Model1,X,type="response")
  er2=sum(round(res1[,Ind0])-Y!=0)/n
  C2=sum(Model1$beta[1:10,Ind0]!=0)
  IC2=sum(Model1$beta[-(1:10),Ind0]!=0)
  c(er1,er2,C1,IC1,C2,IC2)
}

SOS.Logistic.A4 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  Model1<-dsda(x=Xt,y=Yt)
  CV1<-cv.dsda(x=Xt,y=Yt,lambda = Model1$lambda)
  Ind0=which(CV1$lambda.min==Model1$lambda)
  er1=predict.dsda(Model1,X)
  er1=sum((er1[,Ind0]-Y)!=0)/n
  C1=sum(Model1$beta[1:10,Ind0]!=0)
  IC1=sum(Model1$beta[-c(1:10),Ind0]!=0)
  Y=Y-1
  Yt=Yt-1
  Model1<-glmnet(Xt,Yt,family="binomial",  alpha = 1, standardize = TRUE)
  CV1=cv.glmnet(Xt,Yt,family="binomial",  alpha = 1, standardize = TRUE, lambda = Model1$lambda, nfolds = 10)
  Ind0=which(CV1$lambda.min==Model1$lambda)
  res1=predict(Model1,X,type="response")
  er2=sum(round(res1[,Ind0])-Y!=0)/n
  C2=sum(Model1$beta[1:10,Ind0]!=0)
  IC2=sum(Model1$beta[-(1:10),Ind0]!=0)
  c(er1,er2,C1,IC1,C2,IC2)
}

SOS.Logistic.B1 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  Yt <- Yt - 1
  Model1<-glmnet(Xt,Yt,family="multinomial",  alpha = 1, standardize = TRUE)
  CV1=cv.glmnet(Xt,Yt,family="multinomial",  alpha = 1, standardize = TRUE, lambda = Model1$lambda, nfolds = 10)
  Ind0=which(CV1$lambda.min==Model1$lambda)
  res1=predict(Model1,X,type="response")
  res1=apply(res1[,,Ind0], 1, which.max)
  er2=sum(res1-Y!=0)/n
  beta1=Model1$beta$`0`+Model1$beta$`1`+Model1$beta$`2`+Model1$beta$`3`
  C2=sum(beta1[1:15,Ind0]!=0)
  IC2=sum(beta1[-(1:15),Ind0]!=0)
  Yt=as.factor(Yt)
  Yt=model.matrix(~Yt-1)
  Model1=sda(Xt,Yt ,stop = -15,trace = TRUE)
  res1=predict(Model1,X)
  er1=sum(as.numeric(res1$class)-Y!=0)/n
  C1=sum(Model1$varIndex<=15)
  IC1=sum(Model1$varIndex>15)
  c(er1,C1,IC1,er2,C2,IC2)
}

SOS.Logistic.B2 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  Yt <- Yt - 1
  Model1<-glmnet(Xt,Yt,family="multinomial",  alpha = 1, standardize = TRUE)
  CV1=cv.glmnet(Xt,Yt,family="multinomial",  alpha = 1, standardize = TRUE, lambda = Model1$lambda, nfolds = 10)
  Ind0=which(CV1$lambda.min==Model1$lambda)
  res1=predict(Model1,X,type="response")
  res1=apply(res1[,,Ind0], 1, which.max)
  er2=sum(res1-Y!=0)/n
  beta1=Model1$beta$`0`+Model1$beta$`1`+Model1$beta$`2`+Model1$beta$`3`
  C2=sum(beta1[1:15,Ind0]!=0)
  IC2=sum(beta1[-(1:15),Ind0]!=0)
  Yt=as.factor(Yt)
  Yt=model.matrix(~Yt-1)
  Model1=sda(Xt,Yt ,stop = -15,trace = TRUE)
  res1=predict(Model1,X)
  er1=sum(as.numeric(res1$class)-Y!=0)/n
  C1=sum(Model1$varIndex<=15)
  IC1=sum(Model1$varIndex>15)
  c(er1,C1,IC1,er2,C2,IC2)
}

SOS.Logistic.B3 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  Yt <- Yt - 1
  Model1<-glmnet(Xt,Yt,family="multinomial",  alpha = 1, standardize = TRUE)
  CV1=cv.glmnet(Xt,Yt,family="multinomial",  alpha = 1, standardize = TRUE, lambda = Model1$lambda, nfolds = 10)
  Ind0=which(CV1$lambda.min==Model1$lambda)
  res1=predict(Model1,X,type="response")
  res1=apply(res1[,,Ind0], 1, which.max)
  er2=sum(res1-Y!=0)/n
  beta1=Model1$beta$`0`+Model1$beta$`1`+Model1$beta$`2`+Model1$beta$`3`
  C2=sum(beta1[1:15,Ind0]!=0)
  IC2=sum(beta1[-(1:15),Ind0]!=0)
  Yt=as.factor(Yt)
  Yt=model.matrix(~Yt-1)
  Model1=sda(Xt,Yt ,stop = -15,trace = TRUE)
  res1=predict(Model1,X)
  er1=sum(as.numeric(res1$class)-Y!=0)/n
  C1=sum(Model1$varIndex<=15)
  IC1=sum(Model1$varIndex>15)
  c(er1,C1,IC1,er2,C2,IC2)
}

SOS.Logistic.B4 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  Yt <- Yt - 1
  Model1<-glmnet(Xt,Yt,family="multinomial",  alpha = 1, standardize = TRUE)
  CV1=cv.glmnet(Xt,Yt,family="multinomial",  alpha = 1, standardize = TRUE, lambda = Model1$lambda, nfolds = 10)
  Ind0=which(CV1$lambda.min==Model1$lambda)
  res1=predict(Model1,X,type="response")
  res1=apply(res1[,,Ind0], 1, which.max)
  er2=sum(res1-Y!=0)/n
  beta1=Model1$beta$`0`+Model1$beta$`1`+Model1$beta$`2`+Model1$beta$`3`
  C2=sum(beta1[1:15,Ind0]!=0)
  IC2=sum(beta1[-(1:15),Ind0]!=0)
  Yt=as.factor(Yt)
  Yt=model.matrix(~Yt-1)
  Model1=sda(Xt,Yt ,stop = -15,trace = TRUE)
  res1=predict(Model1,X)
  er1=sum(as.numeric(res1$class)-Y!=0)/n
  C1=sum(Model1$varIndex<=15)
  IC1=sum(Model1$varIndex>15)
  c(er1,C1,IC1,er2,C2,IC2)
}

SVM.A1 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  Yt <- (-1)^Yt
  lambda1.scad <- c (seq(0.01 ,0.05, .01), seq(0.1,0.5, 0.2), 1 )
  Model1=svmfs(Xt,Yt,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
               lambda1.set=lambda1.scad,
               parms.coding = "none", show="none",
               maxIter = 10, inner.val.method = "cv", cross.inner= 10,
               seed=123, verbose=FALSE)
  er1=predict(Model1,X)
  er1=sum((as.numeric(er1$pred.class)-Y)!=0)/n
  C1=sum(Model1$model$xind<=10)
  IC1=sum(Model1$model$xin>10)
  c(er1,C1,IC1)
}

SVM.A2 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  Yt <- (-1)^Yt
  lambda1.scad <- c (seq(0.01 ,0.05, .01), seq(0.1,0.5, 0.2), 1 )
  Model1=svmfs(Xt,Yt,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
               lambda1.set=lambda1.scad,
               parms.coding = "none", show="none",
               maxIter = 10, inner.val.method = "cv", cross.inner= 10,
               seed=123, verbose=FALSE)
  er1=predict(Model1,X)
  er1=sum((as.numeric(er1$pred.class)-Y)!=0)/n
  C1=sum(Model1$model$xind<=10)
  IC1=sum(Model1$model$xin>10)
  c(er1,C1,IC1)
}

SVM.A3 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  Yt <- (-1)^Yt
  lambda1.scad <- c (seq(0.01 ,0.05, .01), seq(0.1,0.5, 0.2), 1 )
  Model1=svmfs(Xt,Yt,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
               lambda1.set=lambda1.scad,
               parms.coding = "none", show="none",
               maxIter = 10, inner.val.method = "cv", cross.inner= 10,
               seed=123, verbose=FALSE)
  er1=predict(Model1,X)
  er1=sum((as.numeric(er1$pred.class)-Y)!=0)/n
  C1=sum(Model1$model$xind<=10)
  IC1=sum(Model1$model$xin>10)
  c(er1,C1,IC1)
}

SVM.A4 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  Yt <- (-1)^Yt
  lambda1.scad <- c (seq(0.01 ,0.05, .01), seq(0.1,0.5, 0.2), 1 )
  Model1=svmfs(Xt,Yt,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
               lambda1.set=lambda1.scad,
               parms.coding = "none", show="none",
               maxIter = 10, inner.val.method = "cv", cross.inner= 10,
               seed=123, verbose=FALSE)
  er1=predict(Model1,X)
  er1=sum((as.numeric(er1$pred.class)-Y)!=0)/n
  C1=sum(Model1$model$xind<=10)
  IC1=sum(Model1$model$xin>10)
  c(er1,C1,IC1)
}



SVM.B1 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  lambda1.scad <- c (seq(0.01 ,0.05, .01), seq(0.1,0.5, 0.2), 1 )
  ind1=which(Yt==1)
  ind2=which(Yt==2)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==1]=-1
  Yt0[Yt0==2]=1
  Model12=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==1)
  ind2=which(Yt==3)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==1]=-1
  Yt0[Yt0==3]=1
  Model13=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==1)
  ind2=which(Yt==4)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==1]=-1
  Yt0[Yt0==4]=1
  Model14=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==2)
  ind2=which(Yt==3)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==2]=-1
  Yt0[Yt0==3]=1
  Model23=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==2)
  ind2=which(Yt==4)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==2]=-1
  Yt0[Yt0==4]=1
  Model24=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==3)
  ind2=which(Yt==4)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==3]=-1
  Yt0[Yt0==4]=1
  Model34=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  er12=predict(Model12,X)
  er12=as.numeric(er12$pred.class)
  er12[er12==1]=1
  er12[er12==2]=2
  er13=predict(Model13,X)
  er13=as.numeric(er13$pred.class)
  er13[er13==1]=1
  er13[er13==2]=3
  er14=predict(Model14,X)
  er14=as.numeric(er14$pred.class)
  er14[er14==1]=1
  er14[er14==2]=4
  er23=predict(Model23,X)
  er23=as.numeric(er23$pred.class)
  er23[er23==2]=3
  er23[er23==1]=2
  er24=predict(Model24,X)
  er24=as.numeric(er24$pred.class)
  er24[er24==2]=4
  er24[er24==1]=2
  er34=predict(Model34,X)
  er34=as.numeric(er34$pred.class)
  er34[er34==1]=3
  er34[er34==2]=4
  er1=sapply(1:n,function(j){
    a0=as.factor(c(er12[j],er13[j],er14[j],er23[j],er24[j],er34[j],1,2,3,4))
    a1=which.max(summary(a0))
    a1=as.numeric(a1)
    a1
  })
  er1=sum(er1-Y!=0)/n
  set1=Reduce(union,list(Model12$model$xind,Model13$model$xind,Model14$model$xind,Model23$model$xind,Model24$model$xind,Model34$model$xind))
  C1=sum(set1<=15)
  IC1=sum(set1>15)
  c(er1,C1,IC1)
}


SVM.B2 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  lambda1.scad <- c (seq(0.01 ,0.05, .01), seq(0.1,0.5, 0.2), 1 )
  ind1=which(Yt==1)
  ind2=which(Yt==2)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==1]=-1
  Yt0[Yt0==2]=1
  Model12=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==1)
  ind2=which(Yt==3)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==1]=-1
  Yt0[Yt0==3]=1
  Model13=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==1)
  ind2=which(Yt==4)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==1]=-1
  Yt0[Yt0==4]=1
  Model14=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==2)
  ind2=which(Yt==3)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==2]=-1
  Yt0[Yt0==3]=1
  Model23=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==2)
  ind2=which(Yt==4)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==2]=-1
  Yt0[Yt0==4]=1
  Model24=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==3)
  ind2=which(Yt==4)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==3]=-1
  Yt0[Yt0==4]=1
  Model34=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  er12=predict(Model12,X)
  er12=as.numeric(er12$pred.class)
  er12[er12==1]=1
  er12[er12==2]=2
  er13=predict(Model13,X)
  er13=as.numeric(er13$pred.class)
  er13[er13==1]=1
  er13[er13==2]=3
  er14=predict(Model14,X)
  er14=as.numeric(er14$pred.class)
  er14[er14==1]=1
  er14[er14==2]=4
  er23=predict(Model23,X)
  er23=as.numeric(er23$pred.class)
  er23[er23==2]=3
  er23[er23==1]=2
  er24=predict(Model24,X)
  er24=as.numeric(er24$pred.class)
  er24[er24==2]=4
  er24[er24==1]=2
  er34=predict(Model34,X)
  er34=as.numeric(er34$pred.class)
  er34[er34==1]=3
  er34[er34==2]=4
  er1=sapply(1:n,function(j){
    a0=as.factor(c(er12[j],er13[j],er14[j],er23[j],er24[j],er34[j],1,2,3,4))
    a1=which.max(summary(a0))
    a1=as.numeric(a1)
    a1
  })
  er1=sum(er1-Y!=0)/n
  set1=Reduce(union,list(Model12$model$xind,Model13$model$xind,Model14$model$xind,Model23$model$xind,Model24$model$xind,Model34$model$xind))
  C1=sum(set1<=15)
  IC1=sum(set1>15)
  c(er1,C1,IC1)
}



SVM.B3 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  lambda1.scad <- c (seq(0.01 ,0.05, .01), seq(0.1,0.5, 0.2), 1 )
  ind1=which(Yt==1)
  ind2=which(Yt==2)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==1]=-1
  Yt0[Yt0==2]=1
  Model12=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==1)
  ind2=which(Yt==3)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==1]=-1
  Yt0[Yt0==3]=1
  Model13=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==1)
  ind2=which(Yt==4)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==1]=-1
  Yt0[Yt0==4]=1
  Model14=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==2)
  ind2=which(Yt==3)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==2]=-1
  Yt0[Yt0==3]=1
  Model23=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==2)
  ind2=which(Yt==4)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==2]=-1
  Yt0[Yt0==4]=1
  Model24=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==3)
  ind2=which(Yt==4)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==3]=-1
  Yt0[Yt0==4]=1
  Model34=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  er12=predict(Model12,X)
  er12=as.numeric(er12$pred.class)
  er12[er12==1]=1
  er12[er12==2]=2
  er13=predict(Model13,X)
  er13=as.numeric(er13$pred.class)
  er13[er13==1]=1
  er13[er13==2]=3
  er14=predict(Model14,X)
  er14=as.numeric(er14$pred.class)
  er14[er14==1]=1
  er14[er14==2]=4
  er23=predict(Model23,X)
  er23=as.numeric(er23$pred.class)
  er23[er23==2]=3
  er23[er23==1]=2
  er24=predict(Model24,X)
  er24=as.numeric(er24$pred.class)
  er24[er24==2]=4
  er24[er24==1]=2
  er34=predict(Model34,X)
  er34=as.numeric(er34$pred.class)
  er34[er34==1]=3
  er34[er34==2]=4
  er1=sapply(1:n,function(j){
    a0=as.factor(c(er12[j],er13[j],er14[j],er23[j],er24[j],er34[j],1,2,3,4))
    a1=which.max(summary(a0))
    a1=as.numeric(a1)
    a1
  })
  er1=sum(er1-Y!=0)/n
  set1=Reduce(union,list(Model12$model$xind,Model13$model$xind,Model14$model$xind,Model23$model$xind,Model24$model$xind,Model34$model$xind))
  C1=sum(set1<=15)
  IC1=sum(set1>15)
  c(er1,C1,IC1)
}



SVM.B4 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  lambda1.scad <- c (seq(0.01 ,0.05, .01), seq(0.1,0.5, 0.2), 1 )
  ind1=which(Yt==1)
  ind2=which(Yt==2)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==1]=-1
  Yt0[Yt0==2]=1
  Model12=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==1)
  ind2=which(Yt==3)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==1]=-1
  Yt0[Yt0==3]=1
  Model13=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==1)
  ind2=which(Yt==4)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==1]=-1
  Yt0[Yt0==4]=1
  Model14=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==2)
  ind2=which(Yt==3)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==2]=-1
  Yt0[Yt0==3]=1
  Model23=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==2)
  ind2=which(Yt==4)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==2]=-1
  Yt0[Yt0==4]=1
  Model24=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  ind1=which(Yt==3)
  ind2=which(Yt==4)
  Xt0=Xt[union(ind1,ind2),]
  Yt0=Yt[union(ind1,ind2)]
  Yt0[Yt0==3]=-1
  Yt0[Yt0==4]=1
  Model34=svmfs(Xt0,Yt0,fs.method = "scad",cross.outer= 0, grid.search = "discrete",
                lambda1.set=lambda1.scad,
                parms.coding = "none", show="none",
                maxIter = 10, inner.val.method = "cv", cross.inner= 10,
                seed=123, verbose=FALSE)
  er12=predict(Model12,X)
  er12=as.numeric(er12$pred.class)
  er12[er12==1]=1
  er12[er12==2]=2
  er13=predict(Model13,X)
  er13=as.numeric(er13$pred.class)
  er13[er13==1]=1
  er13[er13==2]=3
  er14=predict(Model14,X)
  er14=as.numeric(er14$pred.class)
  er14[er14==1]=1
  er14[er14==2]=4
  er23=predict(Model23,X)
  er23=as.numeric(er23$pred.class)
  er23[er23==2]=3
  er23[er23==1]=2
  er24=predict(Model24,X)
  er24=as.numeric(er24$pred.class)
  er24[er24==2]=4
  er24[er24==1]=2
  er34=predict(Model34,X)
  er34=as.numeric(er34$pred.class)
  er34[er34==1]=3
  er34[er34==2]=4
  er1=sapply(1:n,function(j){
    a0=as.factor(c(er12[j],er13[j],er14[j],er23[j],er24[j],er34[j],1,2,3,4))
    a1=which.max(summary(a0))
    a1=as.numeric(a1)
    a1
  })
  er1=sum(er1-Y!=0)/n
  set1=Reduce(union,list(Model12$model$xind,Model13$model$xind,Model14$model$xind,Model23$model$xind,Model24$model$xind,Model34$model$xind))
  C1=sum(set1<=15)
  IC1=sum(set1>15)
  c(er1,C1,IC1)
}


TF.RNSC.A1 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[j], C1=10)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h2[j], C1=10, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[a2], C1=10)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=10)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=10, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er2,er3,C2,IC2,C3,IC3)
}


TF.RNSC.A2 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[j], C1=10)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h2[j], C1=10, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[a2], C1=10)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=10)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=10, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er2,er3,C2,IC2,C3,IC3)
}




TF.RNSC.A3 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[j], C1=10)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h2[j], C1=10, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[a2], C1=10)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=10)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=10, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er2,er3,C2,IC2,C3,IC3)
}




TF.RNSC.A4 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[j], C1=10)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h2[j], C1=10, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[a2], C1=10)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=10)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=10, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er2,er3,C2,IC2,C3,IC3)
}



TF.RNSC.B1 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[j], C1=15)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h2[j], C1=15, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[a2], C1=15)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=15)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=15, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er2,er3,C2,IC2,C3,IC3)
}




TF.RNSC.B2 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[j], C1=15)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h2[j], C1=15, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[a2], C1=15)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=15)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=15, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er2,er3,C2,IC2,C3,IC3)
}


TF.RNSC.B3 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[j], C1=15)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h2[j], C1=15, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[a2], C1=15)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=15)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=15, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er2,er3,C2,IC2,C3,IC3)
}



TF.RNSC.B4 <- function(ii){
  Xt=b1[[ii]]
  Yt=b2[[ii]]
  X=a1[[ii]]
  Y=a2[[ii]]
  X  <- t(X) 
  Xt <- t(Xt)
  mydata=list(x=Xt,y=Yt)
  er0=sapply(1:length(h2),function(j){
    Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[j], C1=15)
    CV1 <- pamr.cv1(Model1,mydata, method = "huber", hodmet="huber", h2[j], C1=15, nfold = 10)
    er <- min(CV1$error)
    C0 <- which(CV1$error==min(CV1$error))
    C0 <- C0[length(C0)]
    c(er,C0)
  })
  a2=which.min(er0[1,])
  Model1 <- pamr.huber(mydata,method = "huber", hodmet="huber", h2[a2], C1=15)
  Re <- pamr.predict0(Model1,X, method = "huber", h2[a2], threshold = Model1$threshold[er0[2,a2]])
  er2=sum((as.numeric(Re)-Y)!=0)/n
  C2=Model1$C[er0[2,a2]]
  IC2=Model1$IC[er0[2,a2]]
  Model1 <- pamr.huber(mydata,method = "mean", hodmet="mean", C1=15)
  CV1 <- pamr.cv1(Model1, mydata, method = "mean", hodmet="mean", C1=15, nfold = 10)
  a3=which(CV1$error==min(CV1$error))
  Re=pamr.predict0(Model1,X, method = "mean",threshold = CV1$threshold[a3[length(a3)]])
  er3=sum((as.numeric(Re)-Y)!=0)/n
  C3=Model1$C[a3[length(a3)]]
  IC3=Model1$IC[a3[length(a3)]]
  c(er2,er3,C2,IC2,C3,IC3)
}


