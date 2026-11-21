# This file replicated the Table 1 in "The robust nearest shrunken centroids classifier for 
# high-dimensional heavy-tailed data. this code is just the reorganization of the cdoe form the original author.

library(MASS)
library(parallel)
library(LaplacesDemon)
library(robustHD)

RNGkind("L'Ecuyer-CMRG")

source("pamrhub.R")
source("nsc1.R")
source("pamult.R")
source("huberM.R")
source("pampred.R")
source("pamr_cv1.R")
source("simulation.functions.R")


R <- 10

cl <- makeCluster(ceiling(detectCores()*.66))
clusterCall(cl, setwd, getwd())     
# Load packages and source files on every worker (once)
clusterEvalQ(cl, {
  library(MASS); library(LaplacesDemon); library(robustHD)
  library(TULIP); library(glmnet); library(sparseLDA)
  library(e1071); library(penalizedSVM)
  source("pamrhub.R"); source("nsc1.R"); source("pamult.R")
  source("huberM.R"); source("pampred.R"); source("pamr_cv1.R")
})

# Send all method functions to the workers (once)
clusterExport(cl, c(ls(pattern = "^(Med|RNSC|SOS\\.Logistic|SVM|TF\\.RNSC)\\.[AB][1-4]$")))

vars <- c("n", "p", "K", "MuK", "h1", "h2", "a1", "a2", "b1", "b2")
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===================================A1============================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
p <- 2000
K <- 2
sigma1 <- diag(p)
mu1 <- numeric(p)
betaJK <- matrix(0,p,1)
betaJK[1:10] <- 0.5*c(-1.9,-1.8,-1.7,-1.6,-1.5,2.5,2.6,2.7,2.8,2.9)
MuK <- sigma1%*%betaJK
MuK <- cbind(numeric(p),MuK)
n <- 100*K

set.seed(123)


a1 <- vector(mode = "list", length = R)
a2 <- vector(mode = "list", length = R)
b1 <- vector(mode = "list", length = R)
b2 <- vector(mode = "list", length = R)
for (ii in 1:R) {
  X <- matrix(0,n,p)
  Y <- numeric(n)
  Xt <- matrix(0,n,p)
  Yt <- numeric(n)
  for (k in 1:K) {
    X[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Y[((n/K)*(k-1)+1):((n/K)*k)] <- k
    Xt[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Yt[((n/K)*(k-1)+1):((n/K)*k)] <- k
  }
  A <- matrix(rnorm(n*p),n,p)
  X <- X+A
  At <- matrix(rnorm(n*p),n,p)
  Xt <- Xt+At
  a1[[ii]] <- X
  a2[[ii]] <- Y
  b1[[ii]] <- Xt
  b2[[ii]] <- Yt
}


h1 <- (1:60)*0.1;  h2 <- (20:80)*0.1
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.A1    <- parLapply(cl, 1:R, Med.A1)
clusterSetRNGStream(cl, 123); Res.RNSC.A1   <- parLapply(cl, 1:R, RNSC.A1)
clusterSetRNGStream(cl, 123); Res.TF.RNSC.A1 <- parLapply(cl, 1:R, TF.RNSC.A1)
clusterSetRNGStream(cl, 123); Res.SOS.A1    <- parLapply(cl, 1:R, SOS.Logistic.A1)
clusterSetRNGStream(cl, 123); Res.SVM.A1    <- parLapply(cl, 1:R, SVM.A1)

# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# =====================================A2==========================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>

p <- 2000
K <- 2
sigma1 <- diag(p)
mu1 <- numeric(p)
betaJK <- matrix(0,p,1)
betaJK[1:10] <- 0.5*c(-1.9,-1.8,-1.7,-1.6,-1.5,2.5,2.6,2.7,2.8,2.9)
MuK <- sigma1%*%betaJK
MuK <- cbind(numeric(p),MuK)
n <- 100*K

set.seed(123)


a1 <- vector(mode = "list", length = R)
a2 <- vector(mode = "list", length = R)
b1 <- vector(mode = "list", length = R)
b2 <- vector(mode = "list", length = R)
for (ii in 1:R) {
  X <- matrix(0,n,p)
  Y <- numeric(n)
  Xt <- matrix(0,n,p)
  Yt <- numeric(n)
  for (k in 1:K) {
    X[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Y[((n/K)*(k-1)+1):((n/K)*k)] <- k
    Xt[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Yt[((n/K)*(k-1)+1):((n/K)*k)] <- k
  }
  A <- matrix(rt(n*p,df=3),n,p)
  X <- X+A
  At <- matrix(rt(n*p,df=3),n,p)
  Xt <- Xt+At
  a1[[ii]] <- X
  a2[[ii]] <- Y
  b1[[ii]] <- Xt
  b2[[ii]] <- Yt
}


h1 <- (1:40)*0.05; h2 <- (1:40)*0.05
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.A2    <- parLapply(cl, 1:R, Med.A2)
clusterSetRNGStream(cl, 123); Res.RNSC.A2   <- parLapply(cl, 1:R, RNSC.A2)
clusterSetRNGStream(cl, 123); Res.TF.RNSC.A2 <- parLapply(cl, 1:R, TF.RNSC.A2)
clusterSetRNGStream(cl, 123); Res.SOS.A2    <- parLapply(cl, 1:R, SOS.Logistic.A2)
clusterSetRNGStream(cl, 123); Res.SVM.A2    <- parLapply(cl, 1:R, SVM.A2)
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# =====================================A3==========================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>


p <- 2000
K <- 2
sigma1 <- diag(p)
mu1 <- numeric(p)
betaJK <- matrix(0,p,1)
betaJK[1:10] <- 0.5*c(-1.9,-1.8,-1.7,-1.6,-1.5,2.5,2.6,2.7,2.8,2.9)
MuK <- sigma1%*%betaJK
MuK <- cbind(numeric(p),MuK)
n <- 100*K

set.seed(123)


a1 <- vector(mode = "list", length = R)
a2 <- vector(mode = "list", length = R)
b1 <- vector(mode = "list", length = R)
b2 <- vector(mode = "list", length = R)
for (ii in 1:R) {
  X <- matrix(0,n,p)
  Y <- numeric(n)
  Xt <- matrix(0,n,p)
  Yt <- numeric(n)
  for (k in 1:K) {
    X[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Y[((n/K)*(k-1)+1):((n/K)*k)] <- k
    Xt[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Yt[((n/K)*(k-1)+1):((n/K)*k)] <- k
  }
  A <- matrix(rnormm(n*p,c(0.99,0.01),c(0,10),c(1,1)),n,p)
  X <- X+A
  At <- matrix(rnormm(n*p,c(0.99,0.01),c(0,10),c(1,1)),n,p)
  Xt <- Xt+At
  a1[[ii]] <- X
  a2[[ii]] <- Y
  b1[[ii]] <- Xt
  b2[[ii]] <- Yt
}
h1 <- (1:40)*0.05; h2 <- (1:40)*0.05
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.A3    <- parLapply(cl, 1:R, Med.A3)
clusterSetRNGStream(cl, 123); Res.RNSC.A3   <- parLapply(cl, 1:R, RNSC.A3)
clusterSetRNGStream(cl, 123); Res.TF.RNSC.A3 <- parLapply(cl, 1:R, TF.RNSC.A3)
clusterSetRNGStream(cl, 123); Res.SOS.A3    <- parLapply(cl, 1:R, SOS.Logistic.A3)
clusterSetRNGStream(cl, 123); Res.SVM.A3    <- parLapply(cl, 1:R, SVM.A3)
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ========================================A4=======================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>



p <- 2000
K <- 2
sigma1 <- diag(p)
mu1 <- numeric(p)
betaJK <- matrix(0,p,1)
betaJK[1:10] <- 0.5*c(-1.9,-1.8,-1.7,-1.6,-1.5,2.5,2.6,2.7,2.8,2.9)
MuK <- sigma1%*%betaJK
MuK <- cbind(numeric(p),MuK)
n <- 100*K

set.seed(123)


a1 <- vector(mode = "list", length = R)
a2 <- vector(mode = "list", length = R)
b1 <- vector(mode = "list", length = R)
b2 <- vector(mode = "list", length = R)
for (ii in 1:R) {
  X <- matrix(0,n,p)
  Y <- numeric(n)
  Xt <- matrix(0,n,p)
  Yt <- numeric(n)
  for (k in 1:K) {
    X[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Y[((n/K)*(k-1)+1):((n/K)*k)] <- k
    Xt[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Yt[((n/K)*(k-1)+1):((n/K)*k)] <- k
  }
  A <- matrix(rt(n*p,df=4),n,p)
  B <- matrix((-9)*rbinom(n*p,1,0.01),n,p)
  X <- X+A+B
  At <- matrix(rt(n*p,df=4),n,p)
  Bt <- matrix((-9)*rbinom(n*p,1,0.01),n,p)
  Xt <- Xt+At+Bt
  a1[[ii]] <- X
  a2[[ii]] <- Y
  b1[[ii]] <- Xt
  b2[[ii]] <- Yt
}

h1 <- (1:40)*0.05; h2 <- (1:40)*0.05
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.A4    <- parLapply(cl, 1:R, Med.A4)
clusterSetRNGStream(cl, 123); Res.RNSC.A4   <- parLapply(cl, 1:R, RNSC.A4)
clusterSetRNGStream(cl, 123); Res.TF.RNSC.A4 <- parLapply(cl, 1:R, TF.RNSC.A4)
clusterSetRNGStream(cl, 123); Res.SOS.A4    <- parLapply(cl, 1:R, SOS.Logistic.A4)
clusterSetRNGStream(cl, 123); Res.SVM.A4    <- parLapply(cl, 1:R, SVM.A4)

# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ========================================B1=======================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>


p <- 2000
K <- 4
sigma1 <- diag(p)
mu1 <- numeric(p)
betaJK <- matrix(0,p,3)
betaJK[1:5,1] <- c(1.9,1.3,-1.6,1.4,-0.7)
betaJK[6:10,2] <- c(-2,1.4,-1.9,-1.5,0.8)
betaJK[11:15,3] <- c(-1.8,-2,-1.7,-2,-0.7)
MuK <- sigma1%*%betaJK
MuK <- cbind(numeric(p),MuK)
n <- 100*K

set.seed(123)


a1 <- vector(mode = "list", length = R)
a2 <- vector(mode = "list", length = R)
b1 <- vector(mode = "list", length = R)
b2 <- vector(mode = "list", length = R)
for (ii in 1:R) {
  X <- matrix(0,n,p)
  Y <- numeric(n)
  Xt <- matrix(0,n,p)
  Yt <- numeric(n)
  for (k in 1:K) {
    X[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Y[((n/K)*(k-1)+1):((n/K)*k)] <- k
    Xt[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Yt[((n/K)*(k-1)+1):((n/K)*k)] <- k
  }
  A <- matrix(rnorm(n*p),n,p)
  X <- X+A
  At <- matrix(rnorm(n*p),n,p)
  Xt <- Xt+At
  a1[[ii]] <- X
  a2[[ii]] <- Y
  b1[[ii]] <- Xt
  b2[[ii]] <- Yt
}

h1 <- (1:60)*0.1;  h2 <- (20:80)*0.1
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.B1    <- parLapply(cl, 1:R, Med.B1)
clusterSetRNGStream(cl, 123); Res.RNSC.B1   <- parLapply(cl, 1:R, RNSC.B1)
clusterSetRNGStream(cl, 123); Res.TF.RNSC.B1 <- parLapply(cl, 1:R, TF.RNSC.B1)
clusterSetRNGStream(cl, 123); Res.SOS.B1    <- parLapply(cl, 1:R, SOS.Logistic.B1)
clusterSetRNGStream(cl, 123); Res.SVM.B1    <- parLapply(cl, 1:R, SVM.B1)

# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ========================================B2=======================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>


p <- 2000
K <- 4
sigma1 <- diag(p)
mu1 <- numeric(p)
betaJK <- matrix(0,p,3)
betaJK[1:5,1] <- c(1.9,1.3,-1.6,1.4,-0.7)
betaJK[6:10,2] <- c(-2,1.4,-1.9,-1.5,0.8)
betaJK[11:15,3] <- c(-1.8,-2,-1.7,-2,-0.7)
MuK <- sigma1%*%betaJK
MuK <- cbind(numeric(p),MuK)
n <- 100*K

set.seed(123)


a1 <- vector(mode = "list", length = R)
a2 <- vector(mode = "list", length = R)
b1 <- vector(mode = "list", length = R)
b2 <- vector(mode = "list", length = R)
for (ii in 1:R) {
  X <- matrix(0,n,p)
  Y <- numeric(n)
  Xt <- matrix(0,n,p)
  Yt <- numeric(n)
  for (k in 1:K) {
    X[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Y[((n/K)*(k-1)+1):((n/K)*k)] <- k
    Xt[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Yt[((n/K)*(k-1)+1):((n/K)*k)] <- k
  }
  A <- matrix(rt(n*p,df=3),n,p)
  X <- X+A
  At <- matrix(rt(n*p,df=3),n,p)
  Xt <- Xt+At
  a1[[ii]] <- X
  a2[[ii]] <- Y
  b1[[ii]] <- Xt
  b2[[ii]] <- Yt
}

h1 <- (1:40)*0.05; h2 <- (1:40)*0.05
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.B2    <- parLapply(cl, 1:R, Med.B2)
clusterSetRNGStream(cl, 123); Res.RNSC.B2   <- parLapply(cl, 1:R, RNSC.B2)
clusterSetRNGStream(cl, 123); Res.TF.RNSC.B2 <- parLapply(cl, 1:R, TF.RNSC.B2)
clusterSetRNGStream(cl, 123); Res.SOS.B2    <- parLapply(cl, 1:R, SOS.Logistic.B2)
clusterSetRNGStream(cl, 123); Res.SVM.B2    <- parLapply(cl, 1:R, SVM.B2)
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ========================================B3=======================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>

p <- 2000
K <- 4
sigma1 <- diag(p)
mu1 <- numeric(p)
betaJK <- matrix(0,p,3)
betaJK[1:5,1] <- c(1.9,1.3,-1.6,1.4,-0.7)
betaJK[6:10,2] <- c(-2,1.4,-1.9,-1.5,0.8)
betaJK[11:15,3] <- c(-1.8,-2,-1.7,-2,-0.7)
MuK <- sigma1%*%betaJK
MuK <- cbind(numeric(p),MuK)
n <- 100*K

set.seed(123)


a1 <- vector(mode = "list", length = R)
a2 <- vector(mode = "list", length = R)
b1 <- vector(mode = "list", length = R)
b2 <- vector(mode = "list", length = R)
for (ii in 1:R) {
  X <- matrix(0,n,p)
  Y <- numeric(n)
  Xt <- matrix(0,n,p)
  Yt <- numeric(n)
  for (k in 1:K) {
    X[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Y[((n/K)*(k-1)+1):((n/K)*k)] <- k
    Xt[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Yt[((n/K)*(k-1)+1):((n/K)*k)] <- k
  }
  A <- matrix(rnormm(n*p,c(0.99,0.01),c(0,10),c(1,1)),n,p)
  X <- X+A
  At <- matrix(rnormm(n*p,c(0.99,0.01),c(0,10),c(1,1)),n,p)
  Xt <- Xt+At
  a1[[ii]] <- X
  a2[[ii]] <- Y
  b1[[ii]] <- Xt
  b2[[ii]] <- Yt
}

h1 <- (1:40)*0.05; h2 <- (1:40)*0.05
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.B3    <- parLapply(cl, 1:R, Med.B3)
clusterSetRNGStream(cl, 123); Res.RNSC.B3   <- parLapply(cl, 1:R, RNSC.B3)
clusterSetRNGStream(cl, 123); Res.TF.RNSC.B3 <- parLapply(cl, 1:R, TF.RNSC.B3)
clusterSetRNGStream(cl, 123); Res.SOS.B3    <- parLapply(cl, 1:R, SOS.Logistic.B3)
clusterSetRNGStream(cl, 123); Res.SVM.B3    <- parLapply(cl, 1:R, SVM.B3)
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ========================================B4=======================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>


p <- 2000
K <- 4
sigma1 <- diag(p)
mu1 <- numeric(p)
betaJK <- matrix(0,p,3)
betaJK[1:5,1] <- c(1.9,1.3,-1.6,1.4,-0.7)
betaJK[6:10,2] <- c(-2,1.4,-1.9,-1.5,0.8)
betaJK[11:15,3] <- c(-1.8,-2,-1.7,-2,-0.7)
MuK <- sigma1%*%betaJK
MuK <- cbind(numeric(p),MuK)
n <- 100*K

set.seed(123)


a1 <- vector(mode = "list", length = R)
a2 <- vector(mode = "list", length = R)
b1 <- vector(mode = "list", length = R)
b2 <- vector(mode = "list", length = R)
for (ii in 1:R) {
  X <- matrix(0,n,p)
  Y <- numeric(n)
  Xt <- matrix(0,n,p)
  Yt <- numeric(n)
  for (k in 1:K) {
    X[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Y[((n/K)*(k-1)+1):((n/K)*k)] <- k
    Xt[((n/K)*(k-1)+1):((n/K)*k),1:p] <- t(matrix(rep(MuK[,k],(n/K)),p,n/K))
    Yt[((n/K)*(k-1)+1):((n/K)*k)] <- k
  }
  A <- matrix(rt(n*p,df=4),n,p)
  B <- matrix((-9)*rbinom(n*p,1,0.01),n,p)
  X <- X+A+B
  At <- matrix(rt(n*p,df=4),n,p)
  Bt <- matrix((-9)*rbinom(n*p,1,0.01),n,p)
  Xt <- Xt+At+Bt
  a1[[ii]] <- X
  a2[[ii]] <- Y
  b1[[ii]] <- Xt
  b2[[ii]] <- Yt
}

h1 <- (1:40)*0.05; h2 <- (1:40)*0.05
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.B4    <- parLapply(cl, 1:R, Med.B4)
clusterSetRNGStream(cl, 123); Res.RNSC.B4   <- parLapply(cl, 1:R, RNSC.B4)
clusterSetRNGStream(cl, 123); Res.TF.RNSC.B4 <- parLapply(cl, 1:R, TF.RNSC.B4)
clusterSetRNGStream(cl, 123); Res.SOS.B4    <- parLapply(cl, 1:R, SOS.Logistic.B4)
clusterSetRNGStream(cl, 123); Res.SVM.B4    <- parLapply(cl, 1:R, SVM.B4)

stopCluster(cl)


# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>



save(Res.Med.A1, Res.RNSC.A1, Res.TF.RNSC.A1, Res.SOS.A1, Res.SVM.A1, file = "Res_A1.RData")
save(Res.Med.A2, Res.RNSC.A2, Res.TF.RNSC.A2, Res.SOS.A2, Res.SVM.A2, file = "Res_A2.RData")
save(Res.Med.A3, Res.RNSC.A3, Res.TF.RNSC.A3, Res.SOS.A3, Res.SVM.A3, file = "Res_A3.RData")
save(Res.Med.A4, Res.RNSC.A4, Res.TF.RNSC.A4, Res.SOS.A4, Res.SVM.A4, file = "Res_A4.RData")
save(Res.Med.B1, Res.RNSC.B1, Res.TF.RNSC.B1, Res.SOS.B1, Res.SVM.B1, file = "Res_B1.RData")
save(Res.Med.B2, Res.RNSC.B2, Res.TF.RNSC.B2, Res.SOS.B2, Res.SVM.B2, file = "Res_B2.RData")
save(Res.Med.B3, Res.RNSC.B3, Res.TF.RNSC.B3, Res.SOS.B3, Res.SVM.B3, file = "Res_B3.RData")
save(Res.Med.B4, Res.RNSC.B4, Res.TF.RNSC.B4, Res.SOS.B4, Res.SVM.B4, file = "Res_B4.RData")