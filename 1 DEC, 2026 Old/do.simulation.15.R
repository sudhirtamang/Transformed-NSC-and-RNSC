# This file replicated the Table 1 in "The robust nearest shrunken centroids classifier for 
# high-dimensional heavy-tailed data. this code is just the reorganization of the cdoe form the original author.

rm(list=ls())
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

run.one <- function(d, fname) {
  assign("a1", list(d$X),  envir = .GlobalEnv)
  assign("a2", list(d$Y),  envir = .GlobalEnv)
  assign("b1", list(d$Xt), envir = .GlobalEnv)
  assign("b2", list(d$Yt), envir = .GlobalEnv)
  get(fname)(1)
}


R <- 200
p <- 2000
p.contam <- 0.15

n.cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
message("Cores used: ", n.cores)
cl <- makeCluster(n.cores)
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
clusterExport(cl, c("InvNorm", ls(pattern = "^(Med|RNSC|SOS\\.Logistic|SVM|TF\\.RNSC)\\.[AB][1-4]$")))

vars <- c("n", "p", "K", "h1", "h2")
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===================================A1============================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>

K <- 2
sigma1 <- diag(p)
mu1 <- numeric(p)
betaJK <- matrix(0,p,1)
betaJK[1:10] <- 0.5*c(-1.9,-1.8,-1.7,-1.6,-1.5,2.5,2.6,2.7,2.8,2.9)
MuK <- sigma1%*%betaJK
MuK <- cbind(numeric(p),MuK)
n <- 100*K

set.seed(123)


dat <- vector(mode = "list", length = R)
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
  
  for(i in 1:n){
    idx.contam <- which(rbinom(p, 1, p.contam) == 1)
    if (length(idx.contam) > 0) {
      Xt[i, idx.contam] <- rt(length(idx.contam), 3)
    }
  }
  dat[[ii]] <- list(X = X, Y = Y, Xt = Xt, Yt = Yt)
}


h1 <- (1:60)*0.1;  h2 <- (20:80)*0.1
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.A1     <- parLapply(cl, dat, run.one, fname = "Med.A1")
clusterSetRNGStream(cl, 123); Res.RNSC.A1    <- parLapply(cl, dat, run.one, fname = "RNSC.A1")
clusterSetRNGStream(cl, 123); Res.TF.RNSC.A1 <- parLapply(cl, dat, run.one, fname = "TF.RNSC.A1")
clusterSetRNGStream(cl, 123); Res.SOS.A1     <- parLapply(cl, dat, run.one, fname = "SOS.Logistic.A1")
clusterSetRNGStream(cl, 123); Res.SVM.A1     <- parLapply(cl, dat, run.one, fname = "SVM.A1")

# ===============================================================================>>>>>>>>>>>>>>>>>>>
save(Res.Med.A1, Res.RNSC.A1, Res.TF.RNSC.A1, Res.SOS.A1, Res.SVM.A1, file = "Res_15_A1.RData")
rm(dat); invisible(clusterEvalQ(cl, gc())); gc()
# ===============================================================================>>>>>>>>>>>>>>>>>>>



# =====================================A2==========================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>


K <- 2
sigma1 <- diag(p)
mu1 <- numeric(p)
betaJK <- matrix(0,p,1)
betaJK[1:10] <- 0.5*c(-1.9,-1.8,-1.7,-1.6,-1.5,2.5,2.6,2.7,2.8,2.9)
MuK <- sigma1%*%betaJK
MuK <- cbind(numeric(p),MuK)
n <- 100*K

set.seed(123)


dat <- vector(mode = "list", length = R)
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
  
  for(i in 1:n){
    idx.contam <- which(rbinom(p, 1, p.contam) == 1)
    if (length(idx.contam) > 0) {
      Xt[i, idx.contam] <- rt(length(idx.contam), 3)
    }
  }
  dat[[ii]] <- list(X = X, Y = Y, Xt = Xt, Yt = Yt)
}


h1 <- (1:40)*0.05; h2 <- (1:40)*0.05
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.A2     <- parLapply(cl, dat, run.one, fname = "Med.A2")
clusterSetRNGStream(cl, 123); Res.RNSC.A2    <- parLapply(cl, dat, run.one, fname = "RNSC.A2")
clusterSetRNGStream(cl, 123); Res.TF.RNSC.A2 <- parLapply(cl, dat, run.one, fname = "TF.RNSC.A2")
clusterSetRNGStream(cl, 123); Res.SOS.A2     <- parLapply(cl, dat, run.one, fname = "SOS.Logistic.A2")
clusterSetRNGStream(cl, 123); Res.SVM.A2     <- parLapply(cl, dat, run.one, fname = "SVM.A2")
# ===============================================================================>>>>>>>>>>>>>>>>>>>
save(Res.Med.A2, Res.RNSC.A2, Res.TF.RNSC.A2, Res.SOS.A2, Res.SVM.A2, file = "Res_15_A2.RData")
rm(dat); invisible(clusterEvalQ(cl, gc())); gc()
# ===============================================================================>>>>>>>>>>>>>>>>>>>



# =====================================A3==========================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>



K <- 2
sigma1 <- diag(p)
mu1 <- numeric(p)
betaJK <- matrix(0,p,1)
betaJK[1:10] <- 0.5*c(-1.9,-1.8,-1.7,-1.6,-1.5,2.5,2.6,2.7,2.8,2.9)
MuK <- sigma1%*%betaJK
MuK <- cbind(numeric(p),MuK)
n <- 100*K

set.seed(123)


dat <- vector(mode = "list", length = R)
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
  
  for(i in 1:n){
    idx.contam <- which(rbinom(p, 1, p.contam) == 1)
    if (length(idx.contam) > 0) {
      Xt[i, idx.contam] <- rt(length(idx.contam), 3)
    }
  }
  dat[[ii]] <- list(X = X, Y = Y, Xt = Xt, Yt = Yt)
}
h1 <- (1:40)*0.05; h2 <- (1:40)*0.05
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.A3     <- parLapply(cl, dat, run.one, fname = "Med.A3")
clusterSetRNGStream(cl, 123); Res.RNSC.A3    <- parLapply(cl, dat, run.one, fname = "RNSC.A3")
clusterSetRNGStream(cl, 123); Res.TF.RNSC.A3 <- parLapply(cl, dat, run.one, fname = "TF.RNSC.A3")
clusterSetRNGStream(cl, 123); Res.SOS.A3     <- parLapply(cl, dat, run.one, fname = "SOS.Logistic.A3")
clusterSetRNGStream(cl, 123); Res.SVM.A3     <- parLapply(cl, dat, run.one, fname = "SVM.A3")
# ===============================================================================>>>>>>>>>>>>>>>>>>>
save(Res.Med.A3, Res.RNSC.A3, Res.TF.RNSC.A3, Res.SOS.A3, Res.SVM.A3, file = "Res_15_A3.RData")
rm(dat); invisible(clusterEvalQ(cl, gc())); gc()
# ===============================================================================>>>>>>>>>>>>>>>>>>>


# ========================================A4=======================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>




K <- 2
sigma1 <- diag(p)
mu1 <- numeric(p)
betaJK <- matrix(0,p,1)
betaJK[1:10] <- 0.5*c(-1.9,-1.8,-1.7,-1.6,-1.5,2.5,2.6,2.7,2.8,2.9)
MuK <- sigma1%*%betaJK
MuK <- cbind(numeric(p),MuK)
n <- 100*K

set.seed(123)


dat <- vector(mode = "list", length = R)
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
  
  for(i in 1:n){
    idx.contam <- which(rbinom(p, 1, p.contam) == 1)
    if (length(idx.contam) > 0) {
      Xt[i, idx.contam] <- rt(length(idx.contam), 3)
    }
  }
  dat[[ii]] <- list(X = X, Y = Y, Xt = Xt, Yt = Yt)
}

h1 <- (1:40)*0.05; h2 <- (1:40)*0.05
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.A4     <- parLapply(cl, dat, run.one, fname = "Med.A4")
clusterSetRNGStream(cl, 123); Res.RNSC.A4    <- parLapply(cl, dat, run.one, fname = "RNSC.A4")
clusterSetRNGStream(cl, 123); Res.TF.RNSC.A4 <- parLapply(cl, dat, run.one, fname = "TF.RNSC.A4")
clusterSetRNGStream(cl, 123); Res.SOS.A4     <- parLapply(cl, dat, run.one, fname = "SOS.Logistic.A4")
clusterSetRNGStream(cl, 123); Res.SVM.A4     <- parLapply(cl, dat, run.one, fname = "SVM.A4")

# ===============================================================================>>>>>>>>>>>>>>>>>>>
save(Res.Med.A4, Res.RNSC.A4, Res.TF.RNSC.A4, Res.SOS.A4, Res.SVM.A4, file = "Res_15_A4.RData")
rm(dat); invisible(clusterEvalQ(cl, gc())); gc()
# ===============================================================================>>>>>>>>>>>>>>>>>>>


# ========================================B1=======================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>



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


dat <- vector(mode = "list", length = R)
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
  
  for(i in 1:n){
    idx.contam <- which(rbinom(p, 1, p.contam) == 1)
    if (length(idx.contam) > 0) {
      Xt[i, idx.contam] <- rt(length(idx.contam), 3)
    }
  }
  dat[[ii]] <- list(X = X, Y = Y, Xt = Xt, Yt = Yt)
}

h1 <- (1:60)*0.1;  h2 <- (20:80)*0.1
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.B1     <- parLapply(cl, dat, run.one, fname = "Med.B1")
clusterSetRNGStream(cl, 123); Res.RNSC.B1    <- parLapply(cl, dat, run.one, fname = "RNSC.B1")
clusterSetRNGStream(cl, 123); Res.TF.RNSC.B1 <- parLapply(cl, dat, run.one, fname = "TF.RNSC.B1")
clusterSetRNGStream(cl, 123); Res.SOS.B1     <- parLapply(cl, dat, run.one, fname = "SOS.Logistic.B1")
clusterSetRNGStream(cl, 123); Res.SVM.B1     <- parLapply(cl, dat, run.one, fname = "SVM.B1")

# ===============================================================================>>>>>>>>>>>>>>>>>>>
save(Res.Med.B1, Res.RNSC.B1, Res.TF.RNSC.B1, Res.SOS.B1, Res.SVM.B1, file = "Res_15_B1.RData")
rm(dat); invisible(clusterEvalQ(cl, gc())); gc()
# ===============================================================================>>>>>>>>>>>>>>>>>>>


# ========================================B2=======================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>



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


dat <- vector(mode = "list", length = R)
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
  
  for(i in 1:n){
    idx.contam <- which(rbinom(p, 1, p.contam) == 1)
    if (length(idx.contam) > 0) {
      Xt[i, idx.contam] <- rt(length(idx.contam), 3)
    }
  }
  dat[[ii]] <- list(X = X, Y = Y, Xt = Xt, Yt = Yt)
}

h1 <- (1:40)*0.05; h2 <- (1:40)*0.05
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.B2     <- parLapply(cl, dat, run.one, fname = "Med.B2")
clusterSetRNGStream(cl, 123); Res.RNSC.B2    <- parLapply(cl, dat, run.one, fname = "RNSC.B2")
clusterSetRNGStream(cl, 123); Res.TF.RNSC.B2 <- parLapply(cl, dat, run.one, fname = "TF.RNSC.B2")
clusterSetRNGStream(cl, 123); Res.SOS.B2     <- parLapply(cl, dat, run.one, fname = "SOS.Logistic.B2")
clusterSetRNGStream(cl, 123); Res.SVM.B2     <- parLapply(cl, dat, run.one, fname = "SVM.B2")
# ===============================================================================>>>>>>>>>>>>>>>>>>>
save(Res.Med.B2, Res.RNSC.B2, Res.TF.RNSC.B2, Res.SOS.B2, Res.SVM.B2, file = "Res_15_B2.RData")
rm(dat); invisible(clusterEvalQ(cl, gc())); gc()
# ===============================================================================>>>>>>>>>>>>>>>>>>>


# ========================================B3=======================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>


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


dat <- vector(mode = "list", length = R)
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
  
  for(i in 1:n){
    idx.contam <- which(rbinom(p, 1, p.contam) == 1)
    if (length(idx.contam) > 0) {
      Xt[i, idx.contam] <- rt(length(idx.contam), 3)
    }
  }
  dat[[ii]] <- list(X = X, Y = Y, Xt = Xt, Yt = Yt)
}

h1 <- (1:40)*0.05; h2 <- (1:40)*0.05
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.B3     <- parLapply(cl, dat, run.one, fname = "Med.B3")
clusterSetRNGStream(cl, 123); Res.RNSC.B3    <- parLapply(cl, dat, run.one, fname = "RNSC.B3")
clusterSetRNGStream(cl, 123); Res.TF.RNSC.B3 <- parLapply(cl, dat, run.one, fname = "TF.RNSC.B3")
clusterSetRNGStream(cl, 123); Res.SOS.B3     <- parLapply(cl, dat, run.one, fname = "SOS.Logistic.B3")
clusterSetRNGStream(cl, 123); Res.SVM.B3     <- parLapply(cl, dat, run.one, fname = "SVM.B3")
# ===============================================================================>>>>>>>>>>>>>>>>>>>
save(Res.Med.B3, Res.RNSC.B3, Res.TF.RNSC.B3, Res.SOS.B3, Res.SVM.B3, file = "Res_15_B3.RData")
rm(dat); invisible(clusterEvalQ(cl, gc())); gc()
# ===============================================================================>>>>>>>>>>>>>>>>>>>


# ========================================B4=======================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>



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


dat <- vector(mode = "list", length = R)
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
  
  for(i in 1:n){
    idx.contam <- which(rbinom(p, 1, p.contam) == 1)
    if (length(idx.contam) > 0) {
      Xt[i, idx.contam] <- rt(length(idx.contam), 3)
    }
  }
  dat[[ii]] <- list(X = X, Y = Y, Xt = Xt, Yt = Yt)
}

h1 <- (1:40)*0.05; h2 <- (1:40)*0.05
clusterExport(cl, vars)
clusterSetRNGStream(cl, 123); Res.Med.B4     <- parLapply(cl, dat, run.one, fname = "Med.B4")
clusterSetRNGStream(cl, 123); Res.RNSC.B4    <- parLapply(cl, dat, run.one, fname = "RNSC.B4")
clusterSetRNGStream(cl, 123); Res.TF.RNSC.B4 <- parLapply(cl, dat, run.one, fname = "TF.RNSC.B4")
clusterSetRNGStream(cl, 123); Res.SOS.B4     <- parLapply(cl, dat, run.one, fname = "SOS.Logistic.B4")
clusterSetRNGStream(cl, 123); Res.SVM.B4     <- parLapply(cl, dat, run.one, fname = "SVM.B4")

stopCluster(cl)


# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
save(Res.Med.B4, Res.RNSC.B4, Res.TF.RNSC.B4, Res.SOS.B4, Res.SVM.B4, file = "Res_15_B4.RData")
# ===============================================================================>>>>>>>>>>>>>>>>>>>



