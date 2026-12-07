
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

run.rep <- function(ii, gen, methods) {
  d <- gen(ii)                                   # generate replicate ii, on the worker
  assign("a1", list(d$X),  envir = .GlobalEnv)   # test X
  assign("a2", list(d$Y),  envir = .GlobalEnv)   # test Y
  assign("b1", list(d$Xt), envir = .GlobalEnv)   # training X
  assign("b2", list(d$Yt), envir = .GlobalEnv)   # training Y
  rm(d)
  res <- lapply(methods, function(f) {
    set.seed(1256 * ii)                          # every method starts from the same random state
    get(f)(1)
  })
  names(res) <- methods
  rm(a1, a2, b1, b2, envir = .GlobalEnv)         # free this replicate's data before the next one is generated
  res
}



RUNs <- 200
p <- 2000
p.contam <- 0.15
d <- 10
n <- 200
n.test <- 10000

n.cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "8"))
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
clusterExport(cl, c("InvNorm", ls(pattern = "^(Med|RNSC|SOS\\.Logistic|SVM|TF\\.RNSC)\\.N[145]$")))

vars <- c("n", "p", "n.test", "h1", "h2", "p.contam")
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===================================N1============================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
h1 <- (1:60)*0.1;  h2 <- (20:80)*0.1 
pi <- 0.5
delta <- (2 * qnorm(0.10))^2
sigma <- diag(p) 
MU2 <- c(rep(1, d), rep(0, p - d))
quad_form <- as.numeric(t(MU2) %*% solve(sigma, MU2))
a <- sqrt(delta / quad_form)
MU2 <- a * MU2

gen.N1 <- function(ii) {
  set.seed(1234 * ii, kind = "L'Ecuyer-CMRG")
  z <- runif(n, 0, 1)
  idx <- which(z > 0.5)
  
  x <- matrix(rnorm(n * p), nrow = n, ncol = p)
  x <- rbind(sweep(x[-idx, , drop = FALSE], 2, MU2, FUN = "+"), x[idx, ])
  y <- c(rep(1, n - length(idx)), rep(0, length(idx)))
  
  # --- Test Data ---
  z.test <- runif(n.test, 0, 1)
  idx.test <- which(z.test > 0.5)
  
  x.test <- matrix(rnorm(n.test * p), nrow = n.test, ncol = p)
  x.test <- rbind(sweep(x.test[-idx.test, , drop = FALSE], 2, MU2, FUN = "+"), x.test[idx.test, ])
  y.test <- c(rep(1, n.test - length(idx.test)), rep(0, length(idx.test)))
  
  for(i in 1:n){
    idx.contam <- which(rbinom(p, 1, p.contam) == 1)
    if (length(idx.contam) > 0) {
      x[i, idx.contam] <- rcauchy(length(idx.contam), location = 0, scale = 3)
    }
  }
  list(X = x.test, Y = y.test + 1, Xt = x, Yt = y + 1)
}

clusterExport(cl, c(vars, "MU2"))
out <- parLapplyLB(cl, 1:RUNs, run.rep, gen = gen.N1,
                   methods = c("Med.N1", "RNSC.N1", "TF.RNSC.N1"))#, "SOS.Logistic.N1", "SVM.N1"))
Res.Med.N1     <- lapply(out, `[[`, "Med.N1")
Res.RNSC.N1    <- lapply(out, `[[`, "RNSC.N1")
Res.TF.RNSC.N1 <- lapply(out, `[[`, "TF.RNSC.N1")
# Res.SOS.N1     <- lapply(out, `[[`, "SOS.Logistic.N1")
# Res.SVM.N1     <- lapply(out, `[[`, "SVM.N1")

# ===============================================================================>>>>>>>>>>>>>>>>>>>
save(Res.Med.N1, Res.RNSC.N1, Res.TF.RNSC.N1, file = "Res_15_N1.RData")
# save(Res.Med.N1, Res.RNSC.N1, Res.TF.RNSC.N1, Res.SOS.N1, Res.SVM.N1, file = "Res_15_N1.RData")
rm(out); invisible(clusterEvalQ(cl, gc())); gc()
# ===============================================================================>>>>>>>>>>>>>>>>>>>



# =====================================N5==========================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
h1 <- (1:40)*0.05; h2 <- (1:40)*0.05 
MU2 <- c(rep(1, d), rep(0, p - d))
sigma <- 0.5 ^ abs(outer(1:p, 1:p, "-"))
R <- chol(sigma)

tmp1 <- crossprod(MU2, solve(sigma, MU2))
a <- -2 * drop(qnorm(0.1) / sqrt(tmp1))
MU2 <- a * MU2


gen.N5 <- function(ii) {
  set.seed(1234 * ii, kind = "L'Ecuyer-CMRG")
  z <- runif(n, 0, 1)
  idx <- which(z > 0.5)
  x <- matrix(rnorm(n * p), nrow = n, ncol = p) %*% R
  x <- rbind(sweep(x[-idx, , drop = FALSE], 2, MU2, FUN = "+"), x[idx, ])
  y <- c(rep(1, n - length(idx)), rep(0, length(idx)))
  
  # --- Test Data ---
  z.test <- runif(n.test, 0, 1)
  idx.test <- which(z.test > 0.5)
  x.test <- matrix(rnorm(n.test * p), nrow = n.test, ncol = p) %*% R
  x.test <- rbind(sweep(x.test[-idx.test, , drop = FALSE], 2, MU2, FUN = "+"), x.test[idx.test, ])
  y.test <- c(rep(1, n.test - length(idx.test)), rep(0, length(idx.test)))
  
  # Contamination Loop
  x.uncontam <- x[]
  for(i in 1:n){
    idx.contam <- which(rbinom(p, 1, p.contam) == 1)
    if (length(idx.contam) > 0) {
      x[i, idx.contam] <- rcauchy(length(idx.contam), location = 0, scale = 3)
    }
  }
  list(X = x.test, Y = y.test + 1, Xt = x, Yt = y + 1)
}

clusterExport(cl, c(vars, "MU2", "R"))
out <- parLapplyLB(cl, 1:RUNs, run.rep, gen = gen.N5,
                   methods = c("Med.N5", "RNSC.N5", "TF.RNSC.N5"))#, "SOS.Logistic.N5", "SVM.N5"))
Res.Med.N5     <- lapply(out, `[[`, "Med.N5")
Res.RNSC.N5    <- lapply(out, `[[`, "RNSC.N5")
Res.TF.RNSC.N5 <- lapply(out, `[[`, "TF.RNSC.N5")
# Res.SOS.N5     <- lapply(out, `[[`, "SOS.Logistic.N5")
# Res.SVM.N5     <- lapply(out, `[[`, "SVM.N5")
# ===============================================================================>>>>>>>>>>>>>>>>>>>
save(Res.Med.N5, Res.RNSC.N5, Res.TF.RNSC.N5, file = "Res_15_N5.RData")
# save(Res.Med.N5, Res.RNSC.N5, Res.TF.RNSC.N5, Res.SOS.N5, Res.SVM.N5, file = "Res_15_N5.RData")
rm(out, R, sigma); invisible(clusterEvalQ(cl, { rm(R); gc() })); gc()   # R and sigma (32 MB each) are not needed after N5
# ===============================================================================>>>>>>>>>>>>>>>>>>>


# ========================================N4=======================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
# ===============================================================================>>>>>>>>>>>>>>>>>>>
h1 <- (1:40)*0.05; h2 <- (1:40)*0.05 


MU2 <- 0.5 * c(rep(1, d), numeric(p - d))


gen.N4 <- function(ii) {
  set.seed(1234 * ii, kind = "L'Ecuyer-CMRG")
  z <- runif(n, 0, 1)
  idx <- which(z > 0.5)
  
  x <- matrix(rweibull(n * p, shape = 1, scale = 1), nrow = n, ncol = p)
  x <- rbind(sweep(x[-idx, , drop = FALSE], 2, MU2, FUN = "+"), x[idx, ])
  y <- c(rep(1, n - length(idx)), rep(0, length(idx)))
  
  # --- Test Data ---
  z.test <- runif(n.test, 0, 1)
  idx.test <- which(z.test > 0.5)
  
  x.test <- matrix(rweibull(n.test * p, shape = 1, scale = 1), nrow = n.test, ncol = p)
  x.test <- rbind(sweep(x.test[-idx.test, , drop = FALSE], 2, MU2, FUN = "+"), x.test[idx.test, ])
  y.test <- c(rep(1, n.test - length(idx.test)), rep(0, length(idx.test)))
  
  # Contamination Loop
  x.uncontam <- x[]
  for(i in 1:n){
    idx.contam <- which(rbinom(p, 1, p.contam) == 1)
    if (length(idx.contam) > 0) {
      x[i, idx.contam] <- rcauchy(length(idx.contam), location = 0, scale = 3)
    }
  }
  list(X = x.test, Y = y.test + 1, Xt = x, Yt = y + 1)
}

clusterExport(cl, c(vars, "MU2"))
out <- parLapplyLB(cl, 1:RUNs, run.rep, gen = gen.N4,
                   methods = c("Med.N4", "RNSC.N4", "TF.RNSC.N4"))#, "SOS.Logistic.N4", "SVM.N4"))
Res.Med.N4     <- lapply(out, `[[`, "Med.N4")
Res.RNSC.N4    <- lapply(out, `[[`, "RNSC.N4")
Res.TF.RNSC.N4 <- lapply(out, `[[`, "TF.RNSC.N4")
# Res.SOS.N4     <- lapply(out, `[[`, "SOS.Logistic.N4")
# Res.SVM.N4     <- lapply(out, `[[`, "SVM.N4")

# ===============================================================================>>>>>>>>>>>>>>>>>>>
save(Res.Med.N4, Res.RNSC.N4, Res.TF.RNSC.N4, file = "Res_15_N4.RData")
# save(Res.Med.N4, Res.RNSC.N4, Res.TF.RNSC.N4, Res.SOS.N4, Res.SVM.N4, file = "Res_15_N4.RData")
rm(out); invisible(clusterEvalQ(cl, gc())); gc()
# ===============================================================================>>>>>>>>>>>>>>>>>>>
