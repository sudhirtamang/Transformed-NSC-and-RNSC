rm(list=ls())


vals <- function(res, i) purrr::map_dbl(res, \(v) v[[i]])
ms <- function(res, i, scale = 1) {
  x <- scale * vals(res, i)
  sprintf("%.4f (%.4f)", mean(x), sd(x) / sqrt(length(x)))
}

# name, object, and positions of PE, C, IC in each replication
methods <- list(
  list(name = "TF-RNSC",     obj = "TF.RNSC", idx = c(1, 3, 4)),
  list(name = "RNSC",        obj = "RNSC",    idx = c(2, 6, 7)),
  list(name = "NSC (plain)", obj = "TF.RNSC", idx = c(2, 5, 6)),
  list(name = "NSC (InvT)",  obj = "RNSC",    idx = c(3, 8, 9)),
  list(name = "Med",         obj = "Med",     idx = c(1, 2, 3))
  # list(name = "SOS",         obj = "SOS",     idx = c(1, 3, 4)),
  # list(name = "Logistic",    obj = "SOS",     idx = c(2, 5, 6)),
  # list(name = "SVM",         obj = "SVM",     idx = c(1, 2, 3))
)

cat("Data on 5% Contamination\n\n")
for (text in c("N1", "N4", "N5")) {
  load(paste0("Res_5_", text, ".RData"))
  for (m in methods) {
    nm <- paste0("Res.", m$obj, ".", text)
    if (!exists(nm)) {
      cat(text, ":", sprintf("%-14s", m$name), nm, "not found, skipped\n")
      next
    }
    data.set <- get(nm)
    cat(text, ":", sprintf("%-14s", m$name),
        "PE(%):", ms(data.set, m$idx[1], 100),
        " C:",    ms(data.set, m$idx[2]),
        " IC:",   ms(data.set, m$idx[3]), "\n")
  }
  cat("\n")
}



cat("Data on 10% Contamination\n\n")
for (text in c("N1", "N4", "N5")) {
  load(paste0("Res_10_", text, ".RData"))
  for (m in methods) {
    nm <- paste0("Res.", m$obj, ".", text)
    if (!exists(nm)) {
      cat(text, ":", sprintf("%-14s", m$name), nm, "not found, skipped\n")
      next
    }
    data.set <- get(nm)
    cat(text, ":", sprintf("%-14s", m$name),
        "PE(%):", ms(data.set, m$idx[1], 100),
        " C:",    ms(data.set, m$idx[2]),
        " IC:",   ms(data.set, m$idx[3]), "\n")
  }
  cat("\n")
}

cat("Data on 15% Contamination\n\n")
for (text in c("N1", "N4", "N5")) {
  load(paste0("Res_15_", text, ".RData"))
  for (m in methods) {
    nm <- paste0("Res.", m$obj, ".", text)
    if (!exists(nm)) {
      cat(text, ":", sprintf("%-14s", m$name), nm, "not found, skipped\n")
      next
    }
    data.set <- get(nm)
    cat(text, ":", sprintf("%-14s", m$name),
        "PE(%):", ms(data.set, m$idx[1], 100),
        " C:",    ms(data.set, m$idx[2]),
        " IC:",   ms(data.set, m$idx[3]), "\n")
  }
  cat("\n")  
}


rm(list=ls())
# load("Res_15_N1.RData")
load("Res_15_N4.RData")
# load("Res_15_N5.RData")

# for.method <-  "For Med"
# data.list <- Res.Med.N4
# idx.PE <- 1
# idx.C <- 2
# idx.IC <- 3

# for.method <- "For NSC(InvT)"
# data.list <- Res.RNSC.N4
# idx.PE <- 3
# idx.C <- 8
# idx.IC <- 9


for.method <-  "For NSC(plain)"
data.list <- Res.TF.RNSC.N4
idx.PE <- 2
idx.C <- 5
idx.IC <- 6


# for.method <-  "For RNSC"
# data.list <- Res.RNSC.N4
# idx.PE <- 2
# idx.C <- 6
# idx.IC <- 7


# for.method <-  "For TF-RNSC"
# data.list <- Res.TF.RNSC.N4
# idx.PE <- 1
# idx.C <- 3
# idx.IC <- 4


tmp.func <- function(for.method, data.list){
  cat("---------------", for.method, "-----------------\n")
  cat(mean(purrr::map_dbl(data.list, \(x) x[[idx.PE]]) * 100),
      sd(purrr::map_dbl(data.list, \(x) x[[idx.PE]]) * 100)/sqrt(200), "\n")

  cat(mean(purrr::map_dbl(data.list, \(x) x[[idx.C]])),
      sd(purrr::map_dbl(data.list, \(x) x[[idx.C]]))/sqrt(200), "\n")

  cat(mean(purrr::map_dbl(data.list, \(x) x[[idx.IC]])),
      sd(purrr::map_dbl(data.list, \(x) x[[idx.IC]]))/sqrt(200), "\n")
  cat("---------------", for.method, "-----------------\n")

}
tmp.func(for.method, data.list)


