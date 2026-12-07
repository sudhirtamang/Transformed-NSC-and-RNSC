soft.shrink <-function(delta, threshold) {
  dif <- abs(delta) - threshold
  delta <- sign(delta) * dif * (dif > 0)
  nonzero <- sum(drop((dif > 0) %*% rep(1, ncol(delta))) > 0)
  attr(delta, "nonzero") <- nonzero
  delta
}
softmax <-function(x, gap = FALSE) {
  d <- dim(x)
  maxdist <- x[, 1]
  pclass <- rep(1, d[1])
  for(i in seq(2, d[2])) {
    l <- x[, i] > maxdist
    pclass[l] <- i
    maxdist[l] <- x[l, i]
  }
  dd <- dimnames(x)[[2]]
  if(gap) {
    x <- abs(maxdist - x)
    x[cbind(seq(d[1]), pclass)] <- drop(x %*% rep(1, d[2]))
    gaps <- do.call("pmin", data.frame(x))
  }
  pclass <- if(is.null(dd) || !length(dd))
    pclass
  else
    factor(pclass, levels = seq(d[2]), labels = dd)
  if(gap)
    list(class = pclass, gaps = gaps)
  else
    pclass
}
diag.disc0 <-function(x, centroids, method = c("mean","huber","median"), h, prior, weight) {
  ### Computes the class discriminant functions assuming scaled x and centroids
  if(! missing(weight)) {
    posid <- (weight > 0)
    if(any(posid)) {
      weight <- sqrt(weight[posid])
      centroids <- centroids[posid,  , drop = FALSE] * weight
      x <- x[posid,  , drop = FALSE] * weight
    }
    else {
      mat <- outer(rep(1, ncol(x)), log(prior), "*")
      dimnames(mat) <- list(NULL, dimnames(centroids)[[2]])
      return(mat)
    }
  }
  method=match.arg(method)
  if(method=="huber"){
    k=dim(centroids)[2]
    n=dim(x)[2]
    res1=matrix(0,n,k)
    for (i in 1:k) {
      dd=x-centroids[,i]
      res1[,i]=sapply(1:n,function(j){
        Hloss(as.vector(dd[,j]),h)
      })
      res1[,i]=res1[,i]-log(prior[i])
    }
    res1=-res1
  }
  else{
    dd <- t(x) %*% centroids
    dd0 <- drop(rep(1, nrow(centroids)) %*% (centroids^2))/2 - log(prior)
    names(dd0) <- NULL
    res1=scale(dd, dd0, FALSE)
  }
  res1
}
Hloss <- function(x, h){
  res = sum((1/2) * x[abs(x) <= h]^2) + sum(h * (abs(x[abs(x) > h]) -(1/2) * h))
}