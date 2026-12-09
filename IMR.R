library(expm)
library(openxlsx)

#Simulated Data
result=c()
mu1=rep(0,p)-rep(0.25,p) 
mu2=c(2,0,1,0)-rep(0.25,p)
mu3=rep(c(0,0.75),p/2)-rep(0.25,p)
mu4=c(2,-0.8,1,-0.8)-rep(0.25,p)
sig=(-matrix(0.05,p,p)+diag(0.45,p,p))
D=sample(c(0,1),500,replace=TRUE,prob=c(0.8,0.2)) #simulated outcome
clust=sample(c(1,2),500,replace=TRUE,prob=c(0.6,0.4))
X= mvrnorm(500,mu1,sig)*(clust==1)*(D==0)+mvrnorm(500,mu2,sig)*(clust==2)*(D==0)+mvrnorm(500,mu3,sig)*(clust==1)*(D==1)+mvrnorm(500,mu4,sig)*(clust==2)*(D==1) #continuous markers (n*p data matrix)
X_2=X
# Automatically determine the number of observations (n) and variables (p)
n=nrow(X)
p=ncol(X)

for(KC in 2:6){
  
  Cle=c()
  Clek=c()
  rii=rii2=c()
  
  X2=X
  X2[D==0,]=t(t(X2[D==0,])-colSums(X2[D==0,])/sum(D==0))
  X2[D==1,]=t(t(X2[D==1,])-colSums(X2[D==1,])/sum(D==1))
  
  kx_km=kmeans(X2,KC,algorithm ="Lloyd",iter.max=100)
  cx_km=kx_km$cluster
  WSS_kmeans <- kx_km$tot.withinss
  dx=dist(X2,method="euclidean")
  hx=hclust(dx,method="ward.D2")
  cx_hc=cutree(hx,k=KC)
  
  # Calculate the within-cluster sum of squares (WSS) for hierarchical clustering
  WSS_hc <- 0
  for (i in 1:KC) {
    Xi <- X2[cx_hc == i, , drop = FALSE]
    mu_hc <- colMeans(Xi)
    WSS_hc <- WSS_hc + sum(rowSums((Xi - mu_hc)^2))
  }
  
  if (WSS_kmeans < WSS_hc) {
    cx=cx_km
  }else{
    cx=cx_hc
  }
  
  Cle=c(Cle,cx)
  
  # ---- Initialize bgamma and Csig after k-means
  Csig <- matrix(0, p, p)
  bgamma <- matrix(0, 2*p, KC)
  
  for (d in 0:1) {
    for (k in 1:KC) {
      idx <- which(cx == k & D == d)
      if (length(idx) == 0) {
        bgamma[(d*p+1):((d+1)*p), k] <- NA
      } else if (length(idx) == 1) {
        bgamma[(d*p+1):((d+1)*p), k] <- X[idx, ]
      } else {
        bgamma[(d*p+1):((d+1)*p), k] <- colMeans(X[idx, , drop = FALSE])
      }
    }
  }
  
  # Replace missing values with the global mean of each label
  for (d in 0:1) {
    idx_label <- which(D == d)
    global_mu <- colMeans(X[idx_label, , drop = FALSE])
    for (k in 1:KC) {
      mu_slot <- bgamma[(d*p+1):((d+1)*p), k]
      if (any(is.na(mu_slot))) bgamma[(d*p+1):((d+1)*p), k] <- global_mu
    }
  }
  
  # Calculate the initial covariance matrix Csig
  Csig <- matrix(0, p, p)
  for (d in 0:1) {
    for (k in 1:KC) {
      idx <- which(cx == k & D == d)
      if (length(idx) == 0) next
      mu_kd <- bgamma[(d*p+1):((d+1)*p), k]
      diffs <- sweep(X[idx, , drop = FALSE], 2, mu_kd)
      Csig <- Csig + t(diffs) %*% diffs
    }
  }
  Csig <- Csig / n
  
  # ---- EM-like iterative updating procedure
  cx2 <- cx
  cx <- rep(0, n)
  max_iter <- 100
  iter <- 0
  eps_reg <- 1e-8
  
  while (!all(cx == cx2) && iter < max_iter) {
    iter <- iter + 1
    cx <- cx2
    
    # Invert the covariance matrix
    invCsig <- solve(Csig)
    
    # Calculate Yu (n x KC) using vectorized operations
    Yu <- matrix(0, n, KC)
    for (k in 1:KC) {
      mu0 <- bgamma[1:p, k]; mu1 <- bgamma[(p+1):(2*p), k]
      Mu <- matrix(0, n, p)
      if (sum(D == 0) > 0) Mu[D == 0, ] <- matrix(mu0, sum(D==0), p, byrow = TRUE)
      if (sum(D == 1) > 0) Mu[D == 1, ] <- matrix(mu1, sum(D==1), p, byrow = TRUE)
      Diff <- X - Mu
      tmp <- Diff %*% invCsig
      Yu[, k] <- rowSums(tmp * Diff)
    }
    
    # Update cluster assignments using vectorized operations
    cx2 <- apply(Yu, 1, which.min)
    
    # Recalculate bgamma and Csig
    bgamma <- matrix(0, 2*p, KC)
    for (d in 0:1) {
      for (k in 1:KC) {
        idx <- which(cx2 == k & D == d)
        if (length(idx) == 0) {
          bgamma[(d*p+1):((d+1)*p), k] <- NA
        } else if (length(idx) == 1) {
          bgamma[(d*p+1):((d+1)*p), k] <- X[idx, ]
        } else {
          bgamma[(d*p+1):((d+1)*p), k] <- colMeans(X[idx, , drop = FALSE])
        }
      }
    }
    
    # Replace missing values with the global mean of each label
    for (d in 0:1) {
      idx_label <- which(D == d)
      global_mu <- colMeans(X[idx_label, , drop = FALSE])
      for (k in 1:KC) {
        if (any(is.na(bgamma[(d*p+1):((d+1)*p), k])))
          bgamma[(d*p+1):((d+1)*p), k] <- global_mu
      }
    }
    
    # Calculate the covariance matrix Csig
    Csig <- matrix(0, p, p)
    for (d in 0:1) {
      for (k in 1:KC) {
        idx <- which(cx2 == k & D == d)
        if (length(idx) == 0) next
        mu_kd <- bgamma[(d*p+1):((d+1)*p), k]
        diffs <- sweep(X[idx, , drop = FALSE], 2, mu_kd)
        Csig <- Csig + t(diffs) %*% diffs
      }
    }
    Csig <- Csig / n
  } # End of while loop
  
  if (iter == max_iter) warning("did not converge")
  
  tr=c(tr,sum(diag(Csig)))
  Clek=c(Clek,cx2)
  
  # Save the workspace to the current working directory
  save.image(paste("IMR_",KC,".RData",sep=""),version = 2)
}