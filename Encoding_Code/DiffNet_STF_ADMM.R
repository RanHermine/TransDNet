
# ①主函数，根据method参数选择优化方法，返回的是Δ和BDiff,首位输出num.weighted_obj,第二位输出diff.weighted_obj

# 此处的n是nx和ny的总值（auxi和targ都是）



# 软阈值函数，处理矩阵型数据（逐元素处理）,主函数文件中也有
Soft.Thres.mat <- function(X, threshold) {
  return(sign(X) * pmax(abs(X) - threshold, 0))
}

# ②软阈值函数求解BDiff， 即B=Δ0-ΔK（总体），差的差，Δ.diff =Δ0hat-ΔKhat(来自于源/辅样本)
# BDiffの解析解直接由软阈值函数一次性获取
BDiff.est.STF <- function( delta.0.hat, delta.K.hat, lam1){
  delta.diff <- delta.0.hat-delta.K.hat
  argmin.BDiff <-  Soft.Thres.mat(delta.diff,lam1)
  return(argmin.BDiff)
}


# ③软阈值函数求解Δ_trans
delta.est.STF <- function(delta.k.hat,BDiff, lam2){
  argmin.delta <- Soft.Thres.mat(delta.k.hat + BDiff, lam2)
  return(argmin.delta)
}



# ###############重新写就的ADMM#####################
Delta.est.ADMM <- function(delta.0.hat, delta.K.hat, BDiff.est, lam2, rho=1, gamma, max_iter=1000, tol=1e-4){
  Delta.hat0 <- (delta.0.hat + t(delta.0.hat))/2   # 稍后做TPR看看是否需要对称化
  p <- nrow(Delta.hat0)
  Zj <- rep(0,p)
  delta.targ.admm <- delta.0.hat
  for (j in 1:p){
    deltaj <- Delta.hat0[,j]
    Zj <- deltaj
    gamma <- rep(0,p)
    
    iter <- 0
    diff <- Inf
    while(iter < max_iter && diff > tol){
      deltaj.old <- deltaj
      deltaj <- as.numeric(( delta.K.hat[,j]+ BDiff.est[,j] + rho*Zj + gamma )/(1+rho))
      Zj <- Soft.Thres.mat(deltaj, lam2/rho)
      gamma <- gamma + rho*(Zj-deltaj)
      
      diff <- sqrt( sum(( deltaj - deltaj.old)^2) / p )
      iter <- iter + 1
    }
    delta.targ.admm[,j] <- Zj
  }
  return(delta.targ.admm)
}


BDiff.est.ADMM <- function(delta.0.hat, delta.K.hat, BDiff.0.hat ,lam1, rho=1, kappa = 1, max_iter=1000, tol=1e-4){
  p <- nrow(delta.0.hat)
  Uj <- rep(0,p)

  BDiff.targ.admm <- BDiff.0.hat
  for (j in 1:p){
    BDiffj <- BDiff.0.hat[,j]
    Uj <- BDiffj
    kappa <- rep(0,p)
  
    iter <- 0
    diff <- Inf
    while(iter < max_iter && diff > tol){
      BDiffj.old <- BDiffj
      BDiffj <- as.numeric((delta.0.hat[,j] - delta.K.hat[,j] + kappa + rho*Uj)/(1+rho))
      Uj <- Soft.Thres.mat(BDiffj-kappa/rho, lam1/rho)
      kappa <- kappa + rho*(Uj- BDiffj)
      diff <- sqrt( sum((BDiffj - BDiffj.old)^2) / p )
      iter <- iter + 1
    }
    
    BDiff.targ.admm[,j] <- Uj
  }
  return(BDiff.targ.admm)
}



# #######################写出Dtrace函数，用于检验差异度和进行BIC检验###############
# D-trace (Dtrace_paper是Δ = inv(Σy)-inv(Σx))
# Δ = Ω康-Ω患

# ⑧sigmay表示健康组，sigmax表示患病组
Dtrace.loss <- function(Delta, Sigma_X, Sigma_Y) {
  # 计算 <A, B> = tr(A %*% t(B))
  trace_product <- function(A, B) {
    return(sum(diag(A %*% t(B))))
  }
  
  # 计算 D-trace 损失函数 L_D
  term1 <- trace_product(Sigma_X %*% Delta, Delta %*% Sigma_Y)
  term2 <- trace_product(Sigma_Y %*% Delta, Delta %*% Sigma_X)
  term3 <- trace_product(Delta, Sigma_X - Sigma_Y)
  
  L_D <- 0.25 * (term1 + term2) - term3
  return(L_D)
}










