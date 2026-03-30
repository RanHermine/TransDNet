# 前面已经根据Dtrace+lasso获得了Δ
# 主函数已经给定,nw即样本量权重，dw即样本量/差异量权重

dis1_infi.sigma <- function(Sigma.list, Sigma.targ, K, ni.vec) {
  dis.Sigma <- numeric(K)
  for (i in 1:K) {
    dis.Sigma[i] <- ni.vec[i]/(max(apply(abs(Sigma.list[[i]] - Sigma.targ),2, sum)))
  }
  return(dis.Sigma)
}

# 为trans做准备工作，对Δ和Bdiff进行加权（with Oracle set）
# 此处的n.vecK是健康组和患病组的总和   


#  此处Delta.list要求是X和Y数据集(Targ&Auxi)经过Dtrace生成的Δ
#  在模拟函数中，并没有对辅助集做Dtrace产生Δ
Initial.diffnet <- function(Delta.list, n.vecK, A.orac.idx, alpha.num){     # 这里处理Δ.list，获得的就是delta.K.hat
  
  {if (length(Delta.list) == 0 || !is.matrix(Delta.list[[1]])) {
    stop("Delta.list must contain at least one matrix.")
  }
  
  rows <- dim(Delta.list[[1]])[1] # Delta.list[[1]]是rows阶方阵
  if (rows <= 0) {
    stop("The matrices in Delta.list must have positive dimensions.")
  }}  # 检查矩阵格式
  
  if(!is.null(A.orac.idx)>0){ 
    K <- length(A.orac.idx)
    alpha.diff <- rep(0,K)
    
    delta.hat.nw <- Reduce(`+`, Map(function(mat, weight) mat * weight, Delta.list[-1], alpha.num))  # 获得的是delta.K.hat
    
    dis1_infi.delta <- dis1_infi.sigma(Delta.list[-1], Delta.list[[1]], K, n.vecK)
    alpha.diff <- dis1_infi.delta/sum(dis1_infi.delta)
    delta.hat.dw <- Reduce(`+`, Map(function(mat, weight) mat * weight, Delta.list[-1], alpha.diff))  # 获得的是delta.K.hat
    
    Diff.nw <- Delta.list[[1]] - delta.hat.nw
    Diff.dw <- Delta.list[[1]] - delta.hat.dw
  
    alpha.n.o = rep(0,length(A.orac.idx))
    Delta.list <- Delta.list[c(1, A.orac.idx + 1)]
    SigmaX.list <- SigmaX.list[c(1, A.orac.idx + 1)]
    SigmaY.list <- SigmaY.list[c(1, A.orac.idx + 1)]
    n.vec <- n.vec[c(1, A.orac.idx + 1)]
    nx.vec <- nx.vec[c(1, A.orac.idx + 1)]

    for (i in 1:length(A.orac)) { alpha.n.o[i] <- n.vecK[i] }
    alpha.n.o <- alpha.n.o/sum(alpha.n.o)
    
    weighted.delta.orac.list <- Reduce('+', Map(function(mat, weight) mat * weight, Delta.list, alpha.n.o))
  }
  else{
    p <- dim(Delta.list[[1]])[1]
    delta.hat.nw <- delta.hat.dw <- Delta.list[[1]]
    Diff.nw <- Diff.dw  <- matrix(0, p, p)
  }
  
  Init.trans <- list(delta.hat.nw = delta.hat.nw, delta.hat.dw = delta.hat.dw, 
                    Diff.nw=Diff.nw, Diff.dw=Diff.dw)
  return(Init.trans)
}



# 可以对比着TransTGGM写Initial.diffnet函数