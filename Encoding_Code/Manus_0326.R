# 


# 计算协方差的相似度从而确定alpha.vec
adaptive_weight <- function(SigmaX_list, SigmaY_list, SigmaX_target, SigmaY_target, K) {
  weights <- numeric(K)
  for (i in 1:K) {
    # 计算协方差矩阵的相似度
    sim_X <- exp(-norm(SigmaX_list[[i]] - SigmaX_target, "F") / norm(SigmaX_target, "F"))
    sim_Y <- exp(-norm(SigmaY_list[[i]] - SigmaY_target, "F") / norm(SigmaY_target, "F"))
    weights[i] <- (sim_X + sim_Y) / 2
  }
  return(weights / sum(weights))
}



# 对不同block，分别进行迁移学习
block_transfer_learning <- function(SigmaX, SigmaY, DeltaA.Est, p) {
  # 将矩阵分为多个block
  block_size <- p/5
  blocks <- list()
  for (i in 1:5) {
    idx <- ((i-1)*block_size+1):(i*block_size)
    blocks[[i]] <- list(
      SigmaX = SigmaX[idx, idx],
      SigmaY = SigmaY[idx, idx],
      DeltaA.Est = DeltaA.Est[idx, idx]
    )
  }
  
  # 对每个block单独应用迁移学习
  Delta_blocks <- list()
  for (i in 1:5) {
    Delta_blocks[[i]] <- L1_dts.MNO.improved(blocks[[i]]$SigmaX, blocks[[i]]$SigmaY, 
                                             rho=1, lambda=lambda, blocks[[i]]$DeltaA.Est)
  }
  
  # 重构完整的差异网络
  Delta_full <- matrix(0, p, p)
  for (i in 1:5) {
    idx <- ((i-1)*block_size+1):(i*block_size)
    Delta_full[idx, idx] <- Delta_blocks[[i]]
  }
  return(Delta_full)
}



# 对所有数据集用同一个RandomMat
improved_data_generation <- function(K, A.size, nx.vec, ny.vec, p) {
  # 使用相同的网络结构生成基础矩阵
  Theta <- graph.generate(p, graph = "scale-free", m = 3, neighb = 3)
  
  # 对所有数据集使用相同的扰动强度
  disturbance_prob <- 0.05
  disturbance_range <- c(-0.3, 0.3)
  
  # 生成Target和辅助数据集
  # ...其余代码保持不变，但确保Oracle和NonOracle使用相同的扰动参数
}





# 使用自适应lasso
adaptive_lasso_penalty <- function(Delta, DeltaA.Est, gamma=0.5) {
  # 计算自适应权重
  weights <- 1 / (abs(DeltaA.Est) + 1e-6)^gamma
  
  # 返回加权的L1惩罚
  return(sum(weights * abs(Delta)))
}





