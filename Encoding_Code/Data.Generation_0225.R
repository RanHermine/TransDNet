# Suggestions from Prof.Ji
# Oracle结构为small-world, NonOracle为scale-free
# 部分block取反，diag不变
Data.Generation_0227<- function(K, A.size, graph, nx.vec, ny.vec, p, block_n){
  # 这是small-world结构
  # 要求以R而不是Sig参与计算
  # Graph <- sample_smallworld(1, pblock, 4, 0.1)  # 4是稠密程度   # undone 非Oracle依旧是small-world， 稠密度4改成5或更大
  # adj <- as_adjacency_matrix(Graph, sparse = FALSE) + diag(pblock)
  # Theta <- adj * sample(c(-1, 1), pblock * pblock, replace = TRUE) * runif(pblock * pblock, 0.2, 0.5)  # 
  # Theta <- (Theta + t(Theta))/2
  # diag(Theta) <- diag(Theta) + abs(min(eigen(Theta)$values)) + 0.1    # 采用graph.generate函数
  # ThetaX <- kronecker(diag(5), Theta)     # 5个block结构不同  8-13行修改，其余不动
  
  # graph <- match.arg(graph,c("star", "hub", "banded", "scale-free", "Barabasi-Albert",
  #                            "small-world", "Watts-Strogatz", "random","Erdos-Renyi"))
  
  graph <- match.arg(graph,c("scale-free", "small-world", "random"))
  X.list <- Y.list <-Delta.list <- ThetaRX.list <- ThetaRY.list <- RX.list <- RY.list <- SigX.list <- SigY.list <- vector('list', K+1)
  
  
  # # 存在较小差别，产生的子图并不完全一样  ### 试一试五个子图完全采用不同结构的网络
  P_O <- p/5
  Theta <- graph.generate(p, graph = graph, m = 2, neighb = 2) # "scale-free"
  # Theta <- create_block_diagonal(p, m=5)   # 5个子图分别是不同的结构
  
  ThetaX <- Theta * sample(c(-1, 1), p * p, replace = TRUE) * runif(p * p, 0.2, 0.5)
  ThetaX[lower.tri(ThetaX, diag = FALSE)] <- 0
  ThetaX <- ThetaX + t(ThetaX)
  if (min(eigen(ThetaX)$values) <= 0) {
    ThetaX <- ThetaX + diag(abs(min(eigen(ThetaX)$values)) + 0.1, p)
  }
  SigX <- solve(ThetaX)
  RX <- cov2cor(SigX)
  ThetaRX <- solve(RX)
  
  ThetaRY <- ThetaRX
  ThetaRY[, 1:(block_n*P_O)] <- -ThetaRX[, 1:(block_n*P_O)]  # 将前block_n个block取反（diag不变）
  # ThetaRY[, 1:(2*P_O)] <- -ThetaRX[, 1:(2*P_O)]  # 将前两个block取反（diag不变）
  # ThetaRY[, 1:P_O] <- -ThetaRX[, 1:P_O]  # 将前两个block取反（diag不变）
  diag(ThetaRY) <- diag(ThetaRX)  
  ThetaRY <- (ThetaRY+t(ThetaRY))/2
  if (min(eigen(ThetaRY)$values) <= 0) {
    ThetaRY <- ThetaRY + diag(abs(min(eigen(ThetaRY)$values)) + 0.1, p)
  }  
  SigY <- solve(ThetaRY)
  RY <- cov2cor(SigY)
  ThetaRY <- solve(RY)
  TDelta <- ThetaRY-ThetaRX   # 对角线为0
  X.list[[1]] <- rmvnorm(nx.vec[1], rep(0, p), sigma=RX)
  Y.list[[1]] <- rmvnorm(ny.vec[1], rep(0, p), sigma=RY)
  # save_matrices_to_excel(list(ThetaX, ThetaY, ThetaY-ThetaX, SigX, SigY, RX, RY), '1_ThetaX, ThetaY, ThetaY-ThetaX, SigX, SigY, RX, RY.xlsx')
  
  RandomMat.list <- vector('list', K)
  {Delta.list[[1]] <- TDelta
  ThetaRX.list[[1]] <- ThetaRX
  ThetaRY.list[[1]] <- ThetaRY 
  RX.list[[1]] <- RX
  RY.list[[1]] <- RY
  SigX.list[[1]] <- SigX
  SigY.list[[1]] <- SigY
  }  # 写进list中
  for( k in 2:(A.size+1)){  # 从2数到A.size+1
    RandomMat <- matrix(rbinom(p^2, size=1, prob=0.01) * runif(p^2, -0.3, 0.3), ncol=p)  # 或者±0.5
    RandomMat[lower.tri(RandomMat, diag = TRUE)] <- 0
    RandomMat <- RandomMat + t(RandomMat)    
    RandomMat.list[[k-1]]<-RandomMat
    #### 这二者需要做个对照试验
    ThetaRX.k <- ThetaRX - RandomMat;  ThetaRY.k <- ThetaRY + RandomMat
    
    # ThetaRX.k <- ThetaRX; ThetaRY.k <- ThetaRY
    # ThetaRX.k[1:(2*P_O), 1:(2*P_O)] <- ThetaRX[1:(2*P_O), 1:(2*P_O)] - RandomMat[1:(2*P_O), 1:(2*P_O)]
    # ThetaRY.k[1:(2*P_O), 1:(2*P_O)] <- ThetaRY[1:(2*P_O), 1:(2*P_O)] + RandomMat[1:(2*P_O), 1:(2*P_O)]
    
    
    if (min(eigen(ThetaRX.k)$values) <= 0) {
      ThetaRX.k <- ThetaRX.k + diag(abs(min(eigen(ThetaRX.k)$values)) + 0.1, p)
    }
    if (min(eigen(ThetaRY.k)$values) <= 0) {
      ThetaRY.k <- ThetaRY.k + diag(abs(min(eigen(ThetaRY.k)$values)) + 0.1, p)
    }
    
    SigX.k <- solve(ThetaRX.k);  SigY.k <- solve(ThetaRY.k)  #

    RX.k <- cov2cor(SigX.k) ;    RY.k <- cov2cor(SigY.k)
    if (min(eigen(RX.k)$values) <= 0) {
      RX.k <- RX.k + diag(abs(min(eigen(RX.k)$values)) + 0.1, p)
    }
    if (min(eigen(RY.k)$values) <= 0) {
      RY.k <- RY.k + diag(abs(min(eigen(RY.k)$values)) + 0.1, p)
    }
    RX.k <- (RX.k+t(RX.k))/2 ; RY.k <- (RY.k+t(RY.k))/2
    ThetaRX.k <- solve(RX.k); ThetaRY.k <- solve(RY.k)
    Delta.k <- ThetaRY.k - ThetaRX.k
    
    X.list[[k]] <- rmvnorm(nx.vec[k], rep(0, p), sigma=RX.k)
    Y.list[[k]] <- rmvnorm(ny.vec[k], rep(0, p), sigma=RY.k)
    Delta.list[[k]] <- Delta.k
    ThetaRX.list[[k]] <- ThetaRX.k
    ThetaRY.list[[k]] <- ThetaRY.k
    RX.list[[k]] <- RX.k
    RY.list[[k]] <- RY.k
    SigX.list[[k]] <- SigX.k
    SigY.list[[k]] <- SigY.k
  }
  
  
  # 这是scale-free结构,用于NonOracle
  # undone
  # 改变数据生成方式
  # 同样用small-world ， 采用3个block，中间block取反
  # 仅用NonOracle画一个ROC和PR，比较变化；
  # 将Delta0916中的初始值替换成Dpmdtl的初始值
  # 将TrueDelta作为DeltaA初始值参与dtl0916的计算，查看结果
  # 随便找个稠密的矩阵作为DeltaA初始值 undone
  # 如果用ΔK(K in range(1,(K+1))进行加权作为DeltaA，试一试
  # 输出OracleDetetct中两次使用dpmdtl.ic值的结果
  # 将检查验证的三折改成随机取50%/50% 参与TargetCV和TargAuxi.CV计算，多进行几次交叉验证
  
  
  
  # 用于NonOracle的graph
  P_NO <- p/3   # NonOracle每个block的维度
  if(A.size>=K){
    NULL
  }else{
    for( k in (A.size+2):(K+1)){
      Graph_NO <- graph.generate(p, graph=graph, m=4, 5)  
      ThetaX_NO <- Graph_NO * sample(c(-1, 1), p * p, replace = TRUE) * runif(p * p, 0.3, 0.5)
      ThetaX_NO[lower.tri(ThetaX_NO, diag = FALSE)] <- 0
      ThetaX_NO <- ThetaX_NO + t(ThetaX_NO)
      if (min(eigen(ThetaX_NO)$values) <= 0) {
        ThetaX_NO <- ThetaX_NO + diag(abs(min(eigen(ThetaX_NO)$values)) + 0.1, p)
      }
      
      SigX_NO <- solve(ThetaX_NO)
      RX_NO <- cov2cor(SigX_NO)
      ThetaRX_NO <- solve(RX_NO)
      
      ThetaRY_NO <- ThetaRX_NO
      ThetaRY_NO[, (2*P_NO+1):p] <- -ThetaRX_NO[, (2*P_NO+1):p]   # 对最后一个block取反
      diag(ThetaRY_NO) <- diag(ThetaRX_NO)
      ThetaRY_NO <- (ThetaRY_NO + t(ThetaRY_NO))/2
      if (min(eigen(ThetaRY_NO)$values) <= 0) {
        ThetaRY_NO <- ThetaRY_NO + diag(abs(min(eigen(ThetaRY_NO)$values)) + 0.1, p)
      }
      SigY_NO <- solve(ThetaRY_NO)   # 对角线都<1,需要cov2cor
      RY_NO <- cov2cor(SigY_NO)
      ThetaRY_NO <- solve(RY_NO)
      
      
      #### 在NonOracle中加入扰动
      RandomMat <- matrix(rbinom(p^2, size=1, prob=0.1) * runif(p^2, -0.4, 0.4), ncol=p)  # 或者±0.5
      RandomMat[lower.tri(RandomMat, diag = TRUE)] <- 0
      RandomMat <- RandomMat + t(RandomMat)    
      RandomMat.list[[k-1]]<-RandomMat
      ThetaRX_NO <- ThetaRX_NO - RandomMat;  ThetaRY_NO <- ThetaRY_NO + RandomMat
      
      
      if (min(eigen(ThetaRX_NO)$values) <= 0) {
        ThetaRX_NO <- ThetaRX_NO + diag(abs(min(eigen(ThetaRX_NO)$values)) + 0.1, p)
      }
      if (min(eigen(ThetaRY_NO)$values) <= 0) {
        ThetaRY_NO <- ThetaRY_NO + diag(abs(min(eigen(ThetaRY_NO)$values)) + 0.1, p)
      }
      SigX_NO <- solve(ThetaX_NO)
      RX_NO <- cov2cor(SigX_NO)
      ThetaRX_NO <- solve(RX_NO)
      
      SigY_NO <- solve(ThetaRY_NO)   # 对角线都<1,需要cov2cor
      RY_NO <- cov2cor(SigY_NO)
      ThetaRY_NO <- solve(RY_NO)
      
      Delta_NO <- ThetaRY_NO - ThetaRX_NO  
      X.list[[k]] <- rmvnorm(nx.vec[k], rep(0, p), sigma=RX_NO)
      Y.list[[k]] <- rmvnorm(ny.vec[k], rep(0, p), sigma=RY_NO)
      Delta.list[[k]] <- Delta_NO
      ThetaRX.list[[k]] <- ThetaRX_NO
      ThetaRY.list[[k]] <- ThetaRY_NO
      RX.list[[k]] <- RX_NO
      RY.list[[k]] <- RY_NO
      SigX.list[[k]] <- SigX_NO
      SigY.list[[k]] <- SigY_NO
    }
  }
  
  original_dir <- getwd()
  folder_name <- paste0("Data_Generations")
  if (!dir.exists(folder_name)) {dir.create(folder_name)}  # 创建文件夹
  setwd(folder_name)
  
  X.list <- round_list_mat(X.list)  # 默认保留4位小数
  Y.list <- round_list_mat(Y.list)
  
  save_matrices_to_excel(Delta.list, 'Delta_DataGen.list.xlsx', T)
  save_matrices_to_excel(ThetaRX.list, 'ThetaRX_DataGen.list.xlsx', T)
  save_matrices_to_excel(ThetaRY.list, 'ThetaRY_DataGen.list.xlsx', T)
  save_matrices_to_excel(RX.list, 'RX_DataGen.list.xlsx', T)
  save_matrices_to_excel(RY.list, 'RY_DataGen.list.xlsx', T)
  save_matrices_to_excel(SigX.list, 'SigX_DataGen.list.xlsx', T)
  save_matrices_to_excel(SigY.list, 'SigY_DataGen.list.xlsx', T)
  save_matrices_to_excel(RandomMat.list, 'Oracle_5RandomMat.list.xlsx', T)
  save_matrices_to_excel(X.list, 'X_list.xlsx', T)
  save_matrices_to_excel(Y.list, 'Y_list.xlsx', T)

  setwd(original_dir)

  list(X.list=X.list, Y.list=Y.list, delta.list=Delta.list, ThetaRX.list=ThetaRX.list, ThetaRY.list=ThetaRY.list,
       RX.list=RX.list, RY.list=RY.list, SigX.list=SigX.list, SigY.list=SigY.list)
}



### 产生K-A.size个NonOracle数据
KAhVaries_DG_0410 <- function(K, A.size, graph, nx.Auxi, ny.Auxi, p){
  # 在函数开头添加参数校验     
  if (length(nx.Auxi) != K || length(ny.Auxi) != K)
    stop("nx.Auxi和ny.Auxi长度必须等于K")
  if (A.size > K) 
    stop("A.size不能超过K")
  X.list <- Y.list<-Delta.list <- ThetaRX.list <- ThetaRY.list <- RX.list <- RY.list <- SigX.list <- SigY.list <- RandomMat.list <- vector('list', K-A.size)
  
  # 用于NonOracle的graph
  P_NO <- p/3   # NonOracle每个block的维度
  if(A.size>=K){
    NULL
  }else{
    for( k in 1:(K-A.size)){
      Graph_NO <- graph.generate(p, graph=graph, m=4, 5)  
      ThetaX_NO <- Graph_NO * sample(c(-1, 1), p * p, replace = TRUE) * runif(p * p, 0.3, 0.5)
      ThetaX_NO[lower.tri(ThetaX_NO, diag = FALSE)] <- 0
      ThetaX_NO <- ThetaX_NO + t(ThetaX_NO)
      if (min(eigen(ThetaX_NO)$values) <= 0) {
        ThetaX_NO <- ThetaX_NO + diag(abs(min(eigen(ThetaX_NO)$values)) + 0.1, p)
      }
      
      SigX_NO <- solve(ThetaX_NO)
      RX_NO <- cov2cor(SigX_NO)
      ThetaRX_NO <- solve(RX_NO)
      
      ThetaRY_NO <- ThetaRX_NO
      ThetaRY_NO[, (2*P_NO+1):p] <- -ThetaRX_NO[, (2*P_NO+1):p]   # 对最后一个block取反
      diag(ThetaRY_NO) <- diag(ThetaRX_NO)
      ThetaRY_NO <- (ThetaRY_NO + t(ThetaRY_NO))/2
      if (min(eigen(ThetaRY_NO)$values) <= 0) {
        ThetaRY_NO <- ThetaRY_NO + diag(abs(min(eigen(ThetaRY_NO)$values)) + 0.1, p)
      }
      SigY_NO <- solve(ThetaRY_NO)   # 对角线都<1,需要cov2cor
      RY_NO <- cov2cor(SigY_NO)
      ThetaRY_NO <- solve(RY_NO)
      
      
      #### 在NonOracle中加入扰动
      RandomMat <- matrix(rbinom(p^2, size=1, prob=0.4) * runif(p^2, -1, 1), ncol=p)  # 或者±0.5
      RandomMat[lower.tri(RandomMat, diag = TRUE)] <- 0
      RandomMat <- RandomMat + t(RandomMat)
      RandomMat.list[[k]]<-RandomMat
      ThetaRX_NO <- ThetaRX_NO - RandomMat;  ThetaRY_NO <- ThetaRY_NO + RandomMat
      
      
      if (min(eigen(ThetaRX_NO)$values) <= 0) {
        ThetaRX_NO <- ThetaRX_NO + diag(abs(min(eigen(ThetaRX_NO)$values)) + 0.1, p)
      }
      if (min(eigen(ThetaRY_NO)$values) <= 0) {
        ThetaRY_NO <- ThetaRY_NO + diag(abs(min(eigen(ThetaRY_NO)$values)) + 0.1, p)
      }
      SigX_NO <- solve(ThetaX_NO)
      RX_NO <- cov2cor(SigX_NO)
      RX_NO <- (RX_NO+t(RX_NO))/2
      ThetaRX_NO <- solve(RX_NO)
      
      SigY_NO <- solve(ThetaRY_NO)   # 对角线都<1,需要cov2cor
      RY_NO <- cov2cor(SigY_NO)
      RY_NO <- (RY_NO+t(RY_NO))/2
      ThetaRY_NO <- solve(RY_NO)
      
      Delta_NO <- ThetaRY_NO - ThetaRX_NO 
      X.list[[k]] <- rmvnorm(nx.Auxi[k], rep(0, p), sigma=RX_NO)
      Y.list[[k]] <- rmvnorm(ny.Auxi[k], rep(0, p), sigma=RY_NO)
      X.list[[k]] <- round(X.list[[k]], 4)
      Y.list[[k]] <- round(Y.list[[k]], 4)
      Delta.list[[k]] <- Delta_NO
      ThetaRX.list[[k]] <- ThetaRX_NO
      ThetaRY.list[[k]] <- ThetaRY_NO
      RX.list[[k]] <- RX_NO
      RY.list[[k]] <- RY_NO
      SigX.list[[k]] <- SigX_NO
      SigY.list[[k]] <- SigY_NO
    }
  }
  
  original_dir <- getwd()
  folder_name <- paste0("AuxiData_KAh = ", A.size)
  if (!dir.exists(folder_name)) {dir.create(folder_name)}  # 创建文件夹
  setwd(folder_name)
  X.list <- round_list_mat(X.list)
  Y.list <- round_list_mat(Y.list)
  
  save_matrices_to_excel(Delta.list, 'Delta_DataGen.list.xlsx', T)
  save_matrices_to_excel(ThetaRX.list, 'ThetaRX_DataGen.list.xlsx', T)
  save_matrices_to_excel(ThetaRY.list, 'ThetaRY_DataGen.list.xlsx', T)
  save_matrices_to_excel(RX.list, 'RX_DataGen.list.xlsx', T)
  save_matrices_to_excel(RY.list, 'RY_DataGen.list.xlsx', T)
  save_matrices_to_excel(SigX.list, 'SigX_DataGen.list.xlsx', T)
  save_matrices_to_excel(SigY.list, 'SigY_DataGen.list.xlsx', T)
  save_matrices_to_excel(RandomMat.list, 'Oracle_5RandomMat.list.xlsx', T)
  save_matrices_to_excel(X.list, 'X_list.xlsx', T)
  save_matrices_to_excel(Y.list, 'Y_list.xlsx', T)
  
  
  
  setwd(original_dir)
  list(X.list=X.list, Y.list=Y.list, delta.list=Delta.list, ThetaRX.list=ThetaRX.list, ThetaRY.list=ThetaRY.list,
       RX.list=RX.list, RY.list=RY.list, SigX.list=SigX.list, SigY.list=SigY.list)
}


