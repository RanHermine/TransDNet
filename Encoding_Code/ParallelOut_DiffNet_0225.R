# 合并两种数据产生方式各自的优点
# 仅修改Data.GenerationのFuncs

Data.Generation_0110<- function(K, A.size, n.vec, p, graph = "scale-free", m = 2) {
  ThetaX.list <- ThetaY.list <- delta.list <- SigmaX.list <- SigmaY.list <- RY.list <- RX.list <- ThetaRY.list <- ThetaRX.list <- list()
  ThetaX <- graph.generate(p, graph = graph, m = m)
  Random_mat <- matrix(sample(c(-0.8, -0.6, -0.4, -0.2,  0.2, 0.4, 0.6, 0.8), p * p, replace = TRUE),p,p)
  Random_mat<- (Random_mat +t(Random_mat ))/2
  # diag(ThetaX) <- 1
  ThetaX <- ThetaX * Random_mat  # ThetaX 大多数元素为0，对角线元素≠0
  
  if (min(eigen(ThetaX)$values) <= 0) {
    ThetaX <- ThetaX + diag(abs(min(eigen(ThetaX)$values)) + 0.1, p)     # ① Theta正定与否; __Theta一定正定
  }
  # ① Theta正定与否；
  # ② 修改RandomMatrix的扰动比例，将20/p换成0.05；
  # ③ 去掉delta.k[,Charge2] <- 0; delta.k[Charge2,] <- 0 这一步，实验结果；
  # ④ 设立一个ΔT与ΔK直接相减后的范数h，并设置Thres，进行可迁移与否的初步过滤；
  # ⑤ 增加Oracle集判断的TDR
  SigX <- solve(ThetaX)  # 变成corr矩阵后求逆，其逆矩阵是Θx，为了6个范数选λ
  RX <- cov2cor(SigX)
  ThetaRX <- solve(RX)
  
  Charge1 <- c(1:(p/m))  # 将第一个block的行列全部取反
  ThetaY <- ThetaX
  ThetaY[ Charge1, Charge1] <- -ThetaY[ Charge1, Charge1]   # 前第一个block的所有列取反
  # ThetaY[Charge1,c((p/m+1):p)] <- -ThetaY[Charge1,c((p/m+1):p)]     # 对前p/m行，在p/m列之后的所有列取反
  diag(ThetaY) <-  diag(ThetaX)
  
  #  此处并未对Thetay进行正定化，过往数据显示 min(eigen(ThetaY)$values) = 0.1 完全不变
  cat('ThetaY 的最小特征值是', min(eigen(ThetaY)$values), '\n')
  
  SigY <- solve(ThetaY)  # Θy正定化，将Σy变成corr后求逆获得Θy，Δ = Θy-Θx（二次计算）
  RY <- cov2cor(SigY)
  ThetaRY <- solve(RY)
  
  Tdelta <- ThetaRY - ThetaRX # Target阵里，ΘX和ΘY都是相关阵的逆
  # print(round(Tdelta,2))
  
  ##################  undone  ########################
  {
    SigmaX.list[[1]] <- SigX; SigmaY.list[[1]] <- SigY
    ThetaX.list[[1]] <- ThetaX; ThetaY.list[[1]] <- ThetaY
    RX.list[[1]] <-RX;  RY.list[[1]] <- RY
    ThetaRX.list[[1]] <- ThetaRX; ThetaRY.list[[1]] <- ThetaRY
    delta.list[[1]] <- Tdelta
  } # 传入list
  
  X <- rmvnorm(n.vec[1], rep(0, p), sigma = RX)
  Y <- rmvnorm(n.vec[1], rep(0, p), sigma = RY)
  MaxVal <- max(abs(ThetaX))
  cat('max(abs(ThetaX)) is', MaxVal, '\n')
  DeltaDis_h <- c()
  for (k in 1:K) {
    if (k <= A.size) {
      sparsity <- 0.3
      Charge2 <- sample(1:p, size =sparsity*p) # 将选中的部分行列的数值设置为0
      
      delta.k <- Tdelta
      # delta.k[,Charge2] <- 0; delta.k[Charge2,] <- 0      # ③ 去掉delta.k[,Charge2] <- 0; delta.k[Charge2,] <- 0 这一步，实验结果；
      
      # 如果将RandomMat加到Σ上
      randomMat <- matrix(rbinom(p^2, size = 1, prob = 0.2) * runif(p^2, -0.5, 0.5), ncol = p)    # ② 修改RandomMatrix的扰动比例，将20/p换成0.05；
      # randomMat <- matrix(rbinom(p^2, size = 1, prob = 0.15) * runif(p^2, -20/p, 20/p), ncol = p)   # 根据Δ估计randommat的波动幅度
    }
    else {
      delta.k <- Tdelta
      randomMat <- matrix(rbinom(p^2, size = 1, prob = 0.4) * 3 * MaxVal, ncol = p)  ### 以T_Θ上的最大元素为基准变动40%
    }
    
    diag(randomMat) <- 0
    delta.k <- delta.k + (randomMat + t(randomMat))/2
    
    ThetaRX.k <- ThetaRX - delta.k/2    # 此时Θxk = solve(Rxk)   # 要求相关矩阵必须严格正定
    ThetaRY.k <- ThetaRY + delta.k/2
    if (min(eigen(ThetaRX.k)$values) < 0.05) {
      ThetaRX.k <- ThetaRX.k + diag(0.1 - min(eigen(ThetaRX.k)$values), p)
    }
    if (min(eigen(ThetaRY.k)$values) < 0.05) {
      ThetaRY.k <- ThetaRY.k + diag(0.1 - min(eigen(ThetaRY.k)$values), p)
    }
    delta.k <- ThetaRY.k-ThetaRX.k    # ④ 设立一个ΔT与ΔK直接相减后的范数h，并设置Thres，进行可迁移与否的初步过滤；
    DeltaDis_h[k] <- norm(Tdelta - delta.k, "F")
    
    
    RX.k <- solve(ThetaRX.k)
    RY.k <- solve(ThetaRY.k)
    {
      ThetaRX.list[[k+1]] <- ThetaRX.k
      RX.list[[k+1]] <- RX.k
      ThetaRY.list[[k+1]] <- ThetaRY.k
      RY.list[[k+1]] <- RY.k
      delta.list[[k+1]] <- delta.k
    }  # 传入list
    X <- rbind(X,rmvnorm(n.vec[k+1], rep(0, p), sigma = RX.k))
    Y <- rbind(Y,rmvnorm(n.vec[k+1], rep(0, p), sigma = RY.k))
  }
  Tdelta_F <- norm(Tdelta,'F')
  cat('|Tdelta|F = ',Tdelta_F,'\n')
  # cat('DeltaDis_h is ',paste(DeltaDis_h),'\n')
  
  for (i in 1:length(delta.list)) {
    delta.list[[i]][abs(delta.list[[i]]) < 0.001] <- 0
  }
  
  save_matrices_to_excel(delta.list,'Data_Gen_delta.list.xlsx')
  {
    Tdelta[abs(Tdelta) < 0.001] <- 0
    ThetaRY[abs(ThetaRY) < 0.001] <- 0
    ThetaRX[abs(ThetaRX) < 0.001] <- 0
    
    wb <- createWorkbook()
    addWorksheet(wb, "X")
    writeData(wb, "X", X)
    addWorksheet(wb, "Y")
    writeData(wb, "Y", Y)
    addWorksheet(wb, "Tdelta")
    writeData(wb, "Tdelta", Tdelta)
    addWorksheet(wb, "ThetaRY")
    writeData(wb, "ThetaRY", ThetaRY)
    addWorksheet(wb, "ThetaRX")
    writeData(wb, "ThetaRX", ThetaRX)
    
    addWorksheet(wb, "RX")
    writeData(wb, "RX", RX)
    addWorksheet(wb, "RY")
    writeData(wb, "RY", RY)
    addWorksheet(wb, "SigX")
    writeData(wb, "SigX", SigX)
    addWorksheet(wb, "SigY")
    writeData(wb, "SigY", SigY)
    addWorksheet(wb, "ThetaY")
    writeData(wb, "ThetaY", ThetaY)
    addWorksheet(wb, "ThetaX")
    writeData(wb, "ThetaX", ThetaX)
    saveWorkbook(wb, file = "Tdelta_And_ThetaR.xlsx", overwrite = TRUE)
  }  # 将Tdelta写进xlsx中
  # save_matrices_to_excel(ThetaX.list,'Data_Gen_delta.list')
  list(X = X, Y = Y, delta.list = delta.list, ThetaX.list = ThetaX.list, ThetaY.list = ThetaY.list, 
       SigmaX.list =  SigmaX.list, SigmaY.list = SigmaY.list, DeltaDis_h = DeltaDis_h)
}



# 0218 目前能够使用的只有Bdiag形式的数据
Data.Generation_0218 <- function(K, A.size, nx.vec, ny.vec, p, type='Bdiag'){
  # Target samples
  # type = 'Toep'; 'Bdiag'; 'scale-free'; 'small-world'; 'Rand'
  if(type == 'Toep'){
    ThetaX <- toeplitz(0.6^(0:(p-1)))
    ThetaX[which(abs(ThetaX) <= 0.05, arr.ind=T)] <- 0
    ThetaY <- ThetaX
    ThetaY[(p/2+1):p, ] <-  -ThetaX[(p/2+1):p, ]    # 对第一第三象限的两个block取反，主对角线元素不变，非零元素值可能少一些
    ThetaY[, (p/2+1):p] <-  -ThetaY[, (p/2+1):p]   # 注意这里右边是-ThetaY[, (p/2+1):p]
    
  }else if(type == 'Bdiag'){   # 要求p是4的倍数
    ThetaX <- kronecker(diag(p/4), toeplitz(c(1, 0.75, 0.5, 0.25)))     # 是左上到右下的四个矩阵
    ThetaY <- ThetaX
    ThetaY[,1:p/2] <- -ThetaX[,1:p/2]   # 左侧两个block取反
    diag(ThetaY) <- diag(ThetaX)        # 主对角线要求不变
    
  }else if(type == 'scale-free'){
    Graph <- sample_pa(p, power = 1, directed = FALSE)
    adj <- as_adjacency_matrix(Graph, sparse = FALSE) + diag(p)
    ThetaX <- adj * sample(c(-1, 1), p * p, replace = TRUE) * runif(p * p, 0.1, 0.5)
    ThetaX <- (ThetaX + t(ThetaX))/2
    diag(ThetaX) <- diag(ThetaX) + abs(min(eigen(ThetaX)$values)) + 0.1
    ThetaY <- ThetaX
    ThetaY[(p/2+1):p, ] <-  -ThetaX[(p/2+1):p, ]    # 对第一第三象限的两个block取反，主对角线元素不变，非零元素值可能少一些
    ThetaY[, (p/2+1):p] <-  -ThetaY[, (p/2+1):p]   # 注意这里右边是-ThetaY[, (p/2+1):p]
  }else if(type == 'small-world'){
    Graph <- sample_smallworld(1, p, 4, 0.1)
    adj <- as_adjacency_matrix(Graph, sparse = FALSE) + diag(p)
    ThetaX <- adj * sample(c(-1, 1), p * p, replace = TRUE) * runif(p * p, 0.1, 0.5)
    ThetaX <- (ThetaX + t(ThetaX))/2
    diag(ThetaX) <- diag(ThetaX) + abs(min(eigen(ThetaX)$values)) + 0.1
    ThetaY <- ThetaX
    ThetaY[1:p/2,] <- -ThetaX[1:p/2,]
    ThetaY[,(1+p/2):p] <- -ThetaY[,(1+p/2):p]     # 对第二第四象限值元素取反
    diag(ThetaY) <- diag(ThetaX)
  }else{
    Theta <- diag(1, p) + matrix(runif(p^2, 0, 0.8), ncol=p, nrow=p)
    Theta <- (Theta + t(Theta))/2
    for(j in 1:p){
      for(l in 1:p){
        Theta[j,l] <- Theta[j,l]/sqrt(abs(j-l) + 1)
      }
    }
    for(j in 1:p){
      Theta[,j] <- Theta[,j] * (abs(Theta[,j]) >= quantile(abs(Theta[,j]), 1-s/p))
      Theta[j,] <- Theta[j,] * (abs(Theta[j,]) >= quantile(abs(Theta[j,]), 1-s/p))
    }
    Theta <- diag(max(0.1 - min(eigen(Theta)$values), 0), p) + Theta
    
    ThetaY <- ThetaX <- Theta
    ThetaY[1:p/2,] <- -ThetaX[1:p/2,]
    ThetaY[,(1+p/2):p] <- -ThetaY[,(1+p/2):p]     # 对第二第四象限值元素取反
    diag(ThetaY) <- diag(ThetaX)
  }
  
  
  
  # 开始调整Theta和Sig
  if (min(eigen(ThetaX)$values) <= 0) {
    ThetaX <- ThetaX + diag(abs(min(eigen(ThetaX)$values)) + 0.1, p)     # ① Theta正定与否; __Theta一定正定
  }
  ThetaX <- (ThetaX+t(ThetaX))/2
  ThetaY <- (ThetaY+t(ThetaY))/2
  
  SigX <- solve(ThetaX); SigY <- solve(ThetaY)
  SigX <- (SigX+t(SigX))/2;  SigY <- (SigY+t(SigY))/2
  if (min(eigen(SigX)$values) <= 0) {
    SigX <- SigX + diag(abs(min(eigen(SigX)$values)) + 0.1, p)     # ① Theta正定与否; __Theta一定正定
  }
  if (min(eigen(SigY)$values) <= 0) {
    SigY <- SigY + diag(abs(min(eigen(SigY)$values)) + 0.1, p)     # ① Theta正定与否; __Theta一定正定
  }
  RX <- cov2cor(SigX); RY <- cov2cor(SigY)
  RX <- (RX+t(RX))/2;  RY <- (RY+t(RY))/2
  X <- rmvnorm(nx.vec[1], rep(0, p), sigma=RX)
  Y <- rmvnorm(ny.vec[1], rep(0, p), sigma=RY)
  
  ThetaRX <- solve(RX) ; ThetaRY <- solve(RY)
  TDelta <- ThetaRY - ThetaRX
  ThetaX.list <- ThetaY.list <- Delta.list <- SigmaX.list <- SigmaY.list <- RY.list <- RX.list <- ThetaRY.list <- ThetaRX.list <- list()
  {
    SigmaX.list[[1]] <- SigX; SigmaY.list[[1]] <- SigY
    ThetaX.list[[1]] <- ThetaX; ThetaY.list[[1]] <- ThetaY
    RX.list[[1]] <-RX;  RY.list[[1]] <- RY
    ThetaRX.list[[1]] <- ThetaRX; ThetaRY.list[[1]] <- ThetaRY
    Delta.list[[1]] <- TDelta
  } # 传入list
  for(k in 1 : K){
    current_seed <- .Random.seed
    set.seed(k)
    if(k <= A.size){
      Delta.k <- matrix(rbinom(p^2, size=1, prob=0.15) * runif(p^2, -0.1, 0.1), ncol=p)  # 或者±0.5
    }else{
      Delta.k <-matrix(rbinom(p^2, size=1, prob=0.4) * 2, ncol=p)
      # Delta.k <- diag(0.5, p) + matrix(rbinom(p^2, size=1, prob=0.4) * 1, ncol=p)
    }
    .Random.seed <- current_seed
    Delta.K <- (Delta.k+t(Delta.k))/2
    # RX.k <- (diag(1,p) - Delta.k) %*% RX
    # RY.k <- (diag(1,p) + Delta.k) %*% RY
    RX.k <- solve(ThetaRX - Delta.k)
    RY.k <- solve(ThetaRY + Delta.k)
    RX.k <- (RX.k +t(RX.k))/2
    RY.k <- (RY.k +t(RY.k))/2
    if(min(eigen(RX.k)$values) < 0.05){
      RX.k <- RX.k + diag(0.05 - min(eigen(RX.k)$values), p)
    }
    if(min(eigen(RY.k)$values) < 0.05){
      RY.k <- RY.k + diag(0.05 - min(eigen(RY.k)$values), p)
    }
    RX.k <- cov2cor(RX.k)
    RY.k <- cov2cor(RY.k)
    if(any(abs(RX.k) > 1)) { print('需要调整') }
    if(any(abs(RY.k) > 1)) { print('需要调整') }
    
    {
      # ThetaRX.list[[k+1]] <- ThetaRX.k
      RX.list[[k+1]] <- RX.k
      # ThetaRY.list[[k+1]] <- ThetaRY.k
      RY.list[[k+1]] <- RY.k
      Delta.list[[k+1]] <- Delta.k
    }  # 传入list
    
    X <- rbind(X, rmvnorm(nx.vec[k+1], rep(0, p), sigma=RX.k))
    Y <- rbind(Y, rmvnorm(ny.vec[k+1], rep(0, p), sigma=RY.k))
  }
  for (i in 1:length(Delta.list)) {
    Delta.list[[i]][abs(Delta.list[[i]]) < 0.001] <- 0
  }
  save_matrices_to_excel(Delta.list,'Data_Gen_Delta.list.xlsx')
  {
    TDelta[abs(TDelta) < 0.001] <- 0
    ThetaRY[abs(ThetaRY) < 0.001] <- 0
    ThetaRX[abs(ThetaRX) < 0.001] <- 0
    
    wb <- createWorkbook()
    addWorksheet(wb, "X")
    writeData(wb, "X", X)
    addWorksheet(wb, "Y")
    writeData(wb, "Y", Y)
    addWorksheet(wb, "TDelta")
    writeData(wb, "TDelta", TDelta)
    addWorksheet(wb, "ThetaRY")
    writeData(wb, "ThetaRY", ThetaRY)
    addWorksheet(wb, "ThetaRX")
    writeData(wb, "ThetaRX", ThetaRX)
    
    addWorksheet(wb, "RX")
    writeData(wb, "RX", RX)
    addWorksheet(wb, "RY")
    writeData(wb, "RY", RY)
    addWorksheet(wb, "SigX")
    writeData(wb, "SigX", SigX)
    addWorksheet(wb, "SigY")
    writeData(wb, "SigY", SigY)
    addWorksheet(wb, "ThetaY")
    writeData(wb, "ThetaY", ThetaY)
    addWorksheet(wb, "ThetaX")
    writeData(wb, "ThetaX", ThetaX)
    saveWorkbook(wb, file = "TDelta_And_ThetaR.xlsx", overwrite = TRUE)
  }  # 将TDelta写进xlsx中
  list(X=X,Y=Y,delta.list=Delta.list)
}



