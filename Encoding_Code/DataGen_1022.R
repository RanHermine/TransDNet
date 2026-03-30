
###### Recently ################
# 这个0110のOracleDetet效果好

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
  
  
  # 先根据ThetaX生成ThetaY，然后根据Theta产生Δ，再生成sigXY和RXY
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


  # 这个最终ROC/PR效果好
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
  
  ######### 开始调整 ##########
  if (min(eigen(ThetaX)$values) <= 0) {
    ThetaX <- ThetaX + diag(abs(min(eigen(ThetaX)$values)) + 0.1, p)     # ① Theta正定与否; __Theta一定正定
  }
  # print(min(eigen(ThetaX)$values))  # >0
  ThetaX <- (ThetaX+t(ThetaX))/2
  ThetaY <- (ThetaY+t(ThetaY))/2
  
  SigX <- solve(ThetaX); SigY <- solve(ThetaY)
  if (min(eigen(SigX)$values) <= 0) {
    SigX <- SigX + diag(abs(min(eigen(SigX)$values)) + 0.1, p)     # ① Theta正定与否; __Theta一定正定
  }
  if (min(eigen(SigY)$values) <= 0) {
    SigY <- SigY + diag(abs(min(eigen(SigY)$values)) + 0.1, p)    
  }
  RX <- cov2cor(SigX); RY <- cov2cor(SigY)
  save_matrices_to_excel(list(RX, RY), file_name = "RX和RY.xlsx")  
  
  X <- rmvnorm(nx.vec[1], rep(0, p), sigma=RX)
  Y <- rmvnorm(ny.vec[1], rep(0, p), sigma=RY)
      ## undone能不能先有了ThetaRX和RX之后，再block取反生成ThetaRY和Ry
  ThetaRX <- solve(RX) ; ThetaRY <- solve(RY)
  TDelta <- ThetaRY - ThetaRX
  save_matrices_to_excel(list(ThetaRX, ThetaRY, TDelta), file_name = "ThetaRX+ThetaRY+TDelta.xlsx")  
  
  ThetaX.list <- ThetaY.list <- Delta.list <- SigmaX.list <- SigmaY.list <- RY.list <- RX.list <- ThetaRY.list <- ThetaRX.list <- list()
  {
    SigmaX.list[[1]] <- SigX; SigmaY.list[[1]] <- SigY
    ThetaX.list[[1]] <- ThetaX; ThetaY.list[[1]] <- ThetaY
    RX.list[[1]] <-RX;  RY.list[[1]] <- RY
    ThetaRX.list[[1]] <- ThetaRX; ThetaRY.list[[1]] <- ThetaRY
    Delta.list[[1]] <- TDelta
  } # 传入list
  for(k in 1 : K){
    if(k <= A.size){
      Delta.k <- matrix(rbinom(p^2, size=1, prob=0.15) * runif(p^2, -0.1, 0.1), ncol=p)  # 或者±0.5
    }else{
      Delta.k <-matrix(rbinom(p^2, size=1, prob=0.4) * runif(p^2, -0.1, 0.1), ncol=p)
      # Delta.k <- diag(0.5, p) + matrix(rbinom(p^2, size=1, prob=0.4) * 1, ncol=p) 
    }
    Delta.k <- (Delta.k+t(Delta.k))/2
    diag(Delta.k) <- rep(0,p)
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


# 这个OracleDetetct和ROC/PR效果都不好
Data.Generation_0224 <- function(K, A.size, nx.vec, ny.vec, p, type='Bdiag'){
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
    # ThetaY <- ThetaX
    # ThetaY[,1:p/2] <- -ThetaX[,1:p/2]   # 左侧两个block取反
    # diag(ThetaY) <- diag(ThetaX)        # 主对角线要求不变
    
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
  
  ######### 开始调整 ##########
  # if (min(eigen(ThetaX)$values) <= 0) {
  #   ThetaX <- ThetaX + diag(abs(min(eigen(ThetaX)$values)) + 0.1, p)     # ① Theta正定与否; __Theta一定正定
  # }
  
  SigX <- solve(ThetaX)
  RX <- cov2cor(SigX)
  ThetaRX <- solve(RX)
  RY <- RX
  RY[,1:p/2] <- -RX[,1:p/2]
  diag(RY) <- diag(RX)    
  ThetaRY <- solve(RY)
  TDelta <- ThetaRY-ThetaRX
  # ThetaRY <- ThetaRX <- solve(RX)
  # ThetaRY[,1:p/2] <- -ThetaRX[,1:p/2]
  # diag(ThetaRY) <- diag(ThetaRX)        # 主对角线要求不变
  # RY <- cov2cor(solve(ThetaRY))
  
  # TDelta[abs(TDelta)<0.001] <- 0
  # RX[abs(RX)<0.001] <- 0
  # RY[abs(RY)<0.001] <- 0
  # RY看似对称，实则有E-16数量级细微的差别
  RY <- (RY+t(RY))/2
  save_matrices_to_excel(list(RX, RY),'RX和RY.xlsx')
  save_matrices_to_excel(list(ThetaRX, ThetaRY, TDelta), file_name = "ThetaRX+ThetaRY+TDelta.xlsx")  
  X <- rmvnorm(nx.vec[1], rep(0, p), sigma=RX)
  Y <- rmvnorm(ny.vec[1], rep(0, p), sigma=RY)
  
  ThetaX.list <- ThetaY.list <- Delta.list <- SigmaX.list <- SigmaY.list <- RY.list <- RX.list <- ThetaRY.list <- ThetaRX.list <- list()
  {
    RX.list[[1]] <-RX;  RY.list[[1]] <- RY
    ThetaRX.list[[1]] <- ThetaRX; ThetaRY.list[[1]] <- ThetaRY
    Delta.list[[1]] <- TDelta
  } # 传入list
  for(k in 1 : K){
    if(k <= A.size){
      Delta.k <- matrix(rbinom(p^2, size=1, prob=0.15) * runif(p^2, -0.1, 0.1), ncol=p)  # 或者±0.5
    }else{
      Delta.k <-matrix(rbinom(p^2, size=1, prob=0.4) *runif(p^2, -1, 1), ncol=p)
      # Delta.k <- diag(0.5, p) + matrix(rbinom(p^2, size=1, prob=0.4) * 1, ncol=p)
    }
    Delta.k <- (Delta.k+t(Delta.k))/2
    
    RX.k <- RX - Delta.k;    RY.k <- RY + Delta.k
    diag(RX.k) <- diag(RX);  diag(RY.k) <- diag(RY)
    
    RX.k[abs(RX.k)>1] <- RX.k[abs(RX.k)>1]/2
    RY.k[abs(RY.k)>1] <- RY.k[abs(RY.k)>1]/2
    save_matrices_to_excel(list(RX.k, RX.k - t(RX.k)),'RX.k对称与否.xlsx' )
    save_matrices_to_excel(list(RY.k, RY.k - t(RY.k)),'RY.k对称与否.xlsx' )
    # RX.k <- (diag(1,p) - Delta.k) %*% RX
    # RY.k <- (diag(1,p) + Delta.k) %*% RY
    # RX.k <- solve(ThetaRX - Delta.k)
    # RY.k <- solve(ThetaRY + Delta.k)
    # RX.k <- (RX.k +t(RX.k))/2
    # RY.k <- (RY.k +t(RY.k))/2
    if(min(eigen(RX.k)$values) < 0.05){
      RX.k <- RX.k + diag(0.05 - min(eigen(RX.k)$values), p)
    }
    if(min(eigen(RY.k)$values) < 0.05){
      RY.k <- RY.k + diag(0.05 - min(eigen(RY.k)$values), p)
    }
    # RX.k <- cov2cor(RX.k)
    # RY.k <- cov2cor(RY.k)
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
    # addWorksheet(wb, "SigY")
    # writeData(wb, "SigY", SigY)
    # addWorksheet(wb, "ThetaY")
    # writeData(wb, "ThetaY", ThetaY)
    # addWorksheet(wb, "ThetaX")
    # writeData(wb, "ThetaX", ThetaX)
    saveWorkbook(wb, file = "DataGeneration.xlsx", overwrite = TRUE)
  }  # 将TDelta写进xlsx中
  list(X=X,Y=Y,delta.list=Delta.list)
}






# Suggestions from Prof.Ji
# Oracle结构为small-world, NonOracle为scale-free
# 部分block取反，diag不变
Data.Generation_0225<- function(K, A.size, nx.vec, ny.vec, p){
  pblock <- p/5
  # 这是small-world结构
  # 要求以R而不是Sig参与计算
  Graph <- sample_smallworld(1, pblock, 4, 0.1)  # 4是稠密程度   # undone 非Oracle依旧是small-world， 4改成5或更大
  adj <- as_adjacency_matrix(Graph, sparse = FALSE) + diag(pblock)
  Theta <- adj * sample(c(-1, 1), pblock * pblock, replace = TRUE) * runif(pblock * pblock, 0.2, 0.5)  # 
  Theta <- (Theta + t(Theta))/2
  diag(Theta) <- diag(Theta) + abs(min(eigen(Theta)$values)) + 0.1    # 采用graph.generate函数
  ThetaX <- kronecker(diag(5), Theta)     # 5个block结构不同  8-13行修改，其余不动
  SigX <- solve(ThetaX)
  RX <- cov2cor(SigX)
  
  ThetaY <- ThetaX
  ThetaY[, 1:(2*pblock)] <- -ThetaX[, 1:(2*pblock)]
  diag(ThetaY) <- diag(ThetaX)
  ThetaY <- diag(max(0.1 - min(eigen(ThetaY)$values), 0), p) + ThetaY
  
  SigY <- solve(ThetaY)
  RY <- cov2cor(SigY)
  
  
  X <- rmvnorm(nx.vec[1], rep(0, p), sigma=RX)
  Y <- rmvnorm(ny.vec[1], rep(0, p), sigma=RY)
  ThetaRX <- solve(RX); ThetaRY <- solve(RY)
  TDelta <- ThetaRY-ThetaRX
  
  save_matrices_to_excel(list(ThetaX, ThetaY, ThetaY-ThetaX, SigX, SigY, RX, RY), '1_ThetaX, ThetaY, ThetaY-ThetaX, SigX, SigY, RX, RY.xlsx')
  
  Delta.list <- ThetaRX.list <- ThetaRY.list <- RX.list <- RY.list <- SigX.list <- SigY.list <- vector('list', K+1)
  Delta.list[[1]] <- TDelta
  ThetaRX.list[[1]] <- ThetaRX
  ThetaRY.list[[1]] <- ThetaRY 
  RX.list[[1]] <- RX
  RY.list[[1]] <- RY
  SigX.list[[1]] <- SigX
  SigY.list[[1]] <- SigY
  
  for( k in 2:(A.size+1)){  # 从2数到A.size+1
    RandomMat <- matrix(rbinom(p^2, size=1, prob=0.15) * runif(p^2, -0.1, 0.1), ncol=p)  # 或者±0.5
    RandomMat <- (RandomMat + t(RandomMat))/2
    
    ThetaRX.k <- ThetaRX - RandomMat;  ThetaRY.k <- ThetaRY + RandomMat
    Delta.k <- ThetaRY.k - ThetaRX.k
    
    SigX.k <- solve(ThetaRX.k);  SigY.k <- solve(ThetaRY.k)
    RX.k <- cov2cor(SigX.k) ;    RY.k <- cov2cor(SigY.k)
    X <- rbind(X, rmvnorm(nx.vec[k], rep(0, p), sigma=RX.k))
    Y <- rbind(Y, rmvnorm(ny.vec[k], rep(0, p), sigma=RY.k))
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
  Graph_NO <- sample_pa(pblock, power = 1, directed = FALSE)
  adj_NO <- as_adjacency_matrix(Graph_NO, sparse = FALSE) + diag(pblock)
  Theta_NO <- adj_NO * sample(c(-1, 1), pblock * pblock, replace = TRUE) * runif(pblock * pblock, 0.1, 0.5)
  Theta_NO <- (Theta_NO + t(Theta_NO))/2
  diag(Theta_NO) <- diag(Theta_NO) + abs(min(eigen(Theta_NO)$values)) + 0.1
  ThetaX_NO <- kronecker(diag(5), Theta_NO)
  SigX_NO <- solve(ThetaX_NO)
  RX_NO <- cov2cor(SigX_NO)
  ThetaRX_NO <- solve(RX_NO)
  
  ThetaY_NO <- ThetaX_NO
  ThetaY_NO[, 1:(2*pblock)] <- -ThetaX_NO[, 1:(2*pblock)]
  diag(ThetaY_NO) <- diag(ThetaX_NO)
  ThetaY_NO <- (ThetaY_NO + t(ThetaY_NO))/2   # 只有对称矩阵才不会出现复数特征值
  if (min(eigen(ThetaY)$values) <= 0) {
    print(min(eigen(ThetaY)$values))
    ThetaY <- ThetaY + diag(abs(min(eigen(ThetaY)$values)) + 0.1, p)
  }  # 可以直接替换为下行
  # diag(ThetaY_NO) <- diag(ThetaY_NO) + abs(min(eigen(ThetaY_NO)$values)) + 0.1
  
  SigY_NO <- solve(ThetaY_NO)
  RY_NO <- cov2cor(SigY_NO)  
  ThetaRY_NO <- solve(RY_NO)
  
  TDelta_NO <- ThetaRY_NO - ThetaRX_NO
  # save_matrices_to_excel(list(ThetaX_NO, ThetaY_NO, ThetaY_NO-ThetaX_NO, SigX_NO, SigY_NO, RX_NO, RY_NO), '2_ThetaX, ThetaY, ThetaY-ThetaX, SigX, SigY, RX, RY.xlsx')
  for( k in A.size:K +1){
    RandomMat <- matrix(rbinom(p^2, size=1, prob=0.4) * runif(p^2, -1, 1), ncol=p)  # 或者±0.5，扰动幅度需要控制
    RandomMat <- (RandomMat + t(RandomMat))/2
    ThetaRX_NO.k <- ThetaRX_NO - RandomMat;  ThetaRY_NO.k <- ThetaRY_NO + RandomMat   # 存在E-10级别的不对称
    ThetaRX_NO.k <- (ThetaRX_NO.k+t(ThetaRX_NO.k))/2 ; ThetaRY_NO.k <- (ThetaRY_NO.k+t(ThetaRY_NO.k))/2
    
    Delta_NO.k <- ThetaRY_NO.k - ThetaRX_NO.k  
    
    # min(eigen(ThetaRX/Y_NO.k)$values<0
    if (min(eigen(ThetaRX_NO.k)$values) <= 0) {
      cat('第',k,'个min(eigen(ThetaRX_NO.k)$values = ',min(eigen(ThetaRX_NO.k)$values),'\n')
      ThetaRX_NO.k <- ThetaRX_NO.k + diag(abs(min(eigen(ThetaRX_NO.k)$values)) + 0.1, p)
    }
    if (min(eigen(ThetaRY_NO.k)$values) <= 0) {
      cat('第',k,'个min(eigen(ThetaRY_NO.k)$values = ',min(eigen(ThetaRY_NO.k)$values),'\n')
      ThetaRY_NO.k <- ThetaRY_NO.k + diag(abs(min(eigen(ThetaRY_NO.k)$values)) + 0.1, p)
    }
    SigX_NO.k <- solve(ThetaRX_NO.k);  SigY_NO.k <- solve(ThetaRY_NO.k)
    RX_NO.k <- cov2cor(SigX_NO.k) ;    RY_NO.k <- cov2cor(SigY_NO.k)
    
    X <- rbind(X, rmvnorm(nx.vec[k], rep(0, p), sigma=RX_NO.k))
    Y <- rbind(Y, rmvnorm(ny.vec[k], rep(0, p), sigma=RY_NO.k))
    Delta.list[[k]] <- Delta_NO.k
    ThetaRX.list[[k]] <- ThetaRX_NO.k
    ThetaRY.list[[k]] <- ThetaRY_NO.k
    RX.list[[k]] <- RX_NO.k
    RY.list[[k]] <- RY_NO.k
    SigX.list[[k]] <- SigX_NO.k
    SigY.list[[k]] <- SigY_NO.k
  }
  save_matrices_to_excel(Delta.list, 'Delta_DataGen.list.xlsx', T)
  save_matrices_to_excel(ThetaRX.list, 'ThetaRX_DataGen.list.xlsx', T)
  save_matrices_to_excel(ThetaRY.list, 'ThetaRY_DataGen.list.xlsx', T)
  save_matrices_to_excel(RX.list, 'RX_DataGen.list.xlsx', T)
  save_matrices_to_excel(RY.list, 'RY_DataGen.list.xlsx', T)
  save_matrices_to_excel(SigX.list, 'SigX_DataGen.list.xlsx', T)
  save_matrices_to_excel(SigY.list, 'SigY_DataGen.list.xlsx', T)
  save_matrices_to_excel(list(TDelta, TDelta_NO), 'TDelta & TDelta_NO.xlsx', T)
  
  list(X=X, Y=Y, delta.list=Delta.list, ThetaRX.list=ThetaRX.list, ThetaRY.list=ThetaRY.list,
       RX.list=RX.list, RY.list=RY.list, SigX.list=SigX.list, SigY.list=SigY.list)
}





## =================== DataGen =============================

DataX.Generation.IG_1022 <- function(K, A.size, nx.vec, p, sparse_rate, graph = "scale-free", m = 2) {
  ThetaX.list <-  SigmaX.list <- list()
  
  
  Theta <- graph.generate(p, graph = graph, m = m)
  Random_mat <- matrix(sample(c(-0.4, -0.3, -0.2, 0.2, 0.3, 0.4), p * p, replace = TRUE), p, p)
  Random_mat <- (Random_mat +t(Random_mat ))/2
  
  diag(Random_mat) <- 1
  Theta <- Theta * Random_mat  
  for(j in 1:p){           # 保留前sparse_rate分位数，将比较小的(1-sparse_rate)分位数赋为0
    Theta[,j]<-Theta[,j]*(abs(Theta[,j])>=quantile(abs(Theta[,j]), sparse_rate))
    Theta[j,]<-Theta[j,]*(abs(Theta[j,])>=quantile(abs(Theta[j,]), sparse_rate))
  }
  Theta<-diag(max(0.1-min(eigen(Theta)$values),0),p)+Theta   
  if(det(Theta)<=0){
    cat('Theta 矩阵低秩，无法取逆获得Σ\n')
    stop()
  }
  Sig <- solve(Theta)
  X <- rmvnorm(nx.vec[1], rep(0, p), sigma = Sig)
  
  # ZeroRate <- sum(Theta==0)/(p*p)
  # cat('ThetaX_Targ 中稀疏比例为', ZeroRate, '\n')
  
  maxVal <- max(abs(Sig))
  cat('maxVal = ', maxVal,'\n')
  {
    ThetaX.list[[1]] <- Theta
    SigmaX.list[[1]] <- Sig
    } # 传入list
  
  for (k in 1:K) {
    if (k <= A.size) {
      sparsity <- 0.15
      Delta.out <- matrix(rbinom(p^2, size = 1, prob = sparsity) * runif(p^2, -20/p, 20/p), ncol = p)
      # Delta.out <- matrix(rbinom(p^2, size = 1, prob = sparsity) * 0.5 * maxVal, ncol = p)
    }
    else {
      sparsity <- 0.4
      # 如果maxVal很小，就会导致Non_Oracle集合的偏离幅度反而很小
      Delta.out <- matrix(rbinom(p^2, size = 1, prob = sparsity) * 3 * maxVal , ncol = p)
    }
    
      Sig.k <- (diag(1,p) + Delta.out)%*%Sig
      Sig.k<-(Sig.k+t(Sig.k))/2
      if (min(eigen(Sig.k)$values) < 0.05) {
        Sig.k <- Sig.k + diag(0.1 - min(eigen(Sig.k)$values), p)
      }
      Theta.k <- solve(Sig.k)
      X <- rbind(X, rmvnorm(nx.vec[k + 1], rep(0, p), sigma = Sig.k))
      {
        ThetaX.list[[k+1]] <- Theta.k
        SigmaX.list[[k+1]] <- Sig.k
      } # 传入list
  }
  list(X = X, ThetaX.list = ThetaX.list, SigmaX.list = SigmaX.list )
}


DataY.Generation.HG_1022<- function(ThetaX,K, A.size, ny.vec, p, sparse_rate, graph = "scale-free", m = 2) {
  ThetaY.list<-SigmaY.list<-list()
  
  Theta.CP <- ThetaX  # 对一部分的行列数取反
  Charge <- sample(1:p, size = 0.6 * p)
  Theta.CP[, Charge] <- -Theta.CP[, Charge]
  Theta.CP[Charge,] <- -Theta.CP[Charge,]
  
  Theta.CP <- diag(max(0.1 -  min(eigen(Theta.CP)$values), 0), p) + Theta.CP  # 调整最小特征值
  Sig.CP <- solve(Theta.CP)
  maxVal <- max(abs(Sig.CP))
  
  Y <- rmvnorm(ny.vec[1], rep(0, p), sigma = Sig.CP)
  {
    ThetaY.list[[1]] <- Theta.CP
    SigmaY.list[[1]] <- Sig.CP
  } # 传入list
  for (k in 1:K) {
    if (k <= A.size) {
      sparsity <- 0.15
      Delta.out <- matrix(rbinom(p^2, size = 1, prob = sparsity) * 0.5 * maxVal, ncol = p)
    }
    else {
      sparsity <- 0.4
      Delta.out <- matrix(rbinom(p^2, size = 1, prob = sparsity) * 2 * maxVal , ncol = p)
    }
    
    Sig.k <- (diag(1,p) + Delta.out)%*%Sig.CP
    Sig.k<-(Sig.k+t(Sig.k))/2
    if (min(eigen(Sig.k)$values) < 0.05) {Sig.k <- Sig.k + diag(0.1 - min(eigen(Sig.k)$values), p)}
    Sig.k <- diag(max(0.1 -  min(eigen(Sig.k)$values), 0), p) + Sig.k  # 调整最小特征值
    
    Theta.k <- solve(Sig.k)
    Y <- rbind(Y, rmvnorm(ny.vec[k + 1], rep(0, p), sigma = Sig.k))
    {
      ThetaY.list[[k+1]] <- Theta.k
      SigmaY.list[[k+1]] <- Sig.k
    } # 传入list
  }
  list(Y = Y, ThetaY.list = ThetaY.list, SigmaY.list = SigmaY.list )
}






## =================== Old_Version =============================

#  同时产生X和Y
Data.Generation_1015<- function(K, A.size, n.vec, p, graph = "scale-free", m = 2) {
  ThetaX.list <- ThetaY.list <- delta.list <- SigmaX.list <- SigmaY.list <- list()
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

  
  
  
  Charge1 <- sample(1:p, size = 0.3*p) # 数值相反 
  ThetaY <- ThetaX
  ThetaY[, Charge1] <- -ThetaY[, Charge1]   
  ThetaY[Charge1,] <- -ThetaY[Charge1,]             #   Thetay = solve(Ry)
  Tdelta <- ThetaY - ThetaX # Target阵里，ΘX和ΘY都是相关阵的逆
  cat('ThetaY 的最小特征值是', min(eigen(ThetaY)$values), '\n')

  SigY <- solve(ThetaY)  # Θy正定化，将Σy变成corr后求逆获得Θy，Δ = Θy-Θx（二次计算）
  {ThetaX.list[[1]] <- ThetaX; SigmaX.list[[1]] <- SigX
    ThetaY.list[[1]] <- ThetaY; SigmaY.list[[1]] <- SigY
    delta.list[[1]] <- Tdelta} # 传入list
  
  X <- rmvnorm(n.vec[1], rep(0, p), sigma = SigX)
  Y <- rmvnorm(n.vec[1], rep(0, p), sigma = SigY)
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
      randomMat <- matrix(rbinom(p^2, size = 1, prob = 0.15) * runif(p^2, -0.05, 0.05), ncol = p)    # ② 修改RandomMatrix的扰动比例，将20/p换成0.05；
      # randomMat <- matrix(rbinom(p^2, size = 1, prob = 0.15) * runif(p^2, -20/p, 20/p), ncol = p)   # 根据Δ估计randommat的波动幅度
    }
    else {
      delta.k <- Tdelta
      randomMat <- matrix(rbinom(p^2, size = 1, prob = 0.4) * 3 * MaxVal, ncol = p)  ### 以T_Θ上的最大元素为基准变动40%
    }
    
    diag(randomMat) <- 0
    delta.k <- delta.k + (randomMat + t(randomMat))/2
    
    ThetaX.k <- ThetaX - delta.k/2    # 此时Θxk = solve(Rxk)   # 要求相关矩阵必须严格正定
    ThetaY.k <- ThetaY + delta.k/2
    if (min(eigen(ThetaX.k)$values) < 0.05) {
      ThetaX.k <- ThetaX.k + diag(0.1 - min(eigen(ThetaX.k)$values), p)
    }
    if (min(eigen(ThetaY.k)$values) < 0.05) {
      ThetaY.k <- ThetaY.k + diag(0.1 - min(eigen(ThetaY.k)$values), p)
    }
    delta.k <- ThetaY.k-ThetaX.k    # ④ 设立一个ΔT与ΔK直接相减后的范数h，并设置Thres，进行可迁移与否的初步过滤；
    DeltaDis_h[k] <- norm(Tdelta - delta.k, "F")
    
    SigX.k <- solve(ThetaX.k)
    SigY.k <- solve(ThetaY.k)

    {
      ThetaX.list[[k+1]] <- ThetaX.k
      SigmaX.list[[k+1]] <- SigX.k
      ThetaY.list[[k+1]] <- ThetaY.k
      SigmaY.list[[k+1]] <- SigY.k
      delta.list[[k+1]] <- delta.k
    }  # 传入list
    X <- rbind(X,rmvnorm(n.vec[k+1], rep(0, p), sigma = SigX.k))
    Y <- rbind(Y,rmvnorm(n.vec[k+1], rep(0, p), sigma = SigY.k))
  }
  Tdelta_F <- norm(Tdelta,'F')
  cat('|Tdelta|F = ',Tdelta_F,'\n')
  # cat('DeltaDis_h is ',paste(DeltaDis_h),'\n')
  list(X = X, Y = Y, delta.list = delta.list, ThetaX.list = ThetaX.list, ThetaY.list = ThetaY.list, 
       SigmaX.list =  SigmaX.list, SigmaY.list = SigmaY.list, DeltaDis_h = DeltaDis_h)
}



Data.Generation.IG <- function(K, A.size, n.vec, p, graph = "scale-free", m = 2) {
  ThetaX.list <- ThetaY.list <- delta.list <- SigmaX.list <- SigmaY.list <- list()
  
  
  Theta <- graph.generate(p, graph = graph, m = m)
  # print(diag(Theta))   ####全部是1
  Random_mat <- matrix(sample(c(-0.3, -0.2, -0.4, 0.4, 0.2, 0.3), p * p, replace = TRUE),p,p)
  Random_mat <- (Random_mat +t(Random_mat ))/2
  
  diag(Random_mat) <- 1
  Theta <- Theta * Random_mat  # Theta 大多数元素为0
  Sig <- solve(Theta)
  
  ZeroRate <- sum(Theta==0)
  cat('Theta_Targ 中稀疏比例为', ZeroRate/(p*p), '\n')
  
  X <- rmvnorm(n.vec[1], rep(0, p), sigma = Sig)
  
  for (k in 1:K) {
    if (k <= A.size) {
      sparsity <- 0.15
      Delta.k <- matrix(rbinom(p^2, size = 1, prob = sparsity) * runif(p^2, -20/p, 20/p), ncol = p)
      diag(Delta.k) <- 0
      Delta.k <- (Delta.k + t(Delta.k))/2
      Theta.k <- Theta + Delta.k
      #  保持一定稀疏度
      # for(j in 1:p){
      #   Theta.k[,j]<-Theta.k[,j]*(abs(Theta.k[,j])>=quantile(abs(Theta.k[,j]),0.4))
      #   Theta.k[j,]<-Theta.k[j,]*(abs(Theta.k[j,])>=quantile(abs(Theta.k[j,]),0.4))
      # }
      Sig.k <- solve(Theta.k)
      ThetaA.list[[k]] <- Theta.k
      if (min(eigen(Sig.k)$values) < 0.05) {
        Sig.k <- Sig.k + diag(0.1 - min(eigen(Sig.k)$values), p)
      }
      
      X <- rbind(X, rmvnorm(n.vec[k + 1], rep(0, p), sigma = Sig.k))
    } else {
      sparsity <- 0.3
      # maxVal <- max(abs(Sig))
      Delta.out <- matrix(rbinom(p^2, size = 1, prob = sparsity) * 0.4 , ncol = p)
      diag(Delta.out) <- 0
      Delta.out <- (Delta.out + t(Delta.out))/2
      Theta.k <- Theta + Delta.out
      Sig.k <- solve(Theta.k)
      ThetaA.list[[k]] <- Theta.k
      if (min(eigen(Sig.k)$values) < 0.05) {
        Sig.k <- Sig.k + diag(0.1 - min(eigen(Sig.k)$values), p)
      }
      X <- rbind(X, rmvnorm(n.vec[k + 1], rep(0, p), sigma = Sig.k))
    }
    Omega.vec[k] <- max(colSums(abs(diag(1, p) - Sig.k %*% Theta)))
  }
  list(X = X, Theta0 = Theta, X.test = rmvnorm(ntest, rep(0, p), sigma = Sig), Omega.l1 = max(Omega.vec), ThetaA.list = ThetaA.list)
}

Data.Generation.HG<- function(ThetaX,K, A.size, n.vec, p, graph = "scale-free", m = 2) {
  
  Theta.CP <- ThetaX  # 是对称阵
  Charge <- sample(1:p, size = 0.6 * p)
  Theta.CP[, Charge] <- -Theta.CP[, Charge]
  Theta.CP[Charge,] <- -Theta.CP[Charge, ]
  
  # Theta.CP <- diag(max(0.1 -  min(eigen(Theta.CP)$values), 0), p) + Theta.CP  # 调整最小特征值
  
  Sig <- solve(Theta.CP)
  diag_sd <- sqrt(diag(Sig))  # 提取对角线的标准差
  Sig <- Sig / (diag_sd %*% t(diag_sd))  # 标准化生成相关矩阵
  
  # print(if (is_positive_definite(Sig)) "Sig_Y 是正定矩阵" else "Sig_Y 不是正定矩阵")
  X <- rmvnorm(n.vec[1], rep(0, p), sigma = Sig)
  Omega.vec <- numeric(K); ThetaA.list <- list()
  
  wb <- createWorkbook()
  addWorksheet(wb, sheetName = 'Sigma0')
  writeData(wb, sheet = 'Sigma0', Sig)
  for (k in 1:K) {
    if (k <= A.size) {
      Delta.k <- matrix(rbinom(p^2, size = 1, prob = 0.15) * runif(p^2, -20/p, 20/p), ncol = p)
      diag(Delta.k) <- 0
      Delta.k <- (Delta.k + t(Delta.k))/2
      Theta.k <- Theta.CP + Delta.k
      
      #  保持一定稀疏度
      # for(j in 1:p){
      #   Theta.k[,j]<-Theta.k[,j]*(abs(Theta.k[,j])>=quantile(abs(Theta.k[,j]),0.4))
      #   Theta.k[j,]<-Theta.k[j,]*(abs(Theta.k[j,])>=quantile(abs(Theta.k[j,]),0.4))
      # }
      
      Sig.k <- solve(Theta.k)
      ThetaA.list[[k]] <- Theta.k
      if (min(eigen(Sig.k)$values) < 0.05) {
        Sig.k <- Sig.k + diag(0.1 - min(eigen(Sig.k)$values), p)
      }
      diag_sd <- sqrt(diag(Sig.k))  # 提取对角线的标准差
      Sig.k <- Sig.k / (diag_sd %*% t(diag_sd))  # 标准化生成相关矩阵
      
      addWorksheet(wb, sheetName = paste('Sigma',k))
      writeData(wb, sheet = paste('Sigma',k), Sig.k)
      
      X <- rbind(X, rmvnorm(n.vec[k + 1], rep(0, p), sigma = Sig.k))
    } else {
      Delta.out <- matrix(rbinom(p^2, size = 1, prob = 0.3) * 0.4, ncol = p)
      diag(Delta.out) <- 0
      Delta.out <- (Delta.out + t(Delta.out))/2
      Theta.k <- Theta.CP + Delta.out
      Sig.k <- solve(Theta.k)
      ThetaA.list[[k]] <- Theta.k
      
      if (min(eigen(Sig.k)$values) < 0.05) {
        Sig.k <- Sig.k + diag(0.1 - min(eigen(Sig.k)$values), p)
      }
      diag_sd <- sqrt(diag(Sig.k))  # 提取对角线的标准差
      Sig.k <- Sig.k / (diag_sd %*% t(diag_sd))  # 标准化生成相关矩阵
      
      addWorksheet(wb, sheetName = paste('Sigma',k))
      writeData(wb, sheet = paste('Sigma',k), Sig.k)
      X <- rbind(X, rmvnorm(n.vec[k + 1], rep(0, p), sigma = Sig.k))
    }
    saveWorkbook(wb, file = 'SigmaY.list_True.xlsx', overwrite = TRUE)
    Omega.vec[k] <- max(colSums(abs(diag(1, p) - Sig.k %*% Theta.CP)))
  }
  list(X = X, Theta0 = Theta.CP, X.test = rmvnorm(ntest, rep(0, p), sigma = Sig), Omega.l1 = max(Omega.vec), ThetaA.list = ThetaA.list)
}
