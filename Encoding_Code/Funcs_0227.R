

TargCV_Dpmdtl_0227 <- function(X, Y, tuning, correlation, norm ='max',cl,lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                                        rho=NULL,shrink=NULL,prec=0.001){
  folds <- list()   # 第一个fold使用全部数据
  folds[[1]] <- list(X_train = X, Y_train = Y, X_test = X, Y_test = Y)
  
  for (i in 2:4) {
    trainIdx_X <- sample(nrow(X), size = ceiling(nrow(X) * 0.5))  # 随机选择50%的行作为训练集
    trainIdx_Y <- sample(nrow(Y), size = ceiling(nrow(Y) * 0.5))  # 随机选择50%的行作为训练集
    X_train <- X[trainIdx_X, , drop = FALSE]
    Y_train <- Y[trainIdx_Y, , drop = FALSE]
    X_test <- X[-trainIdx_X, , drop = FALSE]  # 剩下的一半数据
    Y_test <- Y[-trainIdx_Y, , drop = FALSE]
    folds[[i]] <- list(X_train = X_train, Y_train = Y_train, X_test = X_test, Y_test = Y_test)
  }

Norms <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
Norm_idx <- match(norm, Norms)
log_file <- 'CV_3Folds_TargOnly.txt'
write("", log_file)

loss_values <- foreach(i = 1:4, .combine = c) %dopar% {
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
  fold <- folds[[i]]
  X_train <- fold$X_train
  Y_train <- fold$Y_train
  X_test <- fold$X_test
  Y_test <- fold$Y_test
  if(correlation){
    SigmaY_test <- cor(Y_test)
    SigmaX_test <- cor(X_test)
  }
  else{
    SigmaY_test <- cov(Y_test)
    SigmaX_test <- cov(X_test)
  }
  
  nx_test <- nrow(fold$X_test)   
  ny_test <- nrow(fold$Y_test)  
  # 调用 Dpmdtl 函数进行模拟
  

  
  result.cv <- Dpmdtl(X_train, Y_train,lambda=lambda,nlambda=nlambda,lambda.min.ratio=lambda.min.ratio,
                      rho=rho,shrink=shrink,prec=prec, correlation = correlation, tuning = tuning)
  ret <- result.cv$Dpmdtl
  opt_TL <-result.cv$opt
  DeltaDetect <-ret[[opt_TL[Norm_idx]]]   # 此处要选取Δ是用[[4]]还是保持Norm='max'
  loss_matvalue <- loss(DeltaDetect,SigmaX_test, SigmaY_test)  # 返回的是6_norm_vec
  
  cat(sprintf("Iteration %d: opt_TL = %s\n", i, toString(opt_TL)), file = log_file, append = TRUE)
  cat(paste("本次使用的是", norm, "范数，即", opt_TL[Norm_idx],'\n'), file = log_file, append = TRUE)
  
  valueloss_SpecNorm <- value_loss(DeltaDetect, SigmaX = SigmaX_test, SigmaY = SigmaY_test)
  loss_matvalue <- c(loss_matvalue, valueloss_SpecNorm)  # length(vec)=7
  aic_val <- dpmdtl.ic_minvalue(SigmaX_test,SigmaY_test,ret,nrow(X_train)+nrow(Y_train),2)
  result_list <- list(
    loss_matvalue = round(loss_matvalue,7),
    aic_val = round(aic_val,7)
  )
  
  if (i == 1) {      # 如果是第一折，添加额外字段
    result_list$delta = DeltaDetect   
    result_list$Dpmdtl = ret  # Target一整个代入Dtrace用于计算loss
    result_list$lambda = result.cv$lambda
  }
  if(F){
    log <- file(paste0("logfile_", i, ".txt"), open = "a")
    writeLines('-这里没有问题-', log)
    close(log)
  }  # 检查是否存在问题
  
  return(list(result_list))
}
return(loss_values)
}










#################### 0304 #####################
AuxiCV_Matloss_0304 <- function(X.list, Y.list, nx.vec, ny.vec,K,deltaTarg, Sparsity_Diff, CDeltaA, CMNO, rho,lam2 = NULL, j, correlation, 
                                tuning = 'aic', lambda =NULL, nlambda = 10,
                                lambda.min.ratio = NULL,shrink=NULL,prec=0.001){
  #  j>=2
  X.Targ <- X.list[[1]];   Y.Targ <- Y.list[[1]]
  folds <- list()
  for (i in 1:3) {
    trainIdx_X <- sample(nrow(X.Targ), size = ceiling(nrow(X.Targ) * 0.5))  # 随机选择50%的行作为训练集
    trainIdx_Y <- sample(nrow(Y.Targ), size = ceiling(nrow(Y.Targ) * 0.5))  # 随机选择50%的行作为训练集
    X_train <- X.Targ[trainIdx_X, , drop = FALSE]
    Y_train <- Y.Targ[trainIdx_Y, , drop = FALSE]
    X_test <- X.Targ[-trainIdx_X, , drop = FALSE]
    Y_test <- Y.Targ[-trainIdx_Y, , drop = FALSE]
    folds[[i]] <- list(X_train = X_train, Y_train = Y_train, X_test = X_test, Y_test = Y_test)
  }
  
  top_idx <- order(Sparsity_Diff)[1:j]   # 取前j个，j∈[1,K] 
  Auxi_X <- X.list[-1][top_idx]    # 只有Auxi集合，并进行排序
  Auxi_Y <- Y.list[-1][top_idx]
  
  loss_values <- aic_val_A.list <- aic_val_TL.list <-  DeltaA_Est.list <- vector('list', 3)
  for (i in 1:3) {
    fold <- folds[[i]]
    if(correlation){               # cor(X)获得的是列与列之间的相关矩阵
      SigmaX.list <- c(list(cor(fold$X_train)), lapply(Auxi_X, cor))
      SigmaY.list <- c(list(cor(fold$Y_train)), lapply(Auxi_Y, cor))
      SigmaX_test <- cor(fold$X_test)
      SigmaY_test <- cor(fold$Y_test)
    }else{
      SigmaX.list <- c(list(cov(fold$X_train)), lapply(Auxi_X, cov))
      SigmaY.list <- c(list(cov(fold$Y_train)), lapply(Auxi_Y, cov))
      SigmaX_test <- cov(fold$X_test)
      SigmaY_test <- cov(fold$Y_test)
    }
    
    nx.vec[1] <- nrow(fold$X_train)
    ny.vec[1] <- nrow(fold$Y_train)
    nx_test <- nrow(fold$X_test)
    ny_test <- nrow(fold$Y_test)
    
    # 1/2Targ数据集和1个Auxi数据集应该先加权代入Dtrace获得ΔA_ret，然后在10个ΔA周围各找一个Δ，获得10个Δ
    Dts_TargAuxiCV <- Delta_SigWgt(SigmaX.list=SigmaX.list, SigmaY.list=SigmaY.list, nx.vec=nx.vec[c(1,top_idx+1)], ny.vec=ny.vec[c(1,top_idx+1)],
                                   tuning=tuning, wgt.mtd.idx = 1, rho=rho, lambda = NULL, nlambda = 10,
                                   lambda.min.ratio = 0.04,shrink=1.5, prec=0.01, CDeltaA = CDeltaA)     # 需要事先输出10个λ的范围
    aic_val_A <- dpmdtl.ic_minvalue(Dts_TargAuxiCV$SigmaX.A.wgt, Dts_TargAuxiCV$SigmaY.A.wgt, Dts_TargAuxiCV$DiffNet.ret.list, nrow(fold$X_train)+nrow(fold$Y_train), 2)
    aic_val_A.list[[i]] <- round(aic_val_A, 7)
    #### Undone #########    # 对每一个ΔA，旁边各找一个Δ
    DeltaA_ret <- Dts_TargAuxiCV$DiffNet.ret.list
    
    DeltaTL.list <- vector('list',length(DeltaA_ret))
    for(u in 1:length(DeltaA_ret)){   # 获得10个Δ
      DeltaA_Est <- DeltaA_ret[[u]]
      Oracle_Auxi_Otc <- Dpmdtl_0304(SigmaX=SigmaX.list[[1]], SigmaY=SigmaY.list[[1]], nsum = nx.vec[1]+ny.vec[1],   # nsum = n1+n0
                                     lambda=NULL,nlambda=5,lambda.min.ratio=0.3, rho=rho,shrink=1.5,prec=0.005,tuning=tuning, Cmax=CMNO, DeltaA_Est=DeltaA_Est)
      DeltaTL.list[[u]] <- Oracle_Auxi_Otc$Dpmdtl[[4]]   #以max范数选一个ΔA附近的Δ
    }     
    bias.list <- Map(function(x, y) x - y, DeltaTL.list, DeltaA_ret)
    DeltaDetect <-DeltaTL.list[[4]]    # 第4个ΔA附近的Δ
    
    if(T){
      log_file <- file(paste0('OracDetect_', j,"_logfile.txt"), open = "a")
      writeLines(paste('这是第',j,'个辅助集下的第',i,'次计算'), log_file)
      writeLines(paste('correlation = ', correlation), log_file)
      writeLines('top_idx = ', log_file)
      writeLines(paste(as.vector(top_idx),collapse = "   "), log_file)
      
      writeLines(paste('选取DeltaA_Est阶段,lambda='), log_file)
      writeLines(paste(as.vector(Dts_TargAuxiCV$lam2.list),collapse = "   "), log_file)
      writeLines('--------------------', log_file)
      writeLines(paste('根据DeltaA_Est选取DeltaTL阶段,lambda='), log_file)
      writeLines(paste(as.vector(Oracle_Auxi_Otc$lambda),collapse = "   "), log_file)
      close(log_file)
    } # 记录参数
    
    # 现在将DeltaTL代入loss函数，两折3次取平均
    loss_CV <- loss(DeltaDetect,SigmaX_test, SigmaY_test)  # 返回的是6_norm_vec
    valueloss_SpecNorm <- value_loss(DeltaDetect, SigmaX = SigmaX_test, SigmaY = SigmaY_test)
    loss_CV <- c(loss_CV, valueloss_SpecNorm)
    
    # 用test数据得出一个Δ_test,获取Δ和Δ_test的Acc，放入lossNorm
    result_test <- Dpmdtl(X1= fold$X_test, X0=fold$Y_test, lambda=NULL, nlambda=10,lambda.min.ratio=NULL,
                          rho=rho,shrink=NULL,prec=0.001, correlation=correlation, tuning= tuning)
    delta_test <- result_test$Dpmdtl[[4]]   # 也是采用第4个Δ_test，稀疏度会比较相近
    delta_test_01 <- (abs(delta_test)>1e-3)*1L
    DeltaDetect_01 <- (abs(DeltaDetect)>1e-3)*1L
    deltaTarg_01 <- (abs(deltaTarg)>1e-3)*1L
    
    DiffMat_test <- delta_test_01 - DeltaDetect_01
    Accuracy_test <- sum(DiffMat_test==0)/(nrow(DiffMat_test)*ncol(DiffMat_test))    # (TP+TN)/All_Elements
    DiffMat_Targ <- deltaTarg_01 - DeltaDetect_01
    Accuracy_Targ <- sum(DiffMat_Targ==0)/(nrow(DiffMat_Targ)*ncol(DiffMat_Targ))
    loss_CV <- c(loss_CV, Accuracy_test, Accuracy_Targ)
    
    
    if(T){
      log_file <- file(paste0('OracDetect_', j, "_logfile.txt"), open = "a")
      writeLines(paste('这是第', j,'个辅助集下的第',i,'次计算获得的ΔTL的6_norms + valueloss'), log_file)
      writeLines(paste(loss_CV,collapse = ' '), log_file)
      writeLines(paste('loss_val=', valueloss_SpecNorm), log_file)
      writeLines(paste('Accuracy_Targ=',Accuracy_Targ), log_file)
      writeLines(paste('Accuracy_test=',Accuracy_test), log_file)
      writeLines('--------------------------------------------------------------------------------------', log_file)
      close(log_file)
    }  # 判断代码是否有问题
    if(F){
      log <- file(paste0("ErrorDetect", j, ".txt"), open = "a")
      writeLines('-这里没有问题-', log)
      close(log)
    }  # 检查是否存在问题
    
    loss_values[[i]] <- loss_CV <- round(loss_CV, 7)  #  保留6位小数
    aic_val_TL <- dpmdtl.ic_minvalue(SigmaX_test,SigmaY_test, DeltaTL.list, nrow(X_train)+nrow(Y_train),2)
    aic_val_TL.list[[i]] <- round(aic_val_TL, 7)
    {
      original_dir <- getwd()
      folder_name <- paste0("DiffNet_logfile_", j)
      if (!dir.exists(folder_name)) {
        dir.create(folder_name)  
      }
      setwd(folder_name)
      save_matrices_to_excel(DeltaA_ret, paste0('DeltaA_ret_', j, '_', i, '.xlsx'))
      save_matrices_to_excel(DeltaTL.list, paste0('DeltaTL.list_', j, '_', i, '.xlsx'))
      save_matrices_to_excel(bias.list, paste0('OracleDetect_bias.list_',j, '_', i, ".xlsx"),T)
      save_matrices_to_excel(list(delta_test_01, deltaTarg_01,DiffMat_test,DiffMat_Targ),paste('01_Mat_',j, '_', i,'.xlsx'))
      setwd(original_dir)
    }   # 创建文件夹放置DeltaARet.list和DeltaTL.list
  }    # 三折交叉验证结束
  
  loss_values_df <- data.frame(do.call(rbind, loss_values))  # 将含有K个vec的loss_values变为dataframe
  aic_val_A_df <- data.frame(do.call(rbind, aic_val_A.list))
  aic_val_TL_df <- data.frame(do.call(rbind, aic_val_TL.list))
  colnames(loss_values_df) <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'valueloss','Acc_DTest','Acc_DTarg')
  colnames(aic_val_A_df) <- colnames(aic_val_TL_df) <- c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
  
  if(T){
    log_file <- file(paste0('OracDetect_', j, "_logfile.txt"), open = "a")
    loss_values_structure <- capture.output(str(loss_values_df))
    write.table(loss_values_df, log_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
    write.table(aic_val_A_df, log_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
    write.table(aic_val_TL_df, log_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
    close(log_file)
  }  # 判断代码是否有问题
  
  calculate_mean <- function(data_list, index) {
    mean_values <- Reduce(`+`, data_list) / length(data_list)  # 计算均值
    c(index, mean_values)  # 添加索引
  }
  # j即第j个集合，第j个辅助集, 有索引
  loss_values_Mean <- calculate_mean(loss_values, j)
  aic_val_TL_Mean <- calculate_mean(aic_val_TL.list, j)
  aic_val_A_Mean <- calculate_mean(aic_val_A.list, j)
  return(list(list(loss_values_Mean=loss_values_Mean, aic_val_A_Mean = aic_val_A_Mean, aic_val_TL_Mean=aic_val_TL_Mean)))   # 返回的是一个长度为8的vec，(index, 6_norms_vec, valuelossMean)
}




Dpmdtl_0304<- function(SigmaX, SigmaY, nsum = NULL,   # nsum = n1+n0
                          lambda=NULL,nlambda=5,lambda.min.ratio=NULL,
                          rho=NULL,shrink=NULL,prec=0.001,
                          tuning=c("bic","aic","none","nbic"), Cmax, DeltaA_Est,retname = '1'){
  ## ==========================================================
  ## calculate covariance matrices, calculate lambdas, etc
  ## ==========================================================
  if(ncol(SigmaX)!=ncol(SigmaY))
  {
    cat("SigmaX and SigmaY need to have the same number of columns.\n");
    return(NULL);
  }
  ## the number of parameters is p(p+1)/2
  p <- ncol(SigmaX); 
  # SigmaX和SigmaY实质都是相关矩阵
  e <- SigmaY-SigmaX;  
  if (any(is.na(e)) || any(is.infinite(e))) {
    stop("Matrix e contains NA or infinite values.")
  }
  if(!is.null(lambda)){ nlambda <- length(lambda); }
  if(is.null(lambda)){
    if(is.null(lambda.min.ratio)){ lambda.min.ratio <- 0.04; }
    lambda.max <- Cmax*max(abs(e));
    lambda.min <- lambda.min.ratio*lambda.max;
    lambda <- exp(seq(log(lambda.max),log(lambda.min),
                      length=nlambda));
  }
  if(is.null(rho)){ rho <- 1; }
  if(is.null(shrink)){ shrink <- 1.5; }  
  lambda <- lambda - shrink*prec;
  # cat('选取DeltaA_Est阶段,lambda=',paste(lambda,collapse = ',','\n'))
  ret = vector("list", nlambda);
  
  for(i in 1:nlambda){
    ret[[i]] <- matrix(NA,nrow=p,ncol=p);
    ret[[i]]<- L1_dts_0304(SigmaX,SigmaY,rho,lambda[i], DeltaA_Est);
    ret[[i]]<- ret[[i]]+ DeltaA_Est

  }
  save_matrices_to_excel( ret, file_name = paste("ret","_", retname, ".xlsx"), Round = FALSE)
  
  ## ==============================================================
  ## run tuning
  ## ==============================================================
  opt <- switch(tuning[1], ## default is "none"
                none=NA,
                aic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2),
                bic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,log(nsum)),
                nbic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2*log(nsum)/(nsum)))
  
  if(!is.na(opt[1])){ names(opt) <- c("max","1","L1","sp","F","nc"); }
  return(list(Dpmdtl=ret,lambda=as.numeric(lambda),nlambda=nlambda, opt=opt, SigmaX = SigmaX, SigmaY = SigmaY));
  
}




L1_dts_0304 <- function(SigmaX,SigmaY,rho,lambda, DeltaA_Est){
  Encoding_Code_path <- Sys.getenv('Encoding_Code_path')
  
  # ParallelOut_DiffNet_0314.R和ParallelOut_DiffNet_0327.R的区别
  # dyn.load("C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/My_SrC/dtl250304/dtl250304.dll")  # 这个是已经修改后的L1_dts，λ|δ3|
  # dyn.load(file.path(dirname(Encoding_Code_path), "My_SrC", "dtl250304", "dtl250304.dll"))
  dyn.load(file.path(dirname(Encoding_Code_path), "My_SrC", "dtl250304", "libdtl250304.so"))
  
  # dyn.load("/home/chenran/Encoding_Code/dtl/libdtl250304.so")  # 这个是已经修改后的L1_dts，λ|δ3|
  # dyn.load("C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/My_SrC/dtl250327/dtl250327.dll")  # λ|Δ3+δ3|
  Delta0<-solve(SigmaY+diag(nrow(SigmaY)))-solve(SigmaX+diag(nrow(SigmaX)))-DeltaA_Est
  ##Lambda0<-Delta0
  ##Delta0<-diag(nrow(SigmaX))
  Lambda0<-matrix(1,nrow(SigmaX),ncol(SigmaX))
  tol = 1e-3
  p = dim(Delta0)[1]
  k = 0
  M1 = eigen(SigmaX)
  M2 = eigen(SigmaY)
  Ux = M1$vectors
  Dx = M1$values
  Uy = M2$vectors
  Dy = M2$values
  C1 = matrix(0,p,p)
  C2 = matrix(0,p,p)
  for (i in 1:p){
    for (j in 1:p){
      C1[i,j] = 1/(Dy[i]*Dx[j]+2*rho)
      C2[i,j] = 1/(Dy[j]*Dx[i]+2*rho)
    }
  }
  Delta1 = Delta0
  Delta2 = Delta0
  Delta3 = Delta0
  Lambda1 = Lambda0
  Lambda2 = Lambda0
  Lambda3 = Lambda0
  
  #while (k<10000){
  #z1 = kro(SigmaX-SigmaY+rho*Delta2+rho*Delta3+Lambda3-Lambda1,C1,Ux,Uy)
  #z2 = kro(SigmaX-SigmaY+rho*z1+rho*Delta3+Lambda1-Lambda2,C2,Uy,Ux)
  #z3 = S((Lambda2/rho-Lambda3/rho+z1+z2)/2,(lambda/rho)/2)
  #if (F_dis(Delta1,z1)<tol&&F_dis(Delta2,z2)<tol&&F_dis(z1,z2)<tol)
  #{
  #   break
  #}
  #Delta1 = z1
  #Delta2 = z2
  #Delta3 = z3
  #Lambda1 = Lambda1+rho*(Delta1-Delta2)
  #Lambda2 = Lambda2+rho*(Delta2-Delta3)
  #Lambda3 = Lambda3+rho*(Delta3-Delta1)
  #k = k+1
  #}ss
  l=p^2
  Delta3 = .C("dtl0304", as.double(Delta0),Delta3=double(l),as.double(Lambda0),as.double(SigmaX),  
              as.double(SigmaY), as.integer(rho), as.double(C1),as.double(C2),
              as.double(Ux),as.double(Uy),as.double(tol),as.integer(p),as.double(lambda), as.double(DeltaA_Est) )$Delta3;
  Delta3<-matrix(Delta3,nrow=p,ncol=p)
  return (Delta3)
}




#################### 0414 #####################           
AuxiCV_Matloss_0414 <- function(X.list, Y.list, nx.vec, ny.vec,K,deltaTarg, Sparsity_Diff, CDeltaA, CMNO, rho,lam2 = NULL, j, correlation, 
                                tuning = 'aic', lambda =NULL, nlambda = 10, lambda.min.ratio = NULL,shrink=NULL,prec=0.001){
  #  j>=2
  X.Targ <- X.list[[1]];   Y.Targ <- Y.list[[1]]
  folds <- list()
  for (i in 1:3) {
    trainIdx_X <- sample(nrow(X.Targ), size = ceiling(nrow(X.Targ) * 0.5))  # 随机选择50%的行作为训练集
    trainIdx_Y <- sample(nrow(Y.Targ), size = ceiling(nrow(Y.Targ) * 0.5))  # 随机选择50%的行作为训练集
    X_train <- X.Targ[trainIdx_X, , drop = FALSE]
    Y_train <- Y.Targ[trainIdx_Y, , drop = FALSE]
    X_test <- X.Targ[-trainIdx_X, , drop = FALSE]
    Y_test <- Y.Targ[-trainIdx_Y, , drop = FALSE]
    folds[[i]] <- list(X_train = X_train, Y_train = Y_train, X_test = X_test, Y_test = Y_test)
  }
  
  top_idx <- order(Sparsity_Diff)[1:j]   # 取前j个，j∈[1,K] 
  Auxi_X <- X.list[-1][top_idx]    # 只有Auxi集合，并进行排序
  Auxi_Y <- Y.list[-1][top_idx]
  
  loss_values <- aic_val_A.list <- aic_val_TL.list <-  DeltaA_Est.list <- vector('list', 3)
  for (i in 1:3) {
    fold <- folds[[i]]
    if(correlation){               # cor(X)获得的是列与列之间的相关矩阵
      SigmaX.list <- c(list(cor(fold$X_train)), lapply(Auxi_X, cor))
      SigmaY.list <- c(list(cor(fold$Y_train)), lapply(Auxi_Y, cor))
      SigmaX_test <- cor(fold$X_test)
      SigmaY_test <- cor(fold$Y_test)
    }else{
      SigmaX.list <- c(list(cov(fold$X_train)), lapply(Auxi_X, cov))
      SigmaY.list <- c(list(cov(fold$Y_train)), lapply(Auxi_Y, cov))
      SigmaX_test <- cov(fold$X_test)
      SigmaY_test <- cov(fold$Y_test)
    }
    
    nx.vec[1] <- nrow(fold$X_train)
    ny.vec[1] <- nrow(fold$Y_train)
    nx_test <- nrow(fold$X_test)
    ny_test <- nrow(fold$Y_test)
    
    ############### undone ##########
    Lam_TL <- lambda_Gen(SigmaX.list=SigmaX.list, SigmaY.list=SigmaY.list, SigX.T=SigmaX.list[[1]], SigY.T=SigmaY.list[[1]], idx=4, CDeltaA, 
                         nx.vec=nx.vec[c(1,top_idx+1)], ny.vec=ny.vec[c(1,top_idx+1)], wgt.mtd.idx=2, nlambda =5, CMNO,lambda.min.ratio=0.3, shrink=1.5,prec=0.005)
    
    # 1/2Targ数据集和j个Auxi数据集应该先加权代入Dtrace获得ΔA_ret，然后在10个ΔA周围各找一个Δ，获得10个Δ
    Dts_TargAuxiCV <- Delta_SigWgt(SigmaX.list=SigmaX.list, SigmaY.list=SigmaY.list, nx.vec=nx.vec[c(1,top_idx+1)], ny.vec=ny.vec[c(1,top_idx+1)],
                                   tuning=tuning, wgt.mtd.idx = 1, rho=rho, lambda = Lam_TL[1], nlambda = 1,
                                   lambda.min.ratio = 0.04,shrink=1.5, prec=0.01, CDeltaA = CDeltaA)     # 需要事先输出10个λ的范围
    aic_val_A <- dpmdtl.ic_minvalue(Dts_TargAuxiCV$SigmaX.A.wgt, Dts_TargAuxiCV$SigmaY.A.wgt, Dts_TargAuxiCV$DiffNet.ret.list, nrow(fold$X_train)+nrow(fold$Y_train), 2)
    aic_val_A.list[[i]] <- round(aic_val_A, 7)
    
    DeltaA_ret <- Dts_TargAuxiCV$DiffNet.ret.list
    Oracle_Auxi_Otc <- Dpmdtl_0304(SigmaX=SigmaX.list[[1]], SigmaY=SigmaY.list[[1]], nsum = nx.vec[1]+ny.vec[1],   # nsum = n1+n0
                                   lambda=Lam_TL[2],nlambda=10,lambda.min.ratio=0.3, rho=rho,shrink=1.5,prec=0.005,tuning=tuning, Cmax=CMNO, DeltaA_Est=DeltaA_ret[[1]])
    DeltaTL.list <- Oracle_Auxi_Otc$Dpmdtl
    DeltaDetect <-DeltaTL.list[[1]] 
    
    if(T){
      log_file <- file(paste0('OracDetect_', j,"_logfile.txt"), open = "a")
      writeLines(paste('这是第',j,'个辅助集下的第',i,'次计算'), log_file)
      writeLines(paste('correlation = ', correlation), log_file)
      writeLines('top_idx = ', log_file)
      writeLines(paste(as.vector(top_idx),collapse = "   "), log_file)
      
      writeLines(paste('选取DeltaA_Est阶段,lambda='), log_file)
      writeLines(paste(as.vector(Dts_TargAuxiCV$lam2.list),collapse = "   "), log_file)
      writeLines('--------------------', log_file)
      writeLines(paste('根据DeltaA_Est选取DeltaTL阶段,lambda='), log_file)
      writeLines(paste(as.vector(Oracle_Auxi_Otc$lambda),collapse = "   "), log_file)
      close(log_file)
    } # 记录参数
    
    if(F){
      log <- file(paste0("ErrorDetect", j, ".txt"), open = "a")
      writeLines('-这里没有问题-', log)
      str_output <- capture.output(str(DeltaDetect))
      writeLines(str_output, log)
      close(log)
    }  # 检查是否存在问题
    # 现在将DeltaTL代入loss函数，两折3次取平均
    loss_CV <- loss(DeltaDetect,SigmaX_test, SigmaY_test)  # 返回的是6_norm_vec
    valueloss_SpecNorm <- value_loss(DeltaDetect, SigmaX = SigmaX_test, SigmaY = SigmaY_test)
    loss_CV <- c(loss_CV, valueloss_SpecNorm)
    # 用test数据得出一个Δ_test,获取Δ和Δ_test的Acc，放入lossNorm

    
    
    if(T){
      log_file <- file(paste0('OracDetect_', j, "_logfile.txt"), open = "a")
      writeLines(paste('这是第', j,'个辅助集下的第',i,'次计算获得的ΔTL的6_norms + valueloss'), log_file)
      writeLines(paste(loss_CV,collapse = ' '), log_file)
      writeLines(paste('loss_val=', valueloss_SpecNorm), log_file)

      writeLines('--------------------------------------------------------------------------------------', log_file)
      close(log_file)
    }  # 判断代码是否有问题
    
    loss_values[[i]] <- loss_CV <- round(loss_CV, 7)  #  保留6位小数
    aic_val_TL <- dpmdtl.ic_minvalue(SigmaX_test,SigmaY_test, DeltaTL.list, nrow(X_train)+nrow(Y_train),2)
    aic_val_TL.list[[i]] <- round(aic_val_TL, 7)
    {
      original_dir <- getwd()
      folder_name <- paste0("DiffNet_logfile_", j)
      if (!dir.exists(folder_name)) {
        dir.create(folder_name)  
      }
      setwd(folder_name)
      save_matrices_to_excel(DeltaA_ret, paste0('DeltaA_ret_', j, '_', i, '.xlsx'))
      save_matrices_to_excel(DeltaTL.list, paste0('DeltaTL.list_', j, '_', i, '.xlsx'))
      setwd(original_dir)
    }   # 创建文件夹放置DeltaARet.list和DeltaTL.list
  }    # 三折交叉验证结束
  
  loss_values_df <- data.frame(do.call(rbind, loss_values))  # 将含有K个vec的loss_values变为dataframe
  aic_val_A_df <- data.frame(do.call(rbind, aic_val_A.list))
  aic_val_TL_df <- data.frame(do.call(rbind, aic_val_TL.list))
  colnames(loss_values_df) <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'valueloss')
  colnames(aic_val_A_df) <- colnames(aic_val_TL_df) <- c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
  
  if(T){
    log_file <- file(paste0('OracDetect_', j, "_logfile.txt"), open = "a")
    loss_values_structure <- capture.output(str(loss_values_df))
    write.table(loss_values_df, log_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
    write.table(aic_val_A_df, log_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
    write.table(aic_val_TL_df, log_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
    close(log_file)
  }  # 判断代码是否有问题
  
  calculate_mean <- function(data_list, index) {
    mean_values <- Reduce(`+`, data_list) / length(data_list)  # 计算均值
    c(index, mean_values)  # 添加索引
  }
  # j即第j个集合，第j个辅助集, 有索引
  loss_values_Mean <- calculate_mean(loss_values, j)
  aic_val_TL_Mean <- calculate_mean(aic_val_TL.list, j)
  aic_val_A_Mean <- calculate_mean(aic_val_A.list, j)
  return(list(list(loss_values_Mean=loss_values_Mean, aic_val_A_Mean = aic_val_A_Mean, aic_val_TL_Mean=aic_val_TL_Mean)))   # 返回的是一个长度为8的vec，(index, 6_norms_vec, valuelossMean)
}


################################# 0419 #######################
## 将Delta_SigWgt拆散，避免了Σ二次运算
AuxiCV_Matloss_0419 <- function(X.list, Y.list, nx.vec, ny.vec,K,deltaTarg, Sparsity_Diff, CDeltaA, CMNO, rho,lam2 = NULL, j, correlation, 
                                tuning = 'aic', lambda =NULL, nlambda = 10, lambda.min.ratio = NULL,shrink=NULL,prec=0.001){
  #  j>=2
  X.Targ <- X.list[[1]]
  Y.Targ <- Y.list[[1]]
  folds <- list()
  for (i in 1:3) {
    trainIdx_X <- sample(nrow(X.Targ), size = ceiling(nrow(X.Targ) * 0.5))  # 随机选择50%的行作为训练集
    trainIdx_Y <- sample(nrow(Y.Targ), size = ceiling(nrow(Y.Targ) * 0.5))  # 随机选择50%的行作为训练集
    X_train <- X.Targ[trainIdx_X, , drop = FALSE]
    Y_train <- Y.Targ[trainIdx_Y, , drop = FALSE]
    X_test <- X.Targ[-trainIdx_X, , drop = FALSE]
    Y_test <- Y.Targ[-trainIdx_Y, , drop = FALSE]
    folds[[i]] <- list(X_train = X_train, Y_train = Y_train, X_test = X_test, Y_test = Y_test)
  }
  
  Trans_idx <- order(Sparsity_Diff)[1:j]   # 取前j个，j∈[1,K] 
  Auxi_X <- X.list[-1][Trans_idx]    # 只有Auxi集合，并进行排序
  Auxi_Y <- Y.list[-1][Trans_idx]
  
  loss_values <- vector('list', 3)
  for (i in 1:3) {
    fold <- folds[[i]]
    DeltaTL_AEst.list <- vector('list', 2)
    if(correlation){               # cor(X)获得的是列与列之间的相关矩阵
      SigmaX.list <- c(list(cor(fold$X_train)), lapply(Auxi_X, cor))
      SigmaY.list <- c(list(cor(fold$Y_train)), lapply(Auxi_Y, cor))
      SigmaX_test <- cor(fold$X_test)
      SigmaY_test <- cor(fold$Y_test)
    }else{
      SigmaX.list <- c(list(cov(fold$X_train)), lapply(Auxi_X, cov))
      SigmaY.list <- c(list(cov(fold$Y_train)), lapply(Auxi_Y, cov))
      SigmaX_test <- cov(fold$X_test)
      SigmaY_test <- cov(fold$Y_test)
    }
    
    nx.vec[1] <- nrow(fold$X_train)
    ny.vec[1] <- nrow(fold$Y_train)
    nx_test <- nrow(fold$X_test)
    ny_test <- nrow(fold$Y_test)
    
    # 1/2Targ数据集和j个Auxi数据集应该先加权代入Dtrace获得ΔA_ret，然后在10个ΔA周围各找一个Δ，获得10个Δ
    Lam_TL <- lambda_Gen(SigmaX.list=SigmaX.list, SigmaY.list=SigmaY.list, idx=4, CDeltaA,  nx.vec=nx.vec[c(1,Trans_idx+1)], 
                         ny.vec=ny.vec[c(1,Trans_idx+1)], wgt.mtd.idx=2, nlambda =10, CMNO,lambda.min.ratio=0.3, shrink=1.5,prec=0.005)
    
    SigmaX.A.wgt <- Lam_TL$SigmaX.A.wgt            # 没有和TargetΣ进行最后一步的数量加权
    SigmaY.A.wgt <- Lam_TL$SigmaY.A.wgt
    Lam <- Lam_TL$Lam
    nsum <- nx.vec[c(1,Trans_idx+1)]+ny.vec[c(1,Trans_idx+1)]  # 修改之后的nx.vec和ny.vec，Targ样本是训练集数量
    Dts_TargAuxiCV <- Dpmdtl.revised(SigmaX=SigmaX.A.wgt, SigmaY=SigmaY.A.wgt, nsum = nsum, lambda=Lam[1],nlambda=1,
                                     lambda.min.ratio=0.04, rho=rho, shrink=1.5, prec=0.01, tuning=tuning, Cmax=CDeltaA) 
    DeltaA_ret <- DeltaTL_AEst.list[[2]] <- Dts_TargAuxiCV$Dpmdtl[[1]]
    
    Oracle_Auxi_Otc <- Dpmdtl_0304(SigmaX=SigmaX.list[[1]], SigmaY=SigmaY.list[[1]], nsum = nx.vec[1]+ny.vec[1],   # nsum = n1+n0
                                   lambda=Lam[2],nlambda=1,lambda.min.ratio=0.3, rho=rho,shrink=1.5,
                                   prec=0.005,tuning=tuning, Cmax=CMNO, DeltaA_Est=DeltaA_ret,retname = paste(j, '_',i))
    DeltaDetect <-  DeltaTL_AEst.list[[1]] <- Oracle_Auxi_Otc$Dpmdtl[[1]]
    
    if(T){
      log_file <- file(paste0('OracDetect_', j,"_logfile.txt"), open = "a")
      writeLines(paste('这是第',j,'个辅助集下的第',i,'次计算'), log_file)
      writeLines(paste('correlation = ', correlation), log_file)
      writeLines('Trans_idx = ', log_file)
      writeLines(paste(as.vector(Trans_idx),collapse = "   "), log_file)
      
      writeLines(paste('选取DeltaA_Est阶段,lambda='), log_file)
      writeLines(paste(as.vector(Dts_TargAuxiCV$lambda),collapse = "   "), log_file)
      writeLines('--------------------', log_file)
      writeLines(paste('根据DeltaA_Est选取DeltaTL阶段,lambda='), log_file)
      writeLines(paste(as.vector(Oracle_Auxi_Otc$lambda),collapse = "   "), log_file)
      close(log_file)
    } # 记录参数
    
    if(F){
      log <- file(paste0("ErrorDetect", j, ".txt"), open = "a")
      writeLines('-这里没有问题-', log)
      str_output <- capture.output(str(DeltaDetect))
      writeLines(str_output, log)
      close(log)
    }  # 检查是否存在问题
    # 现在将DeltaTL代入loss函数，两折3次取平均
    loss_CV <- loss(DeltaDetect,SigmaX_test, SigmaY_test)  # 返回的是6_norm_vec
    valueloss_SpecNorm <- value_loss(DeltaDetect, SigmaX = SigmaX_test, SigmaY = SigmaY_test)
    loss_CV <- c(loss_CV, valueloss_SpecNorm)
    loss_values[[i]] <- loss_CV <- round(loss_CV, 7)  #  保留6位小数
    
    # 用test数据得出一个Δ_test,获取Δ和Δ_test的Acc，放入lossNorm
    
    
    
    if(T){
      log_file <- file(paste0('OracDetect_', j, "_logfile.txt"), open = "a")
      writeLines(paste('这是第', j,'个辅助集下的第',i,'次计算获得的ΔTL的6_norms + valueloss'), log_file)
      writeLines(paste(loss_CV,collapse = ' '), log_file)
      writeLines(paste('loss_val=', valueloss_SpecNorm), log_file)
      writeLines('--------------------------------------------------------------------------------------', log_file)
      close(log_file)
    }  # 判断代码是否有问题
    
    {
      original_dir <- getwd()
      folder_name <- paste0("DiffNet_logfile_", j)
      if (!dir.exists(folder_name)) {
        dir.create(folder_name)  
      }
      setwd(folder_name)
      save_matrices_to_excel(DeltaTL_AEst.list, paste0('DeltaTL_AEst.list_', j, '_', i, '.xlsx'))
      setwd(original_dir)
    }   # 创建文件夹放置DeltaARet.list和DeltaTL.list
  }    # 三折交叉验证结束
  
  loss_values_df <- data.frame(do.call(rbind, loss_values))  # 将含有K个vec的loss_values变为dataframe
  colnames(loss_values_df) <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'valueloss')
  
  if(T){
    log_file <- file(paste0('OracDetect_', j, "_logfile.txt"), open = "a")
    loss_values_structure <- capture.output(str(loss_values_df))
    write.table(loss_values_df, log_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
    close(log_file)
  }  # 判断代码是否有问题
  
  calculate_mean <- function(data_list, index) {
    mean_values <- Reduce(`+`, data_list) / length(data_list)  # 计算均值
    c(index, mean_values)  # 添加索引
  }
  # j即第j个集合，第j个辅助集, 有索引
  loss_values_Mean <- calculate_mean(loss_values, j)
  return(list(loss_values_Mean))   # 返回的是一个长度为8的vec，(index, 6_norms_vec, valuelossMean)
}

################################# 0522 #######################
############ Oracle检测不含纠偏，直接拿ΔA参与计算
AuxiCV_Matloss_0522 <- function(X.list, Y.list, nx.vec, ny.vec,K,deltaTarg, Sparsity_Diff, CDeltaA, CMNO, rho,lam2 = NULL, j, correlation, 
                                tuning = 'aic', lambda =NULL, nlambda = 10, lambda.min.ratio = NULL,shrink=NULL,prec=0.001){
  #  j>=2
  X.Targ <- X.list[[1]]
  Y.Targ <- Y.list[[1]]
  folds <- list()
  for (i in 1:3) {
    trainIdx_X <- sample(nrow(X.Targ), size = ceiling(nrow(X.Targ) * 0.5))  # 随机选择50%的行作为训练集
    trainIdx_Y <- sample(nrow(Y.Targ), size = ceiling(nrow(Y.Targ) * 0.5))  # 随机选择50%的行作为训练集
    X_train <- X.Targ[trainIdx_X, , drop = FALSE]
    Y_train <- Y.Targ[trainIdx_Y, , drop = FALSE]
    X_test <- X.Targ[-trainIdx_X, , drop = FALSE]
    Y_test <- Y.Targ[-trainIdx_Y, , drop = FALSE]
    folds[[i]] <- list(X_train = X_train, Y_train = Y_train, X_test = X_test, Y_test = Y_test)
  }
  
  Trans_idx <- order(Sparsity_Diff)[1:j]   # 取前j个，j∈[1,K] 
  Auxi_X <- X.list[-1][Trans_idx]    # 只有Auxi集合，并进行排序
  Auxi_Y <- Y.list[-1][Trans_idx]
  
  loss_values <- vector('list', 3)
  for (i in 1:3) {
    fold <- folds[[i]]
    DeltaTL_AEst.list <- vector('list', 2)
    if(correlation){               # cor(X)获得的是列与列之间的相关矩阵
      SigmaX.list <- c(list(cor(fold$X_train)), lapply(Auxi_X, cor))
      SigmaY.list <- c(list(cor(fold$Y_train)), lapply(Auxi_Y, cor))
      SigmaX_test <- cor(fold$X_test)
      SigmaY_test <- cor(fold$Y_test)
    }else{
      SigmaX.list <- c(list(cov(fold$X_train)), lapply(Auxi_X, cov))
      SigmaY.list <- c(list(cov(fold$Y_train)), lapply(Auxi_Y, cov))
      SigmaX_test <- cov(fold$X_test)
      SigmaY_test <- cov(fold$Y_test)
    }
    
    nx.vec[1] <- nrow(fold$X_train)
    ny.vec[1] <- nrow(fold$Y_train)
    nx_test <- nrow(fold$X_test)
    ny_test <- nrow(fold$Y_test)
    
    # 1/2Targ数据集和j个Auxi数据集应该先加权代入Dtrace获得ΔA_ret，然后在10个ΔA周围各找一个Δ，获得10个Δ
    Lam_TL <- lambda_Gen(SigmaX.list=SigmaX.list, SigmaY.list=SigmaY.list, idx=4, CDeltaA,  nx.vec=nx.vec[c(1,Trans_idx+1)], 
                         ny.vec=ny.vec[c(1,Trans_idx+1)], wgt.mtd.idx=2, nlambda =10, CMNO,lambda.min.ratio=0.3, shrink=1.5,prec=0.005)
    
    SigmaX.A.wgt <- Lam_TL$SigmaX.A.wgt            # 没有和TargetΣ进行最后一步的数量加权
    SigmaY.A.wgt <- Lam_TL$SigmaY.A.wgt
    Lam <- Lam_TL$Lam
    nsum <- nx.vec[c(1,Trans_idx+1)]+ny.vec[c(1,Trans_idx+1)]  # 修改之后的nx.vec和ny.vec，Targ样本是训练集数量
    Dts_TargAuxiCV <- Dpmdtl.revised(SigmaX=SigmaX.A.wgt, SigmaY=SigmaY.A.wgt, nsum = nsum, lambda=Lam[1],nlambda=1,
                                     lambda.min.ratio=0.04, rho=rho, shrink=1.5, prec=0.01, tuning=tuning, Cmax=CDeltaA) 
    DeltaA_ret <- DeltaTL_AEst.list[[2]] <- Dts_TargAuxiCV$Dpmdtl[[1]]
    
    # Oracle_Auxi_Otc <- Dpmdtl_0304(SigmaX=SigmaX.list[[1]], SigmaY=SigmaY.list[[1]], nsum = nx.vec[1]+ny.vec[1],   # nsum = n1+n0
    #                                lambda=Lam[2],nlambda=1,lambda.min.ratio=0.3, rho=rho,shrink=1.5,
    #                                prec=0.005,tuning=tuning, Cmax=CMNO, DeltaA_Est=DeltaA_ret,retname = paste(j,'_',i))
    # DeltaDetect <-  DeltaTL_AEst.list[[1]] <- Oracle_Auxi_Otc$Dpmdtl[[1]]
    DeltaDetect <-  DeltaTL_AEst.list[[1]] <- DeltaA_ret
    
    if(T){
      log_file <- file(paste0('OracDetect_', j,"_logfile.txt"), open = "a")
      writeLines(paste('这是第',j,'个辅助集下的第',i,'次计算'), log_file)
      writeLines(paste('correlation = ', correlation), log_file)
      writeLines('Trans_idx = ', log_file)
      writeLines(paste(as.vector(Trans_idx),collapse = "   "), log_file)
      
      writeLines(paste('选取DeltaA_Est阶段,lambda='), log_file)
      writeLines(paste(as.vector(Dts_TargAuxiCV$lambda),collapse = "   "), log_file)
      writeLines('--------------------', log_file)
      # writeLines(paste('根据DeltaA_Est选取DeltaTL阶段,lambda='), log_file)
      # writeLines(paste(as.vector(Oracle_Auxi_Otc$lambda),collapse = "   "), log_file)
      close(log_file)
    } # 记录参数
    
    if(F){
      log <- file(paste0("ErrorDetect", j, ".txt"), open = "a")
      writeLines('-这里没有问题-', log)
      str_output <- capture.output(str(DeltaDetect))
      writeLines(str_output, log)
      close(log)
    }  # 检查是否存在问题
    # 现在将DeltaTL代入loss函数，两折3次取平均
    loss_CV <- loss(DeltaDetect,SigmaX_test, SigmaY_test)  # 返回的是6_norm_vec
    valueloss_SpecNorm <- value_loss(DeltaDetect, SigmaX = SigmaX_test, SigmaY = SigmaY_test)
    loss_CV <- c(loss_CV, valueloss_SpecNorm)
    loss_values[[i]] <- loss_CV <- round(loss_CV, 7)  #  保留6位小数
    
    # 用test数据得出一个Δ_test,获取Δ和Δ_test的Acc，放入lossNorm
    
    
    
    if(T){
      log_file <- file(paste0('OracDetect_', j, "_logfile.txt"), open = "a")
      writeLines(paste('这是第', j,'个辅助集下的第',i,'次计算获得的ΔTL的6_norms + valueloss'), log_file)
      writeLines(paste(loss_CV,collapse = ' '), log_file)
      writeLines(paste('loss_val=', valueloss_SpecNorm), log_file)
      writeLines('--------------------------------------------------------------------------------------', log_file)
      close(log_file)
    }  # 判断代码是否有问题
    
    {
      original_dir <- getwd()
      folder_name <- paste0("DiffNet_logfile_", j)
      if (!dir.exists(folder_name)) {
        dir.create(folder_name)  
      }
      setwd(folder_name)
      save_matrices_to_excel(DeltaTL_AEst.list, paste0('DeltaTL_AEst.list_', j, '_', i, '.xlsx'))
      setwd(original_dir)
    }   # 创建文件夹放置DeltaARet.list和DeltaTL.list
  }    # 三折交叉验证结束
  
  loss_values_df <- data.frame(do.call(rbind, loss_values))  # 将含有K个vec的loss_values变为dataframe
  colnames(loss_values_df) <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'valueloss')
  
  if(T){
    log_file <- file(paste0('OracDetect_', j, "_logfile.txt"), open = "a")
    loss_values_structure <- capture.output(str(loss_values_df))
    write.table(loss_values_df, log_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
    close(log_file)
  }  # 判断代码是否有问题
  
  calculate_mean <- function(data_list, index) {
    mean_values <- Reduce(`+`, data_list) / length(data_list)  # 计算均值
    c(index, mean_values)  # 添加索引
  }
  # j即第j个集合，第j个辅助集, 有索引
  loss_values_Mean <- calculate_mean(loss_values, j)
  valueloss_sd <- sd(sapply(loss_values, `[[`, 7))   # 第 7 列是 valueloss
  
  # ===== 把 sd 拼到尾部 =====
  loss_values_Mean <- c(loss_values_Mean, valueloss_sd)
  return(list(loss_values_Mean))   # 返回的是一个长度为9的vec，(index, 6_norms_vec, valuelossMean, std_err)
}


#######################lambda_Gen ####################
# 这里用的参数都是第二步用到的，第一步只用Dtrace的默认参数即可
lambda_Gen <- function(SigmaX.list, SigmaY.list, idx, CDeltaA, nx.vec,ny.vec, wgt.mtd.idx=2,
                       nlambda =10, CMNO, lambda.min.ratio=0.3, shrink=1.5,prec=0.005){  # 第二步λ的个数可以修改
  Lam <- numeric(2)
  # 获取第1步加权代入Dtrace的第idx个Δ对应的λ
  wgt_otc <- Sig_Weight(SigmaX.list, SigmaY.list,nx.vec,ny.vec, wgt.mtd.idx)
  SigmaX.A.wgt <- wgt_otc$SigmaX.A.wgt
  SigmaY.A.wgt <- wgt_otc$SigmaY.A.wgt
  E <- SigmaX.A.wgt-SigmaY.A.wgt;
  lambda.max <- CDeltaA*max(abs(E));    
  lambda.min <- 0.04*lambda.max;
  lambda <- exp(seq(log(lambda.max),log(lambda.min), length=10));
  lambda <- lambda - shrink*0.001;
  Lam[1] <- lambda[idx]
  
  # 获取第2步加权在Δ的基础上进行纠偏获得的Δ对应的λ
  e <- SigmaX.list[[1]]-SigmaY.list[[1]];
  lambda.max <- CMNO*max(abs(e));   
  lambda.min <- lambda.min.ratio*lambda.max;
  lambda <- exp(seq(log(lambda.max),log(lambda.min), length=nlambda));
  lambda <- lambda - shrink*prec;
  Lam[2] <- lambda[idx]
  Lam <- as.numeric(Lam)
  return(list(Lam=Lam, SigmaX.A.wgt=SigmaX.A.wgt, SigmaY.A.wgt=SigmaY.A.wgt))   # 返回一个vec，含2个num
}

alpha.num_div_dis <- function(Sigma.list, Sigma.bcm, K, ni.vec) {     # bcm，即benchmark_matrix，基准矩阵
  dis.Sigma <- numeric(K)
  for (i in 1:K) {
    dis_1infi <- max(apply(abs(Sigma.list[[i]] - Sigma.bcm),2, sum))
    dis.Sigma[i] <- ni.vec[i]/(dis_1infi)
  }
  dis_alpha <- dis.Sigma/sum(dis.Sigma)
  return(dis_alpha)
}

