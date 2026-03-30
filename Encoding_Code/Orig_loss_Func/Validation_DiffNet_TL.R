





# Validation Steps，获得了delta.outcome.list，是一个二维列表，内部元素均为列表
# ①Dtrace.loss函数,将获得的Δ.outcome代入SigmaX.targ, SigmaY.targ的Dtrace.F.loss中，即为损失值

############################实证分析函数#####################################
empirical_Dpmdtl_parallel <- function(RX.list, RY.list, nx.vec, ny.vec, tuning, CDeltaA) {
  no_cores <- detectCores() - 1
  cl <- makeCluster(no_cores)
  clusterExport(cl, varlist = c('RX.list', 'RY.list', "nx.vec", "ny.vec", "tuning","CDeltaA"), envir = environment())
  
  Encoding_Code_path <- Sys.getenv('Encoding_Code_path')
  clusterExport(cl, "Encoding_Code_path", envir = environment())  # 关键！
  
  clusterEvalQ(cl, {source(file.path(Encoding_Code_path, 'Orig_loss_Func', 'Dtrace_Functions_revised.R'))})  # ——选取使得Value_loss最小的Δ
  log_file <- "Dpmdtl_parallel_logfile.txt"
  if (file.exists(log_file)) {
    file.remove(log_file)  # 如果文件存在，删除它（如果你希望重新开始写日志）
  }
  process_single <- function(i) {
    Otc <- Dpmdtl.revised(RX.list[[i]], RY.list[[i]], nsum = nx.vec[1] + ny.vec[1], lambda=NULL, nlambda=10, lambda.min.ratio=NULL,
                          rho=NULL, shrink=NULL, prec=0.001,tuning=tuning, Cmax = CDeltaA)
    cat(paste0("Iteration ", i, ": opt = ", paste(Otc$opt, collapse = " "), "\n"), 
        file = log_file, append = TRUE)
    if(i==1){
      list(SigmaX = Otc$SigmaX, SigmaY = Otc$SigmaY, Delta = Otc$Dpmdtl[[Otc$opt[[5]]]],# 用tuning的F范数做汉明排序
           Delta_Dtrace_ret=Otc$Dpmdtl, lambda_Dtrace = Otc$lambda, opt = Otc$opt )   # Delta = Otc$Dpmdtl[[Otc$opt[1]]])  以max范数为标准选择Δ
    }else{
      list(SigmaX = Otc$SigmaX, SigmaY = Otc$SigmaY, Delta = Otc$Dpmdtl[[Otc$opt[[5]]]], opt = Otc$opt)}
  }
  results <- parLapply(cl, 1:length(nx.vec), process_single)
  stopCluster(cl)
  SigmaX.list <- lapply(results, function(res) res$SigmaX)
  SigmaY.list <- lapply(results, function(res) res$SigmaY)
  Delta.list <- lapply(results, function(res) res$Delta)
  list(Delta.list = Delta.list, SigmaX.list = SigmaX.list, SigmaY.list = SigmaY.list,
       Delta_Dtrace_ret = results[[1]]$Delta_Dtrace_ret, lambda_Dtrace = results[[1]]$lambda_Dtrace, opt_Targ = results[[1]]$opt)
}



################################# 260225 #######################
############ Oracle检测不含纠偏，直接拿ΔA参与计算
AuxiCV_Matloss_260225 <- function(X.list, Y.list, nx.vec, ny.vec, K, deltaTarg, 
                                  Sparsity_Diff, CDeltaA, CMNO, rho, lam2 = NULL, 
                                  j, correlation, tuning = 'aic', lambda = NULL, 
                                  nlambda = 10, lambda.min.ratio = NULL, 
                                  shrink = NULL, prec = 0.001) {
  
  # j >= 2
  X.Targ <- X.list[[1]]    # X.Targ 是长度为 nx.vec[1] 的 list，每个元素是矩阵 (q × p)
  Y.Targ <- Y.list[[1]]    # 同理
  
  p <- ncol(X.Targ[[1]])   # 脑区个数
  
  # 创建3折交叉验证的样本索引
  set.seed(42)  # 为了可重复性
  n_x <- length(X.Targ)
  n_y <- length(Y.Targ)
  
  # 随机打乱样本顺序
  idx_x <- sample(n_x)
  idx_y <- sample(n_y)
  
  # 分成2折
  folds_x <- split(idx_x, cut(seq_along(idx_x), breaks = 3, labels = FALSE))
  folds_y <- split(idx_y, cut(seq_along(idx_y), breaks = 3, labels = FALSE))
  
  Trans_idx <- order(Sparsity_Diff)[1:j]   # 取前j个辅助集
  Auxi_X <- X.list[-1][Trans_idx]   # 只保留前j个辅助集
  Auxi_Y <- Y.list[-1][Trans_idx]   # 只保留前j个辅助集
  
  loss_values <- vector('list', 3)
  
  for (i in 1:3) {
    # 第i折：第i折作为测试集，其余作为训练集
    test_idx_x <- folds_x[[i]]
    train_idx_x <- setdiff(1:n_x, test_idx_x)
    test_idx_y <- folds_y[[i]]
    train_idx_y <- setdiff(1:n_y, test_idx_y)
    
    # 分割训练集和测试集（list of matrices）
    X_train_list <- X.Targ[train_idx_x]
    Y_train_list <- Y.Targ[train_idx_y]
    X_test_list <- X.Targ[test_idx_x]
    Y_test_list <- Y.Targ[test_idx_y]
    
    # 计算 avg_R：先将list转为df，再计算平均相关矩阵
    calc_avg_R <- function(data_list) {
      R_list <- lapply(data_list, cor)  # 每个矩阵计算相关（p × p）
      Reduce('+', R_list) / length(R_list)
    }
    
    if (correlation) {
      SigmaX_train <- calc_avg_R(X_train_list)
      SigmaY_train <- calc_avg_R(Y_train_list)
      SigmaX_test <- calc_avg_R(X_test_list)
      SigmaY_test <- calc_avg_R(Y_test_list)
      
      # 辅助集的相关矩阵（已经是avg_R形式）
      SigmaX_Auxi <- lapply(Auxi_X, function(aux_list) {
        calc_avg_R(aux_list)
      })
      SigmaY_Auxi <- lapply(Auxi_Y, function(aux_list) {
        calc_avg_R(aux_list)
      })
    } else {
      # 如果用协方差，需要类似处理
      calc_avg_cov <- function(data_list) {
        cov_list <- lapply(data_list, cov)
        Reduce('+', cov_list) / length(cov_list)
      }
      SigmaX_train <- calc_avg_cov(X_train_list)
      SigmaY_train <- calc_avg_cov(Y_train_list)
      SigmaX_test <- calc_avg_cov(X_test_list)
      SigmaY_test <- calc_avg_cov(Y_test_list)
      
      SigmaX_Auxi <- lapply(Auxi_X, calc_avg_cov)
      SigmaY_Auxi <- lapply(Auxi_Y, calc_avg_cov)
    }
    
    # 更新样本量（训练集的样本数）
    nx_train <- length(X_train_list)
    ny_train <- length(Y_train_list)
    nx_test_val <- length(X_test_list)
    ny_test_val <- length(Y_test_list)
    
    # 组合 Sigma 列表：Target训练集 + 选中的辅助集
    SigmaX.list <- c(list(SigmaX_train), SigmaX_Auxi)
    SigmaY.list <- c(list(SigmaY_train), SigmaY_Auxi)
    
    # 构建 nx.vec 和 ny.vec（注意顺序：Target训练集 + 辅助集）
    nx_vec_cv <- c(nx_train, nx.vec[Trans_idx + 1])
    ny_vec_cv <- c(ny_train, ny.vec[Trans_idx + 1])
    
    # 调用 lambda_Gen 和 Dpmdtl.revised
    Lam_TL <- lambda_Gen(SigmaX.list = SigmaX.list,          # 都是avg_RX
                         SigmaY.list = SigmaY.list,          # 都是avg_RY
                         idx = 4, 
                         CDeltaA = CDeltaA,  
                         nx.vec = nx_vec_cv, 
                         ny.vec = ny_vec_cv, 
                         wgt.mtd.idx = 2, 
                         nlambda = 10, 
                         CMNO = CMNO,
                         lambda.min.ratio = 0.3, 
                         shrink = 1.5,
                         prec = 0.005)
    
    SigmaX.A.wgt <- Lam_TL$SigmaX.A.wgt
    SigmaY.A.wgt <- Lam_TL$SigmaY.A.wgt
    Lam <- Lam_TL$Lam
    nsum <- nx_vec_cv + ny_vec_cv
    
    Dts_TargAuxiCV <- Dpmdtl.revised(SigmaX = SigmaX.A.wgt, 
                                     SigmaY = SigmaY.A.wgt, 
                                     nsum = nsum, 
                                     lambda = Lam[1],
                                     nlambda = 1,
                                     lambda.min.ratio = 0.04, 
                                     rho = rho, 
                                     shrink = 1.5, 
                                     prec = 0.01, 
                                     tuning = tuning, 
                                     Cmax = CDeltaA) 
    
    DeltaA_ret <- Dts_TargAuxiCV$Dpmdtl
    DeltaDetect <- DeltaA_ret[[Dts_TargAuxiCV$opt[5]]]  # 选F范数对应的Δ
    
    if (TRUE) {
      log_file <- file(paste0('OracDetect_', j, "_logfile.txt"), open = "a")
      writeLines(paste('第', j, '个辅助集, 第', i, '折交叉验证'), log_file)
      writeLines(paste('训练集样本量 X:', nx_train, 'Y:', ny_train), log_file)
      writeLines(paste('测试集样本量 X:', nx_test_val, 'Y:', ny_test_val), log_file)
      close(log_file)
    }
    
    # 计算 loss（用测试集的 avg_R）
    loss_CV <- loss(DeltaDetect, SigmaX_test, SigmaY_test)
    valueloss_SpecNorm <- value_loss(DeltaDetect, SigmaX = SigmaX_test, SigmaY = SigmaY_test)
    loss_CV <- c(loss_CV, valueloss_SpecNorm)
    loss_values[[i]] <- round(loss_CV, 7)
    
    # 保存结果
    DeltaTL_AEst.list <- list(DeltaDetect = DeltaDetect, DeltaA_ret = DeltaA_ret)
    original_dir <- getwd()
    folder_name <- paste0("DiffNet_logfile_", j)
    if (!dir.exists(folder_name)) {
      dir.create(folder_name)
    }
    setwd(folder_name)
    save_matrices_to_excel(DeltaTL_AEst.list, 
                           paste0('DeltaTL_AEst.list_', j, '_', i, '.xlsx'))
    setwd(original_dir)
  }
  
  # 后续处理与原来相同...
  loss_values_df <- data.frame(do.call(rbind, loss_values))
  colnames(loss_values_df) <- c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'valueloss')
  
  calculate_mean <- function(data_list, index) {
    mean_values <- Reduce(`+`, data_list) / length(data_list)
    c(index, mean_values)
  }
  
  loss_values_Mean <- calculate_mean(loss_values, j)
  valueloss_sd <- sd(sapply(loss_values, `[[`, 7))
  loss_values_Mean <- c(loss_values_Mean, valueloss_sd)
  
  return(list(loss_values_Mean))
}



##--------------------Functions-------------------##
#  Matrix to xlsx
mat2xlsx <- function(mat, path = getwd()) {
  if (!is.matrix(mat)) {
    stop("The input object is not a matrix.")
  }
  
  library(openxlsx)
  mat_name <- deparse(substitute(mat))
  file_path <- file.path(path, paste0(mat_name, ".xlsx"))
  wb <- createWorkbook()
  addWorksheet(wb, mat_name)
  writeData(wb, sheet = mat_name, x = mat)
  saveWorkbook(wb, file = file_path, overwrite = TRUE)
}

save_matrices_to_excel <- function(ThetaAX.list, file_name = "ThetaAX_matrices.xlsx", Round = FALSE, label_vec = NULL) {
  if(Round) ThetaAX.list <- lapply(ThetaAX.list, function(x) { 
    x[abs(x) <= 0.0001] <- 0; x 
  })
  
  wb <- createWorkbook()
  for (i in seq_along(ThetaAX.list)) {
    if (!is.null(label_vec) && length(label_vec) >= i) {
      sheet_name <- as.character(label_vec[i])
    } else {
      sheet_name <- paste0("Matrix_", i)
    }
    
    addWorksheet(wb, sheetName = sheet_name)
    writeData(wb, sheet = i, ThetaAX.list[[i]])
  }
  saveWorkbook(wb, file = file_name, overwrite = TRUE)
}

# 创建子文件夹并设置为工作目录
setwd_subdir <- function(new_subdir) {
  current_wd <- getwd()
  output_dir <- file.path(current_wd, new_subdir)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)  # 允许递归创建新目录
  }
  setwd(output_dir)
}

# 生成元素的num-diff权重值
dis1_infi.wgt <- function(Sigma.list, Sigma.targ, K, ni.vec) {
  dis.Sigma <- numeric(K)
  for (i in 1:K) {
    dis_1infi <- max(apply(abs(Sigma.list[[i]] - Sigma.targ),2, sum))
    dis.Sigma[i] <- ni.vec[i]/(dis_1infi)
  }
  dis.Sigma <- dis.Sigma/sum(dis.Sigma)
  return(dis.Sigma)
}

generate_seeds <- function() {
  seed1 <- sample(1000:9999, 1)  # 随机从1000到9999中选取一个种子
  repeat {
    seed2 <- sample(1000:9999, 1)  # 再选一个种子
    if (abs(seed1 - seed2) > 1300) {
      break  # 如果两个种子的差值大于1300，就退出循环
    }
  }
  return(c(seed1, seed2))
}
## =================== TargetΔ&loss =============================
# 不需迁移学习，无CV，仅用Target数据代入Dtrace，输出6norm_vec
Delta_Targ <- function(SigmaX,SigmaY, nSum, lambda=NULL,nlambda=10,
                       lambda.min.ratio=NULL, rho=NULL,shrink=NULL,
                       prec=0.001,
                       tuning="aic"){
  Targ <- Dpmdtl.revised(SigmaX,SigmaY, nsum = nSum, # nsum = n1+n0
                         lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                         rho=NULL,shrink=NULL,prec=0.001,
                         tuning="aic")
  ret <- Targ$Dpmdtl
  Targ_loss <- c()
  for(norm.idx in 1:6){
    DeltaBest.idx <-Targ$opt[[norm.idx]]
    loss <- loss(ret[[DeltaBest.idx]], SigmaX, SigmaY)[[norm.idx]]
    Targ_loss <- c(Targ_loss,loss)
  }
  cat('opt of TargDtrace is',paste(Targ$opt),'\n')
  Delta_SixIdx <- Targ$opt
  Targ_loss <- formatC(Targ_loss, format = "f", digits = 6)
  
  # cat('Targ_loss is', paste(Targ_loss), '\n')
  Targ_loss <- c(1, Targ_loss)
  return(list( Dpmdtl = Targ$Dpmdtl, lambda = Targ$lambda,
              sigmaCV_SixNorm = Targ_loss, Delta_SixIdx = Delta_SixIdx))
}



Orac_Detect_Parallel <- function(SigmaX.list, SigmaY.list, delta.0.hat, nx.vec, wgt.mtd.idx, rho, alpha.num, lam2 = NULL){
  lapply(c("parallel", "foreach", "doParallel", 'openxlsx'), library, character.only = TRUE)
  
  num_cores <- min(detectCores()-2,K)   # 单线
  # num_cores <- min(detectCores()-2, 4)    # 并行
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  
  clusterExport(cl, varlist = c("SigmaX.list", "SigmaY.list", "delta.0.hat", "nx.vec", "wgt.mtd.idx", "rho", "alpha.num", "lam2"), envir = environment())
  clusterEvalQ(cl, {
    # source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_LossF_Altered.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')}
  )
  single_OracleDetect <- function(i){
    library(openxlsx)
    # i >= 2
    SigmaX.list <- SigmaX.list[c(1,i)]
    SigmaY.list <- SigmaY.list[c(1,i)]
    nx.vec <- nx.vec[c(1,i)]
    
    Oracle_Auxi_Otc <- DeltaA.MNO.Dts(SigmaX.list, SigmaY.list, delta.0.hat, BDiff.est.stf = NULL, nx.vec,
                                      wgt.mtd.idx, rho, lam2 = NULL, norm_idx = 2, Orac_Detect = T)
    #  返回的是Δ from Target+One_Auxi 的loss函数值
    file_name <- paste0("ΔA_MNO_", i, ".xlsx")  # 动态生成文件名
    save_matrices_to_excel(Oracle_Auxi_Otc$DiffNet.ret.list, file_name = file_name)
    
    loss.norms <- Oracle_Auxi_Otc$loss.norms
    loss.norms <- c(i, loss.norms)
    # Dynamically create the logfile name based on the value of i
    logfile <- paste0("loss_log_", i, ".txt")
    
    # Log the loss.norms into the dynamically generated logfile
    write(paste("i =", i, "Loss Norms:", paste(loss.norms, collapse = ", ")), 
          file = logfile, append = TRUE)
    close(logfile)
    auxi_optIdx <- c(i, Oracle_Auxi_Otc$opt)  # 返回六个norm下使得loss最低的索引
    DiffNet.ret.list <- Oracle_Auxi_Otc$DiffNet.ret.list
    lam2.list <- Oracle_Auxi_Otc$lam2.list
    return(list(loss.norms = loss.norms,  auxi_optIdx = auxi_optIdx,    # 返回的是vec
                DiffNet.ret.list = DiffNet.ret.list, lam2.list = lam2.list))  # 返回的是list
  }
  results <- parLapply(cl, 2:length(nx.vec), single_OracleDetect)
  stopCluster(cl)
  
  # 处理并行结果，将它们合并到一个数据框和一个列表中
  loss.norms.all <- do.call(rbind, lapply(results, function(x) x$loss.norms))
  colnames(loss.norms.all) <- c('Index', 'max', 'l1', 'l1_row', 'spectral', 'Frob', 'Nuclear')
  
  auxi_optIdx.all <- do.call(rbind, lapply(results, function(x) x$auxi_optIdx))
  colnames(auxi_optIdx.all) <- c('Index', 'max', 'l1', 'l1_row', 'spectral', 'Frob', 'Nuclear')
  
  # 将结果按列表合并
  DiffNet.ret.list.all <- lapply(results, function(x) x$DiffNet.ret.list)
  lam2.list.all <- lapply(results, function(x) x$lam2.list)
  
  # 返回最终结果
  return(list(
    loss.norms = loss.norms.all,  # data.frame of loss.norms
    auxi_optIdx = auxi_optIdx.all,  # data.frame of auxi_optIdx
    DiffNet.ret.list = DiffNet.ret.list.all,  # list of matrices (DiffNet.ret.list)
    lam2.list = lam2.list.all  # list of lam2 values
  ))
}




# 对Target集同时进行整体Dtrace和三折验证
# ①是MatrixLoss   #这个函数没有用
CV_Dpmdtl.Targ <- function(X, Y, tuning, correlation=F, norm ='max' ,cl,lambda=NULL,nlambda=10,
                           lambda.min.ratio=NULL, rho=NULL,shrink=NULL,prec=0.001){
  n_samples <- nrow(Y)
  third_size <- floor(n_samples / 3)   # 默认将剩余的1或2个样本放在最后一折
  
  Y_no_first <- Y[(third_size + 1):n_samples, ]
  X_no_first <- X[(third_size + 1):n_samples, ]

  Y_no_middle <- rbind(Y[1:third_size, ], Y[(2 * third_size + 1):n_samples, ])
  X_no_middle <- rbind(X[1:third_size, ], X[(2 * third_size + 1):n_samples, ])
  
  Y_no_last <- Y[1:(2 * third_size), ]
  X_no_last <- X[1:(2 * third_size), ]
  
  folds <- list(
    list(X_train = X_no_first, Y_train = Y_no_first, X_test = X[1:third_size, ], Y_test = Y[1:third_size, ]),
    list(X_train = X_no_middle, Y_train = Y_no_middle, X_test = X[(third_size + 1):(2 * third_size), ], Y_test = Y[(third_size + 1):(2 * third_size), ]),
    list(X_train = X_no_last, Y_train = Y_no_last, X_test = X[(2 * third_size + 1):n_samples, ], Y_test = Y[(2 * third_size + 1):n_samples, ])
  )
  
  # 并行化计算
  loss_values <- foreach(i = 1:3, .combine = rbind) %dopar% {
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

    n.valid <- nrow(X_test) + nrow(Y_test)
    
    # 调用 Dpmdtl 函数进行模型拟
    result.cv <- Dpmdtl(X1= X_train, X0=Y_train, lambda=lambda,nlambda=nlambda,lambda.min.ratio=lambda.min.ratio,
                        rho=rho,shrink=shrink,prec=prec,correlation=correlation,
                        tuning= tuning, correlation=correlation) 
    ret <- result.cv$Dpmdtl
    loss_value <-c()
    for(norm.idx in 1:6){
      DeltaBest.idx <- result.cv$opt[[norm.idx]]
      loss <- loss(ret[[DeltaBest.idx]], SigmaX_test, SigmaY_test)[[norm.idx]]
      loss_value <- c(loss_value,loss)
    }
    return(loss_value)  # 返回的是个num_vec,length=6
  }
  loss_values_Mean <- colMeans(loss_values)
  return(loss_values_Mean)
}

# Target3折验证のMat_Val.Loss
CV_Dpmdtl.Targ_MatValueloss <- function(X, Y, tuning,correlation=F, norm ='max',cl,lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                                     rho=NULL,shrink=NULL,prec=0.001){
  n_samples <- nrow(Y)
  third_size <- floor(n_samples / 3)   # 默认将剩余的1或2个样本放在最后一折
  
  Y_no_first <- Y[(third_size + 1):n_samples, ]
  X_no_first <- X[(third_size + 1):n_samples, ]
  
  Y_no_middle <- rbind(Y[1:third_size, ], Y[(2 * third_size + 1):n_samples, ])
  X_no_middle <- rbind(X[1:third_size, ], X[(2 * third_size + 1):n_samples, ])
  
  Y_no_last <- Y[1:(2 * third_size), ]
  X_no_last <- X[1:(2 * third_size), ]
  
  folds <- list(
    list(X_train = X, Y_train = Y, X_test = X, Y_test = Y),
    list(X_train = X_no_first, Y_train = Y_no_first, X_test = X[1:third_size, ], Y_test = Y[1:third_size, ]),
    list(X_train = X_no_middle, Y_train = Y_no_middle, X_test = X[(third_size + 1):(2 * third_size), ], Y_test = Y[(third_size + 1):(2 * third_size), ]),
    list(X_train = X_no_last, Y_train = Y_no_last, X_test = X[(2 * third_size + 1):n_samples, ], Y_test = Y[(2 * third_size + 1):n_samples, ])
  )
  Norms <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
  Norm_idx <- match(norm, Norms)
  log_file <- 'CV_3Folds_TargOnly.txt'
  write("", log_file)  
  
  loss_values <- foreach(i = 1:4, .combine = 'c') %dopar% {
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
    DeltaDetect <-ret[[opt_TL[Norm_idx]]]
    loss_matvalue <- loss(DeltaDetect,SigmaX_test, SigmaY_test)  # 返回的是6_norm_vec
    cat(sprintf("Iteration %d: opt_TL = %s\n", i, toString(opt_TL)), file = log_file, append = TRUE)
    cat(paste("本次使用的是", norm, "范数，即", opt_TL[Norm_idx],'\n'), file = log_file, append = TRUE)
    valueloss_SpecNorm <- value_loss(DeltaDetect, SigmaX = SigmaX_test, SigmaY = SigmaY_test)
    loss_matvalue <- c(i, loss_matvalue, valueloss_SpecNorm)  # length(vec)=8
    
    if(i == 1){            # Target一整个代入Dtrace用于计算loss
      return(list(loss_matvalue, delta = DeltaDetect, Dpmdtl = ret, lambda = result.cv$lambda))   #, loss_min = Targ_loss))
    }else{
      return(loss_matvalue)  
    }
  }
  return(loss_values)
}



AuxiCV_Valueloss <- function(X, Y, ny.vec, nx.vec, rho,lam2 = NULL, j, correlation){
  #  i>=2
  n.vec <- 2*nx.vec
  Y.Targ <- Y[1: ny.vec[1],]
  X.Targ <- X[1: nx.vec[1],]
  n_samples <- nx.vec[1]
  third_size <- floor(n_samples / 3)
  #  进行数据切割
  Y_no_first <- Y[(third_size + 1):n_samples, ]
  X_no_first <- X[(third_size + 1):n_samples, ]
  
  Y_no_middle <- rbind(Y[1:third_size, ], Y[(2 * third_size + 1):n_samples, ])
  X_no_middle <- rbind(X[1:third_size, ], X[(2 * third_size + 1):n_samples, ])
  
  Y_no_last <- Y[1:(2 * third_size), ]
  X_no_last <- X[1:(2 * third_size), ]
  
  folds <- list(
    list(X_train = X_no_first, Y_train = Y_no_first, X_test = X[1:third_size, ], Y_test = Y[1:third_size, ]),
    list(X_train = X_no_middle, Y_train = Y_no_middle, X_test = X[(third_size + 1):(2 * third_size), ], Y_test = Y[(third_size + 1):(2 * third_size), ]),
    list(X_train = X_no_last, Y_train = Y_no_last, X_test = X[(2 * third_size + 1):n_samples, ], Y_test = Y[(2 * third_size + 1):n_samples, ])
  )
  
  loss_values <- rep(NULL,3)
  for (i in 1:3) {
    fold <- folds[[i]]
    Auxi_X <- X[(sum(nx.vec[1:(j-1)]) + 1):sum(nx.vec[1:j]), ]
    Auxi_Y <- Y[(sum(ny.vec[1:(j-1)]) + 1):sum(ny.vec[1:j]), ]
    if(correlation){               # cor(X)获得的是列与列之间的相关矩阵
      SigmaX.list <- list(cor(fold$X_train), cor(Auxi_X))
      SigmaY.list <- list(cor(fold$Y_train), cor(Auxi_Y))
      
      SigmaX_test <- cor(fold$X_test)
      SigmaY_test <- cor(fold$Y_test)
    }  # 求
    else{
      SigmaX.list <- list(cov(fold$X_train), cov(Auxi_X))
      SigmaY.list <- list(cov(fold$Y_train), cov(Auxi_Y))
      
      SigmaX_test <- cov(fold$X_test)
      SigmaY_test <- cov(fold$Y_test)
    }
    
    ny.vec[1] <- nx.vec[1] <- nrow(fold$X_train)
    n.vec[1] <- nx.vec[1]+ny.vec[1]
    
    ### 源代码
    # 2/3Targ数据集和1个Auxi数据集应该先加权代入Dtrace获得ΔA，然后在ΔA周围找一个ΔT
    # wgt.mtd.idx的具体取值并不重要，当只有一个Auxi集时，只按照样本量加权
    Dts_TargAuxiCV <- Delta_SigWgt(SigmaX.list, SigmaY.list, n.vec[c(1,j)], wgt.mtd.idx = 1, rho, lam2 = NULL,nlambda = NULL, opt_needed = F)
    {
      log_file <- file(paste0("logfile_", j, ".txt"), open = "a")
      writeLines("这里没有问题", log_file)
      close(log_file)
    }  # 并行空间检查是否有问题
    
    DeltaA_Est <- Dts_TargAuxiCV$DeltaA_Est
    {
      wb <- createWorkbook()
      addWorksheet(wb,'DeltaA_Est')
      writeData('DeltaA_Est_',DeltaA_Est)
      saveWorkbook(wb, paste('DeltaA_Est_',j))
    }  # 将DeltaA_Est写进xlsx中
    
    
    Oracle_Auxi_Otc <- Mtd_3rd_MNO(SigmaX.list[[1]], SigmaY.list[[1]], DeltaA_Est, 2*nx.vec[c(1,j)], Orac_Detect=F)  
    
    loss_vec <- lapply(Oracle_Auxi_Otc$DiffNet.ret.list, value_loss, SigmaX = SigmaX_test, SigmaY = SigmaY_test )
    loss_values[i] <- min(loss_vec)
  }
  
  loss_values_Mean <-  mean(as.numeric(loss_values))
  {
    # for(norm.idx in 1:6){
    #   DeltaBest.idx <-dpmdtl.ic(SigmaX_test,SigmaY_test, ret,nSum,penalty)[[norm.idx]]
    #   loss <- loss(ret[[DeltaBest.idx]], SigmaX_test, SigmaY_test)[[norm.idx]]
    #   Targ_loss <- c(Targ_loss,loss)
    #   loss_values[[i]] <- Targ_loss
    # }
  }  # matloss的计算_已注释
  
  return(loss_values_Mean)   # 返回的是一个num
}



########## OracleDtetct 函数 #############
AuxiCV_Matloss <- function(X, Y, nx.vec, ny.vec,CDeltaA, CMNO, rho,lam2 = NULL, j, correlation, 
                           tuning = 'aic', norm1, norm2, lambda =NULL, nlambda = 10,
                           lambda.min.ratio = NULL,shrink=NULL,prec=0.001){
  #  i>=2
  n.vec <- 2*nx.vec
  X.Targ <- X[1: nx.vec[1],]
  Y.Targ <- Y[1: ny.vec[1],]
  n_samples <- (nx.vec[1]+ny.vec[1])/2
  third_size <- floor(n_samples / 3)

  X_no_first <- X[(third_size + 1):n_samples, ]
  Y_no_first <- Y[(third_size + 1):n_samples, ]
  
  X_no_middle <- rbind(X[1:third_size, ], X[(2 * third_size + 1):n_samples, ])
  Y_no_middle <- rbind(Y[1:third_size, ], Y[(2 * third_size + 1):n_samples, ])
  
  X_no_last <- X[1:(2 * third_size), ]
  Y_no_last <- Y[1:(2 * third_size), ]
  
  folds <- list(
    list(X_train = X_no_first, Y_train = Y_no_first, X_test = X[1:third_size, ], Y_test = Y[1:third_size, ]),
    list(X_train = X_no_middle, Y_train = Y_no_middle, X_test = X[(third_size + 1):(2 * third_size), ], Y_test = Y[(third_size + 1):(2 * third_size), ]),
    list(X_train = X_no_last, Y_train = Y_no_last, X_test = X[(2 * third_size + 1):n_samples, ], Y_test = Y[(2 * third_size + 1):n_samples, ])
  )
  Auxi_X <- X[(sum(nx.vec[1:(j-1)]) + 1):sum(nx.vec[1:j]), ]
  Auxi_Y <- Y[(sum(ny.vec[1:(j-1)]) + 1):sum(ny.vec[1:j]), ]
  
  Norms <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
  Norm1_idx <- match(norm1, Norms)
  Norm2_idx <- match(norm2, Norms)
  loss_values <- DeltaA_Est.list <- DeltaTLNearA.list <- vector('list', 3)
  
  for (i in 1:3) {
    fold <- folds[[i]]
    if(correlation){               # cor(X)获得的是列与列之间的相关矩阵
      SigmaX.list <- list(cor(fold$X_train), cor(Auxi_X))
      SigmaY.list <- list(cor(fold$Y_train), cor(Auxi_Y))
      SigmaX_test <- cor(fold$X_test)
      SigmaY_test <- cor(fold$Y_test)
    }else{
      SigmaX.list <- list(cov(fold$X_train), cov(Auxi_X))
      SigmaY.list <- list(cov(fold$Y_train), cov(Auxi_Y))
      SigmaX_test <- cov(fold$X_test)
      SigmaY_test <- cov(fold$Y_test)
    }
    
    nx.vec[1] <- nrow(fold$X_train)
    ny.vec[1] <- nrow(fold$Y_train)
    nx_test <- nrow(fold$X_test)
    ny_test <- nrow(fold$Y_test)
    # 2/3Targ数据集和1个Auxi数据集应该先加权代入Dtrace获得ΔA，然后在ΔA周围找一个ΔT
    # wgt.mtd.idx的具体取值并不重要，当只有一个Auxi集时，只按照样本量加权
    
    #### 预制λ和各参数,最终需要并到Delta_SigWgt中去
    if(F){ wgt_otc <- Sig_Weight(SigmaX.list, SigmaY.list, nx.vec,ny.vec, wgt.mtd.idx=1)
      SigmaX.A.wgt <- wgt_otc$SigmaX.A.wgt            # 没有和TargetΣ进行最后一步的数量加权
      SigmaY.A.wgt <- wgt_otc$SigmaY.A.wgt
      e <- SigmaY.A.wgt-SigmaX.A.wgt; lambda.min.ratio.DeltaA <- 0.1; shrink <- 1.5; prec.DeltaA <- 0.01; nlambda.DeltaA = 10   # 后期设置nlambda = 20
      lambda.max <- 1.5*max(abs(e))   # 变为原来一半
      lambda.min <- lambda.min.ratio.DeltaA*lambda.max;  # 变为一半
      lambda.DeltaA <- exp(seq(log(lambda.max),log(lambda.min),
                        length=nlambda.DeltaA));      
    }   # 参数变化，都写进下面的函数里了 
    # lambda.DeltaA <- lambda.DeltaA - shrink*prec     # 这一步delta.sig.wgt函数中会进行
    # 相当于将lambda.max变为原来一半，同时增大lambda.min.ratio.DeltaA为两倍，使得lambda.min不变
    Dts_TargAuxiCV <- Delta_SigWgt(SigmaX.list=SigmaX.list, SigmaY.list=SigmaY.list, nx.vec=nx.vec[c(1,j)], ny.vec=ny.vec[c(1,j)],
                                  tuning=tuning, wgt.mtd.idx = 1, rho=rho, lambda = NULL, nlambda = 10,
                                  lambda.min.ratio = 0.04,shrink=1.5, prec=0.01, norm = norm1, CDeltaA = CDeltaA)     # 需要事先输出10个λ的范围
    DeltaA_Est.list[[i]] <- DeltaA_Est <- Dts_TargAuxiCV$DeltaA_Est
    # save_matrices_to_excel(Dts_TargAuxiCV$DiffNet.ret.list,paste('DeltaARet.Sigwgt.list_',j,'_',i,'.xlsx'))
    
    #### 此处需要设置λ变大，增大ΔTL的稀疏度
    ## 需要将lambda.max变为原来2倍，lambda.min.ratio.DeltaA不变，使得lambda.min也增至两倍
    if(F){ 
      e <- SigmaY.list[[1]]-SigmaX.list[[1]]; lambda.min.ratio.DeltaTL <- 0.04; shrink <- 1.5; prec.DeltaTL <- 0.001; nlambda = 10
      lambda.max <- 3*max(abs(e))   # 变为原来一半
      lambda.min <- lambda.min.ratio.DeltaTL*lambda.max;  # 变为一半
      lambda.DeltaTL <- exp(seq(log(lambda.max),log(lambda.min),
                               length=nlambda));      
      # lambda.DeltaTL <- lambda.DeltaTL - shrink*prec     # 这一步delta.sig.wgt函数中会进行
    }
    Oracle_Auxi_Otc <- Mtd_3rd_MNO(TSigmaX=SigmaX.list[[1]], TSigmaY=SigmaY.list[[1]], DeltaA_Est=DeltaA_Est, nx=nrow(fold$X_train), ny=nrow(fold$Y_train),
                                   norm2=norm2,tuning=tuning, lambda=NULL, nlambda=10, lambda.min.ratio=0.3, rho=rho, shrink=1.5, prec=0.005, CMNO=CMNO)  # ########### 注意这里有做改动
    DiffNet.ret.list <- Oracle_Auxi_Otc$DiffNet.ret.list
    # save_matrices_to_excel(DiffNet.ret.list,paste('DiffNet.ret.list_',j,'_',i,'.xlsx'))
    opt_TL <- Oracle_Auxi_Otc$opt
    
    if(T){
      log_file <- file(paste0('OracDetect_norm1=',norm1 ,'_norm2=',norm2,"_logfile_", j, ".txt"), open = "a")
      writeLines(paste('这是第',j,'个辅助集下的第',i,'次计算'), log_file)
      writeLines(paste('correlation = ', correlation), log_file)
      
      
      writeLines(paste('选取DeltaA_Est阶段,lambda='), log_file)
      writeLines(paste(as.vector(Dts_TargAuxiCV$lam2.list),collapse = "   "), log_file)
      
      writeLines(paste('获得的opt_Sigwgt'), log_file)
      writeLines(paste(Dts_TargAuxiCV$opt,collapse = " "), log_file)
      writeLines(paste('从SigmaWeight_Dtrace中选取DeltaA_Est：', norm1, '范数'), log_file)      
      writeLines(paste('本次交叉验证计算选择的opt_Sigwgt[Norm1_idx],是', as.character(Dts_TargAuxiCV$opt[Norm1_idx])), log_file)
      writeLines('--------------------', log_file)
      
      writeLines(paste('根据DeltaA_Est选取DeltaTL阶段,lambda='), log_file)
      writeLines(paste(as.vector(Oracle_Auxi_Otc$lam2.list),collapse = "   "), log_file)
      
      writeLines(paste('从λ|delta-deltaA_Est|运算中获得的opt_TL：'), log_file)
      writeLines(paste(opt_TL, collapse = " "), log_file)
      writeLines(paste('从DletaA_Est中选取ΔTL：', norm2, '范数'), log_file)
      writeLines(paste('本次交叉验证计算选择的opt_TL[Norm2_idx],是', as.character(opt_TL[Norm2_idx])), log_file)
      close(log_file)
    }  # 判断代码是否有问题
    DeltaTLNearA.list[[i]] <- DeltaDetect <- DiffNet.ret.list[[opt_TL[Norm2_idx]]]
    
    # 现在将DeltaTL代入lossNorm(纯loss函数,前两侧从ret中获得Δ需要用dpmdtl.ic函数)，获得一个loss，三折取平均
    # 将这6个范数值+valueloss_norm2范数下の值全部输出
    loss_CV <- loss(DeltaDetect,SigmaX_test, SigmaY_test)  # 返回的是6_norm_vec
    # DeltaDetect <- ifelse(abs(DeltaDetect) >= 0.001, sign(DeltaDetect), 0)
    valueloss_SpecNorm <- value_loss(DeltaDetect, SigmaX = SigmaX_test, SigmaY = SigmaY_test)
    loss_CV <- c(loss_CV, valueloss_SpecNorm)
    
    if(T){
      log_file <- file(paste0('OracDetect_norm1=',norm1 ,'_norm2=',norm2,"_logfile_", j, ".txt"), open = "a")
      writeLines(paste('这是第',j,'个辅助集下的第',i,'次计算获得的ΔTL的6_norms + valueloss'), log_file)
      writeLines(paste(loss_CV,collapse = ' '), log_file)
      writeLines('--------------------------------------------------------------------------------------', log_file)
      close(log_file)
    }  # 判断代码是否有问题
    
    loss_CV <- round(loss_CV, 6)
    loss_values[[i]] <- loss_CV
    
    {
      original_dir <- getwd()
      folder_name <- paste0("DiffNet_logfile_", j)
      if (!dir.exists(folder_name)) {
        dir.create(folder_name)  # 创建文件夹
      }
      setwd(folder_name)
      save_matrices_to_excel(Dts_TargAuxiCV$DiffNet.ret.list, paste0('DeltaARet.Sigwgt.list_', j, '_', i, '.xlsx'))
      save_matrices_to_excel(DiffNet.ret.list, paste0('DiffNet.ret.list_', j, '_', i, '.xlsx'))
      setwd(original_dir)
    }   # 创建文件夹放置DeltaARet.list和DiffNet.ret.list
  }    # 三折交叉验证结束

  
  loss_values_df <- data.frame(do.call(rbind, loss_values))
  colnames(loss_values_df) <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'valueloss')
  {
    DeltaA_Est.list <- lapply(DeltaA_Est.list, function(x) {
      x[abs(x) < 0.001] <- 0
      return(x)
    })
    DeltaTLNearA.list <- lapply(DeltaTLNearA.list, function(x) {
      x[abs(x) < 0.001] <- 0
      return(x)
    })
    
    wb <- createWorkbook()
    addWorksheet(wb,'DeltaTLNearA_1')
    writeData(wb, 'DeltaTLNearA_1',DeltaTLNearA.list[[1]])
    addWorksheet(wb,'DeltaA_Est_1')
    writeData(wb, 'DeltaA_Est_1',DeltaA_Est.list[[1]])

    addWorksheet(wb,'DeltaTLNearA_2')
    writeData(wb, 'DeltaTLNearA_2',DeltaTLNearA.list[[2]])
    addWorksheet(wb,'DeltaA_Est_2')
    writeData(wb, 'DeltaA_Est_2',DeltaA_Est.list[[2]])

    addWorksheet(wb,'DeltaTLNearA_3')
    writeData(wb, 'DeltaTLNearA_3',DeltaTLNearA.list[[3]])
    addWorksheet(wb,'DeltaA_Est_3')
    writeData(wb, 'DeltaA_Est_3',DeltaA_Est.list[[3]])
    
    addWorksheet(wb,'loss_df')
    writeData(wb, 'loss_df',loss_values_df)
    saveWorkbook(wb, paste('DeltaA_DeltaTL_',j,'_.xlsx'))
  }  # 将DeltaA_Est写进xlsx中,Δ[abs(Δ)<0.001]<-0
  
  
  if(T){
    log_file <- file(paste0('OracDetect_norm1=',norm1 ,'_norm2=',norm2,"_logfile_", j, ".txt"), open = "a")
    loss_values_structure <- capture.output(str(loss_values_df))
    write.table(loss_values_df, log_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
    close(log_file)
  }  # 判断代码是否有问题
  
  loss_values_Mean <- (loss_values[[1]] + loss_values[[2]] + loss_values[[3]])/3
  loss_values_Mean <- c(j, loss_values_Mean)
  
  return(loss_values_Mean)   # 返回的是一个长度为8的vec，(index, 6_norms_vec, valuelossMean)
}

process_Dpmdtl_parallel <- function(X.list, Y.list, nx.vec, ny.vec, tuning) {
  no_cores <- detectCores() - 1
  cl <- makeCluster(no_cores)
  clusterExport(cl, varlist = c('X.list', 'Y.list', "nx.vec", "ny.vec", "tuning"), envir = environment())
  
  Encoding_Code_path <- Sys.getenv('Encoding_Code_path')
  clusterExport(cl, "Encoding_Code_path", envir = environment())  # 关键！
  
  clusterEvalQ(cl, {source(file.path(Encoding_Code_path, 'Orig_loss_Func', 'Dtrace_Functions_revised.R'))})  # ——选取使得Value_loss最小的Δ
  log_file <- "Dpmdtl_parallel_logfile.txt"
  if (file.exists(log_file)) {
    file.remove(log_file)  # 如果文件存在，删除它（如果你希望重新开始写日志）
  }
  process_single <- function(i) {
    Otc <- Dpmdtl(X.list[[i]], Y.list[[i]], lambda=NULL, nlambda=10, lambda.min.ratio=NULL,
                  rho=NULL, shrink=NULL, prec=0.001, correlation=TRUE, tuning=tuning)
    cat(paste0("Iteration ", i, ": opt = ", paste(Otc$opt, collapse = " "), "\n"), 
        file = log_file, append = TRUE)
    if(i==1){
      list(SigmaX = Otc$SigmaX, SigmaY = Otc$SigmaY, Delta = Otc$Dpmdtl[[Otc$opt[[5]]]],# 用tuning的F范数做汉明排序
           Delta_Dtrace_ret=Otc$Dpmdtl, lambda_Dtrace = Otc$lambda, opt = Otc$opt )   # Delta = Otc$Dpmdtl[[Otc$opt[1]]])  以max范数为标准选择Δ
    }else{
      list(SigmaX = Otc$SigmaX, SigmaY = Otc$SigmaY, Delta = Otc$Dpmdtl[[Otc$opt[[5]]]], opt = Otc$opt)}
  }
  results <- parLapply(cl, 1:length(nx.vec), process_single)
  stopCluster(cl)
  SigmaX.list <- lapply(results, function(res) res$SigmaX)
  SigmaY.list <- lapply(results, function(res) res$SigmaY)
  Delta.list <- lapply(results, function(res) res$Delta)
  list(Delta.list = Delta.list, SigmaX.list = SigmaX.list, SigmaY.list = SigmaY.list,
       Delta_Dtrace_ret = results[[1]]$Delta_Dtrace_ret, lambda_Dtrace = results[[1]]$lambda_Dtrace, opt_Targ = results[[1]]$opt)
}

Sigma_Count <- function(X,Y,nx.vec,ny.vec,correlation){
  SigmaX.list <- SigmaY.list <- vector('list', length(nx.vec))
  for(i in seq_along(nx.vec)){
    startX <- if (i == 1) 1 else sum(nx.vec[1:(i-1)]) + 1
    endX <- sum(nx.vec[1:i])
    startY <- if (i == 1) 1 else sum(ny.vec[1:(i-1)]) + 1
    endY <- sum(ny.vec[1:i])
    if(correlation){
      SigmaX <- cor(X[startX:endX,])
      SigmaY <- cor(Y[startY:endY,])
    }else{
      SigmaX <- cov(X[startX:endX,])
      SigmaY <- cov(Y[startY:endY,])
    }
    SigmaX.list[[i]] <- SigmaX
    SigmaY.list[[i]] <- SigmaY
  }
list(SigmaX.list = SigmaX.list, SigmaY.list = SigmaY.list )
}


KMeans_OracDet <- function(C0, Targloss, rms, OracDet_loss, norm = 'l1_row') {
  A.orac.idx <- c(); K <- length(OracDet_loss);OracDet_loss <- as.numeric(OracDet_loss)
  # Norms <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
  # Norm_idx <- match(norm, Norms)
  # Norm_idx <- ifelse(is.na(Norm_idx),3, Norm_idx)
  # cat('本次采用', norm, '范数来检测Oracle集\n')

  # Thres <- ifelse(Targloss >= 0, Targloss * C0, Targloss / C0)
  # Thres <- abs(C0 * as.numeric(Targloss))
  Thres <- as.numeric(Targloss)+C0*rms
  
  kmeans_result <- kmeans(OracDet_loss, centers = 2)
  clusters <- kmeans_result$cluster
  mean_cluster1 <- mean(OracDet_loss[clusters == 1])
  mean_cluster2 <- mean(OracDet_loss[clusters == 2])
  # 输出均值并同步输出索引
  cat('Targloss = ', Targloss,'  rms = ',rms,'\n')
  cat('Thres = ', Thres, '\n')
  cat('mean_cluster1 =', mean_cluster1, '索引为：', which(clusters == 1), '\n')
  cat('mean_cluster2 =', mean_cluster2, '索引为：', which(clusters == 2), '\n')
  
  # 判断是否全部属于 Oracle Set 或 Non-Oracle Set
  if (max(mean_cluster1, mean_cluster2) < Thres) {
    A.orac.idx <- 1:K  # 全部属于 Oracle Set
    cat('所有样本都属于 Oracle Set\n')
    return(A.orac.idx)  
  } else if (min(mean_cluster1, mean_cluster2) >= Thres) {
    A.orac.idx <- NULL  # 全部属于 Non-Oracle Set
    return(A.orac.idx)  
    cat('没有样本属于 Oracle Set\n')
  } else { 
    # Orac + Non-Oracle，选择均值较小的聚类作为 Oracle Set
    if (mean_cluster1 < mean_cluster2) {
      A.orac.idx <- which(clusters == 1)
    }else{A.orac.idx <- which(clusters == 2)}
    return(A.orac.idx)  
  }
}



# 依然需要判断如何解决AllNonOracle和AllOracle识别问题
# TargVal是个常数 ，OracDet_loss是K个loss值，值loss，不是矩阵的范数loss
KMeans_LossVal <- function(C0, TargVal, OracDet_loss, norm = 'l1_row') {
  A.orac.idx <- c(); K <- length(OracDet_loss);OracDet_loss <- as.numeric(OracDet_loss)
  # Norms <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
  # Norm_idx <- match(norm, Norms)
  # Norm_idx <- ifelse(is.na(Norm_idx),3, Norm_idx)
  cat('本次采用', norm, '范数来检测Oracle集\n')
  Thres <- abs(C0 * as.numeric(TargVal))
  cat('Threshold is ', Thres,'\n')
  
  kmeans_result <- kmeans(OracDet_loss, centers = 2)
  clusters <- kmeans_result$cluster
  mean_cluster1 <- mean(OracDet_loss[clusters == 1])
  mean_cluster2 <- mean(OracDet_loss[clusters == 2])
  # 输出均值并同步输出索引
  cat('mean_cluster1 =', mean_cluster1, '索引为：', which(clusters == 1), '\n')
  cat('mean_cluster2 =', mean_cluster2, '索引为：', which(clusters == 2), '\n')
  
  # 判断是否全部属于 Oracle Set 或 Non-Oracle Set
  if (max(mean_cluster1, mean_cluster2) + Thres <= 0) {   ##### Prob Here!
    A.orac.idx <- 1:K  # 全部属于 Oracle Set
    cat('所有样本都属于 Oracle Set\n')
    return(A.orac.idx)  
  } else if (min(mean_cluster1, mean_cluster2) + Thres > 0 ) {       ##### Prob Here!
    A.orac.idx <- NULL  # 全部属于 Non-Oracle Set
    return(A.orac.idx)  
    cat('没有样本属于 Oracle Set\n')
  } else { 
    # Orac + Non-Oracle，选择均值较小的聚类作为 Oracle Set
    if (mean_cluster1 < mean_cluster2) {
      A.orac.idx <- which(clusters == 1)
    }else{A.orac.idx <- which(clusters == 2)}
    return(A.orac.idx)  
  }
}

# 非聚类，线性阈值，Oracle <=Thres, NonOracle > Thres
HardLine_OracDet <- function(C0, sigmaCV, auxi_vec, norm = 'max'){
  cat('采用', norm, '来检测Oracle集\n')
  cat('sigmaCV = ', sigmaCV,'\n')
  sigmaCV <- as.numeric(sigmaCV)
  Thres <- C0*sigmaCV    # sigmaCV一定是正数
  cat('Thres =', Thres,'\n')
  Orac_idx <- which(auxi_vec - Thres<=0)
  return(Orac_idx)
}




## =================== Δ.TL_Gns_df =============================

##  与Tdelta进行比较，产生

fitness.te <- function(delta.TL, Tdelta) {
  tau <- 1e-3
  delta.TL <- ifelse(abs(delta.TL) >= tau, 1, 0)  # 将普通矩阵转换为0和1的二值矩阵
  Tdelta <- ifelse(abs(Tdelta) >= tau, 1, 0)
  
  delta.TL.vec <- as.vector(delta.TL)
  Tdelta.vec <- as.vector(Tdelta)
  
  TP <- sum(delta.TL.vec == 1 & Tdelta.vec == 1)
  TN <- sum(delta.TL.vec == 0 & Tdelta.vec == 0)
  FP <- sum(delta.TL.vec == 1 & Tdelta.vec == 0)
  FN <- sum(delta.TL.vec == 0 & Tdelta.vec == 1)
  
  TPR <- TP / (TP + FN)  # True Positive Rate，即Recall召回率, TPR = Recall
  TNR <- TN / (TN + FP)  # True Negative Rate
  TDR <- TP / (TP + FP)  # True Discovery Rate，即Precision精确率, TDR = Precision
  FDR <- FP / (TP + FP)  # False Discovery Rate
  FPR <- FP / (FP + TN)  # False Positive Rate
  F1 <- 2 * TP / (2 * TP + FP + FN) # F1 Score
  Accuracy <- (TP + TN) / (TP + TN + FP + FN)  # Accuracy
  Precision <- TDR  # Precision is the same as TDR
  
  # 返回一个数据框
  data.frame(
    TP = TP, 
    TN = TN, 
    FP = FP, 
    FN = FN, 
    TPR = TPR, 
    TNR = TNR, 
    TDR = TDR, 
    FDR = FDR, 
    FPR = FPR, 
    F1 = F1, 
    Accuracy = Accuracy, 
    Precision = Precision
  )
}


Fitness.Est <- function(deltaTL.outcome.mtd, Tdelta, method.vec) {
  n.mtd <- length(deltaTL.outcome.mtd)
  TPR.vec <- TNR.vec <- TDR.vec <- FDR.vec <- FPR.vec <- F1.vec <- Accuracy.vec <- Precision.vec <- numeric(n.mtd)
  TP.vec <- FN.vec <- TN.vec <- FP.vec <- numeric(n.mtd)
  
  for (i in 1:n.mtd) {
    delta <- deltaTL.outcome.mtd[[i]]
    Goodness <- fitness.te(delta, Tdelta)
    
    TPR.vec[i] <- Goodness$TPR  
    TNR.vec[i] <- Goodness$TNR
    TDR.vec[i] <- Goodness$TDR
    FDR.vec[i] <- Goodness$FDR
    FPR.vec[i] <- Goodness$FPR
    F1.vec[i] <- Goodness$F1
    Accuracy.vec[i] <- Goodness$Accuracy
    Precision.vec[i] <- Goodness$Precision
    TP.vec[i] <- Goodness$TP
    TN.vec[i] <- Goodness$TN
    FP.vec[i] <- Goodness$FP
    FN.vec[i] <- Goodness$FN
  }
  
  fitness.otc <- data.frame(
    Method = method.vec, 
    TP = TP.vec, 
    TN = TN.vec, 
    FP = FP.vec, 
    FN = FN.vec, 
    TPR = TPR.vec, 
    TNR = TNR.vec, 
    TDR = TDR.vec, 
    FDR = FDR.vec, 
    FPR = FPR.vec, 
    F1 = F1.vec, 
    Accuracy = Accuracy.vec, 
    Precision = Precision.vec
  )
  
  return(fitness.otc)
}

Fitness.Est.lam2list <- function(delta.TL.list, Tdelta, lam2.list) {
  n.mtd <- length(delta.TL.list)  # 获取 delta.TL.list 的长度
  # 一行代码直接覆盖
  delta.TL.list <- lapply(delta.TL.list, function(x) { diag(x) <- 0; x })
  TPR.vec <- TNR.vec <- TDR.vec <- FDR.vec <- FPR.vec <- F1.vec <- Accuracy.vec <- Precision.vec <- numeric(n.mtd)
  TP.vec <- FN.vec <- TN.vec <- FP.vec <- numeric(n.mtd)
  
  # 提取 Tdelta 的上三角部分
  upper_tri_indices <- upper.tri(Tdelta)
  Tdelta_upper <- Tdelta[upper_tri_indices]
  
  for (i in 1:n.mtd) {
    delta <- delta.TL.list[[i]]
    # Goodness <- fitness.te(delta, Tdelta)
    
    delta_upper <- delta[upper_tri_indices]  # 只比较上三角函数的GNS
    Goodness <- fitness.te(delta_upper, Tdelta_upper)  # 代入的是向量
    
    TPR.vec[i] <- Goodness$TPR  
    TNR.vec[i] <- Goodness$TNR
    TDR.vec[i] <- Goodness$TDR
    FDR.vec[i] <- Goodness$FDR
    FPR.vec[i] <- Goodness$FPR
    F1.vec[i] <- Goodness$F1
    Accuracy.vec[i] <- Goodness$Accuracy
    Precision.vec[i] <- Goodness$Precision
    TP.vec[i] <- Goodness$TP
    TN.vec[i] <- Goodness$TN
    FP.vec[i] <- Goodness$FP
    FN.vec[i] <- Goodness$FN
  }
  
  fitness.otc <- data.frame(
    Lam2 = format(lam2.list, scientific = FALSE),
    # Lam2 = lam2.list,
    TP = TP.vec, 
    TN = TN.vec, 
    FP = FP.vec, 
    FN = FN.vec, 
    TPR = TPR.vec, 
    TNR = TNR.vec, 
    TDR = TDR.vec, 
    FDR = FDR.vec, 
    FPR = FPR.vec, 
    F1 = F1.vec, 
    Accuracy = Accuracy.vec, 
    Precision = Precision.vec
  )
  return(fitness.otc)
}



# 多次重复，获取平均TP,TN,FP,FN,重新计算TPR、TDR、FPR、FDR和绘制PR曲线
average_performance_tables <- function(Mat.list) {
  
  # 检查输入
  if (!is.list(Mat.list) || length(Mat.list) == 0) {
    stop("Mat.list 必须是非空的 list")
  }
  
  m <- length(Mat.list)
  n <- length(Mat.list[[1]])   # 假设每个重复都有相同数量的阈值表
  
  # 验证结构一致性（可选但推荐）
  for (i in seq_len(m)) {
    if (length(Mat.list[[i]]) != n) {
      stop(sprintf("第 %d 个重复的表格数量与第一个不一致", i))
    }
    for (j in seq_len(n)) {
      if (!all(c("TP", "TN", "FP", "FN") %in% names(Mat.list[[i]][[j]]))) {
        stop(sprintf("Mat.list[[%d]][[%d]] 缺少 TP/TN/FP/FN 列", i, j))
      }
    }
  }
  
  # 最终输出的 list，长度为 n
  result <- vector("list", length = n)
  
  # 对每一个阈值位置（1 到 n）进行平均
  for (j in seq_len(n)) {
    
    # 收集所有重复的第 j 个表格的 TP TN FP FN
    TP_mat <- do.call(rbind, lapply(Mat.list, function(rep) rep[[j]]$TP))
    TN_mat <- do.call(rbind, lapply(Mat.list, function(rep) rep[[j]]$TN))
    FP_mat <- do.call(rbind, lapply(Mat.list, function(rep) rep[[j]]$FP))
    FN_mat <- do.call(rbind, lapply(Mat.list, function(rep) rep[[j]]$FN))
    
    # 计算平均的混淆矩阵（每列平均）
    avg_TP <- colMeans(TP_mat)
    avg_TN <- colMeans(TN_mat)
    avg_FP <- colMeans(FP_mat)
    avg_FN <- colMeans(FN_mat)
    
    # 创建平均后的混淆矩阵 data.frame
    avg_conf <- data.frame(
      TP = avg_TP,
      TN = avg_TN,
      FP = avg_FP,
      FN = avg_FN
    )
    
    # 计算所有派生指标（逐行计算）
    avg_metrics <- data.frame(
      TPR = avg_conf$TP / (avg_conf$TP + avg_conf$FN),
      TNR = avg_conf$TN / (avg_conf$TN + avg_conf$FP),
      Precision = avg_conf$TP / (avg_conf$TP + avg_conf$FP),     # 新增 Precision
      Accuracy  = (avg_conf$TP + avg_conf$TN) / 
        (avg_conf$TP + avg_conf$TN + avg_conf$FP + avg_conf$FN),  # 新增 Accuracy
      TDR       = avg_conf$TP / (avg_conf$TP + avg_conf$FP),     # 保持原 TDR（即 Precision 的别名）
      FDR       = avg_conf$FP / (avg_conf$TP + avg_conf$FP),
      FPR       = avg_conf$FP / (avg_conf$TN + avg_conf$FP),
      F1        = 2 * avg_conf$TP / (2 * avg_conf$TP + avg_conf$FP + avg_conf$FN)
    )
    
    # 合并混淆矩阵 + 指标
    result[[j]] <- cbind(avg_conf, avg_metrics)
    
    # 如果有 Lam 列（阈值），从第一个重复复制（假设所有重复的阈值相同）
    if ("Lam" %in% names(Mat.list[[1]][[j]])) {
      result[[j]]$Lam <- Mat.list[[1]][[j]]$Lam
    }
    
    # 推荐的列顺序（根据你最初的示例风格，并加入 Accuracy 和 Precision）
    desired_order <- c(
      "Lam", "TP", "TN", "FP", "FN",
      "TPR", "TNR", "Accuracy", "Precision", 
      "TDR", "FDR", "FPR", "F1"
    )
    
    # 只保留存在的列，并按指定顺序排列
    avail_cols <- intersect(desired_order, names(result[[j]]))
    result[[j]] <- result[[j]][, avail_cols, drop = FALSE]
  }
  
  return(result)
}








Combine_All_Results <- function(BDiff_STF_Gns, BDiff_ADMM_Gns, stf_all_Gns, admm_all_Gns, Method_Dtl_re, Method_Dtl_sigma_wgt,
                                A2T.Gns, Biasdelta.Gns, DiffNet_Dts.all.Gns, DiffNet_Data_Pooled.Gns, A2T_OraStruc.Gns, output_file) {
  wb <- createWorkbook()
  # 写入 BDiff_STF_Gns和BDiff_ADMM_Gns 数据
  addWorksheet(wb, "BDiff_Est")
  writeData(wb, sheet = "BDiff_Est", BDiff_STF_Gns)
  
  # 处理 STF 和 ADMM 数据的辅助函数
  process_data <- function(data, sheet_name) {
    average_metrics <- data %>%
      group_by(Lam2) %>%
      summarise(
        Avg_TP = mean(TP),
        Avg_TN = mean(TN),
        Avg_FP = mean(FP),
        Avg_FN = mean(FN),
        Avg_TPR = mean(TPR),
        Avg_TNR = mean(TNR),
        Avg_TDR = mean(TDR),
        Avg_FDR = mean(FDR),
        Avg_FPR = mean(FPR),
        Avg_F1 = mean(F1),
        Avg_Accuracy = mean(Accuracy),
        Avg_Precision = mean(Precision)
      )
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet_name, average_metrics)
  }
  # 处理 stf_all_Gns 和 admm_all_Gns 数据
  if(!is.null(stf_all_Gns)) process_data(stf_all_Gns, "STF")
  if(!is.null(admm_all_Gns)) process_data(admm_all_Gns, "ADMM")
  if(!is.null(Method_Dtl_re)) process_data(Method_Dtl_re, "Dtl_re")
  
  
  Method_Dtl_sigma_wgt_sorted <- Method_Dtl_sigma_wgt %>% arrange(as.numeric(Lam2))
  A2T.Gns.sorted <- A2T.Gns %>% arrange(as.numeric(Lam2))
  colnames(Method_Dtl_sigma_wgt_sorted)[-1] <- colnames(A2T.Gns.sorted)[-1] <-colnames(Biasdelta.Gns)[-1] <- colnames(DiffNet_Data_Pooled.Gns)[-1] <- colnames(A2T_OraStruc.Gns)[-1]<- paste0("Avg_", colnames(Method_Dtl_sigma_wgt_sorted)[-1])
  
  addWorksheet(wb, "Sigma_wgt_Dtl")
  writeData(wb, "Sigma_wgt_Dtl", Method_Dtl_sigma_wgt_sorted)
  
  addWorksheet(wb, "A2T")
  writeData(wb, "A2T", A2T.Gns.sorted)
  
  addWorksheet(wb, 'Biasdelta')
  writeData(wb, 'Biasdelta', Biasdelta.Gns)
  
  process_data(DiffNet_Dts.all.Gns, "Dtrace")
  # DiffNet_Data_Pooled.Gns
  DiffNet_Data_Pooled.Gns <- DiffNet_Data_Pooled.Gns %>% arrange(as.numeric(Lam2))
  
  addWorksheet(wb, 'Dtrace_Pooled_Data')
  writeData(wb, 'Dtrace_Pooled_Data', DiffNet_Data_Pooled.Gns)
  
  if(!is.null(A2T_OraStruc.Gns)){
    addWorksheet(wb, "A2T_OraStruc")
    writeData(wb, sheet = "A2T_OraStruc", A2T_OraStruc.Gns)
  }
  
  
  # 保存合并后的 Excel 文件
  saveWorkbook(wb, file = output_file, overwrite = TRUE)
}



DeltaAtoTL_PRAUC <- function(Idx_DeltaNearA, Legend_IdxNearA, DeltaTL_DiffA, KAh, ROC_PR_Otc_File ){
  if(length(Idx_DeltaNearA)!= length(Legend_IdxNearA)){
    stop('DeltaAtoTL.Gns与labels长度不一致！')
  }
  n1 <- length(Idx_DeltaNearA)
  n2 <- length(DeltaTL_DiffA)
  Otc_DeltaNearEstA <- c(Idx_DeltaNearA, DeltaTL_DiffA)
  legend_labels <- c(Legend_IdxNearA, as.character(1:n2))
  colors <- scan(what = "", sep = ",",
                 text = "blue,green,purple,orange,#32CD32,black,red,cyan,#9ACD32,indianred,gold,magenta,pink,#FF6347,#FFD700,#8A2BE2,#00FA9A,#FF1493,#C71585,#2F4F4F,#DAA520,#ADFF2F,#FF0000,#00FF00,#0000FF,#FFFF00,#FF00FF,#00FFFF,#FF7F00,#8B00FF,#FF1493,#32CD32,#FF6347,#FFD700,#C71585,#FF4500,#FF6347,#00FA9A,#ADFF2F,#FF8C00,#8A2BE2,#D2691E,#DAA520,#FF00FF,#FF1493,#C71585,#F0E68C,#7FFF00,#DCDCDC,#DC143C,#1E90FF,#E9967A,#FF69B4,#8A2BE2,#FF4500,#FFFF00,#B22222,#008B8B,#A52A2A,#FF1493,#C0C0C0,#7CFC00,#FF8C00,#8B4513,#F08080,#FF6347,#32CD32,#00BFFF")
  
  shapes <- scan(what = integer(), sep = ",",
                 text = "16,17,18,5,20,21,19,14,13,19,8,3,2,5,7,4,6,9,10,11,12,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54")
  # colors <- c("blue", "green", "purple", "orange", "#32CD32", "black", 
  #             "red", "cyan",  "#9ACD32", "indianred", "gold", "magenta", "pink", 
  #             "#FF6347", "#FFD700", "#8A2BE2", "#00FA9A", "#FF1493", 
  #             "#C71585", "#2F4F4F", "#DAA520", "#ADFF2F",
  #             "#FF0000", "#00FF00", "#0000FF", "#FFFF00", "#FF00FF", 
  #             "#00FFFF", "#FF7F00", "#8B00FF", "#FF1493", "#32CD32", 
  #             "#FF6347", "#FFD700", "#C71585", "#FF4500", "#FF6347", 
  #             "#00FA9A", "#ADFF2F", "#FF8C00", "#8A2BE2", "#D2691E", 
  #             "#DAA520", "#FF00FF", "#FF1493", "#C71585", "#F0E68C", 
  #             "#7FFF00", "#DCDCDC", "#DC143C", "#1E90FF", 
  #             "#E9967A", "#FF69B4", "#8A2BE2", "#FF4500", "#FFFF00", 
  #             "#B22222", "#008B8B", "#A52A2A", "#FF1493", "#C0C0C0", 
  #             "#7CFC00", "#FF8C00", "#8B4513", "#F08080", "#FF6347", 
  #             "#32CD32", "#00BFFF")
  # shapes <- c(16, 17, 18, 5, 20, 21, 19, 14, 13, 19,8, 3, 2, 5, 7, 4, 6, 9, 10, 11,
  #             12, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 
  #             40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54)
  size <- 3  # Adjust point size as needed
  colors <- colors[1:(n1+n2)]
  legend_labels <- legend_labels[1:(n1+n2)]
  shapes <- shapes[1:(n1+n2)]
  
  roc_data <- pr_data <- list()
  
  # 遍历每个选定的sheet，读取数据并保存TPR、FPR和Precision，并加入`sheet`列
  for (i in seq_along(legend_labels)) {
    data <- Otc_DeltaNearEstA[[i]]
    data <- na.omit(data)  # 移除缺失值
    data <- data[complete.cases(data), ]  # 保留完整的数据行
    
    # 检查数据是否为空
    if (nrow(data) > 0) {
      # 如果不为空，则加入到 roc_data 和 pr_data 中
      data$sheet <- factor(legend_labels[i], levels = legend_labels)  # 使用传入的标签顺序
      roc_data[[legend_labels[i]]] <- data[, c("FPR", "TPR", "sheet")]
      pr_data[[legend_labels[i]]] <- data[, c("TPR", "Precision", "sheet")]
    } else {
      # 如果为空，保留标签但不添加数据
      roc_data[[legend_labels[i]]] <- data.frame(FPR = 0, TPR = 0, sheet = factor(legend_labels[i], levels = legend_labels))
      pr_data[[legend_labels[i]]] <- data.frame(TPR = 0, Precision = 0, sheet = factor(legend_labels[i], levels = legend_labels))
    }
  }
  
  # 将所有ROC数据组合到一个数据框中
  roc_data_combined <- do.call(rbind, roc_data)
  roc_data_combined$sheet <- factor(roc_data_combined$sheet, levels = legend_labels)
  ### 绘制ROC曲线 ###
  roc_plot <- ggplot(roc_data_combined, aes(x = FPR, y = TPR, color = sheet)) +
    geom_line(na.rm = TRUE) +  # 去除 NA 的行
    geom_point(aes(shape = sheet), size = size, na.rm = TRUE) +
    scale_color_manual(values = colors, labels = legend_labels) +  # 为不同sheet设置颜色和标签
    scale_shape_manual(values = shapes, labels = legend_labels) +  # 为不同sheet设置形状和标签
    labs(title = paste0("ROC_KAh=",KAh), x = "False Positive Rate (FPR)", y = "True Positive Rate (TPR)") +
    theme_minimal() + 
    theme(legend.title = element_text(size = 12), # 保留图例标题
          legend.text = element_text(size = 10),  # 图例文本大小
          plot.title = element_text(hjust = 0.5, size = 15))  # 保留标题，并设置居中和大小
  
  # 设置白色背景并保存
  roc_plot <- roc_plot + theme_minimal(base_size = 15) +
    theme(panel.background = element_rect(fill = "white"),
          plot.background = element_rect(fill = "white"))
  
  # 保存ROC曲线
  ggsave(filename = paste0("ROC_", ROC_PR_Otc_File,'.png'), plot = roc_plot, width = 8, height = 6)
  
  
  # 将所有PR数据组合到一个数据框中
  pr_data_combined <- do.call(rbind, pr_data)
  pr_data_combined$sheet <- factor(pr_data_combined$sheet, levels = legend_labels)
  ### 绘制PR曲线 ###
  pr_plot <- ggplot(pr_data_combined, aes(x = TPR, y = Precision, color = sheet)) +
    geom_line(na.rm = TRUE) +  # 去除 NA 的行
    geom_point(aes(shape = sheet), size = size, na.rm = TRUE) +
    scale_color_manual(values = colors, labels = legend_labels) +  # 为不同sheet设置颜色和标签
    scale_shape_manual(values = shapes, labels = legend_labels) +  # 为不同sheet设置形状和标签
    labs(title =  paste0("PR_KAh=",KAh), x = "TRUE Positive Rate (TPR)", y = "Precision (1-FDR)") +
    theme_minimal() +
    theme(legend.title = element_text(size = 12), # 保留图例标题
          legend.text = element_text(size = 10),  # 图例文本大小
          plot.title = element_text(hjust = 0.5, size = 15))  # 保留标题，并设置居中和大小
  
  pr_plot <- pr_plot + theme_minimal(base_size = 15) +
    theme(panel.background = element_rect(fill = "white"),
          plot.background = element_rect(fill = "white"))
  
  ggsave(filename = paste0("PR_", ROC_PR_Otc_File,'.png'), plot = pr_plot, width = 8, height = 6)
}

DeltaAtoTL_PRAUC_multi <- function(Idx_DeltaNearA, Legend_IdxNearA, DeltaTL_DiffA, KAh, ROC_PR_Otc_File ){
  if(length(Idx_DeltaNearA)!= length(Legend_IdxNearA)){
    stop('DeltaAtoTL.Gns与labels长度不一致！')
  }
  n1 <- length(Idx_DeltaNearA)
  n2 <- length(DeltaTL_DiffA)
  Otc_DeltaNearEstA <- c(Idx_DeltaNearA, DeltaTL_DiffA)
  legend_labels <- c(Legend_IdxNearA, as.character(1:n2))
  colors <- scan(what = "", sep = ",",
                 text = "blue,green,purple,orange,#32CD32,black,red,cyan,#9ACD32,indianred,gold,magenta,pink,#FF6347,#FFD700,#8A2BE2,#00FA9A,#FF1493,#C71585,#2F4F4F,#DAA520,#ADFF2F,#FF0000,#00FF00,#0000FF,#FFFF00,#FF00FF,#00FFFF,#FF7F00,#8B00FF,#FF1493,#32CD32,#FF6347,#FFD700,#C71585,#FF4500,#FF6347,#00FA9A,#ADFF2F,#FF8C00,#8A2BE2,#D2691E,#DAA520,#FF00FF,#FF1493,#C71585,#F0E68C,#7FFF00,#DCDCDC,#DC143C,#1E90FF,#E9967A,#FF69B4,#8A2BE2,#FF4500,#FFFF00,#B22222,#008B8B,#A52A2A,#FF1493,#C0C0C0,#7CFC00,#FF8C00,#8B4513,#F08080,#FF6347,#32CD32,#00BFFF")
  
  shapes <- scan(what = integer(), sep = ",",
                 text = "16,17,18,5,20,21,19,14,13,19,8,3,2,5,7,4,6,9,10,11,12,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54")
  # colors <- c("blue", "green", "purple", "orange", "#32CD32", "black",
  # "red", "cyan", "#9ACD32", "indianred", "gold", "magenta", "pink",
  # "#FF6347", "#FFD700", "#8A2BE2", "#00FA9A", "#FF1493",
  # "#C71585", "#2F4F4F", "#DAA520", "#ADFF2F",
  # "#FF0000", "#00FF00", "#0000FF", "#FFFF00", "#FF00FF",
  # "#00FFFF", "#FF7F00", "#8B00FF", "#FF1493", "#32CD32",
  # "#FF6347", "#FFD700", "#C71585", "#FF4500", "#FF6347",
  # "#00FA9A", "#ADFF2F", "#FF8C00", "#8A2BE2", "#D2691E",
  # "#DAA520", "#FF00FF", "#FF1493", "#C71585", "#F0E68C",
  # "#7FFF00", "#DCDCDC", "#DC143C", "#1E90FF",
  # "#E9967A", "#FF69B4", "#8A2BE2", "#FF4500", "#FFFF00",
  # "#B22222", "#008B8B", "#A52A2A", "#FF1493", "#C0C0C0",
  # "#7CFC00", "#FF8C00", "#8B4513", "#F08080", "#FF6347",
  # "#32CD32", "#00BFFF")
  # shapes <- c(16, 17, 18, 5, 20, 21, 19, 14, 13, 19,8, 3, 2, 5, 7, 4, 6, 9, 10, 11,
  # 12, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39,
  # 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54)
  size <- 3 # Adjust point size as needed
  colors <- colors[1:(n1+n2)]
  legend_labels <- legend_labels[1:(n1+n2)]
  shapes <- shapes[1:(n1+n2)]
  
  roc_data <- pr_data <- list()
  
  # 遍历每个选定的sheet，读取数据并保存TPR、FPR和Precision，并加入sheet列
  for (i in seq_along(legend_labels)) {
    data <- Otc_DeltaNearEstA[[i]]
    data <- na.omit(data) # 移除缺失值
    data <- data[complete.cases(data), ] # 保留完整的数据行
    
    # 检查数据是否为空
    if (nrow(data) > 0) {
      # 如果不为空，则加入到 roc_data 和 pr_data 中
      data$sheet <- factor(legend_labels[i], levels = legend_labels) # 使用传入的标签顺序
      roc_data[[legend_labels[i]]] <- data[, c("FPR", "TPR", "sheet")]
      pr_data[[legend_labels[i]]] <- data[, c("TPR", "Precision", "sheet")]
    } else {
      # 如果为空，保留标签但不添加数据
      roc_data[[legend_labels[i]]] <- data.frame(FPR = 0, TPR = 0, sheet = factor(legend_labels[i], levels = legend_labels))
      pr_data[[legend_labels[i]]] <- data.frame(TPR = 0, Precision = 0, sheet = factor(legend_labels[i], levels = legend_labels))
    }
  }
  
  # 将所有ROC数据组合到一个数据框中
  roc_data_combined <- do.call(rbind, roc_data)
  roc_data_combined$sheet <- factor(roc_data_combined$sheet, levels = legend_labels)
  ### 绘制ROC曲线 ###
  roc_plot <- ggplot(roc_data_combined, aes(x = FPR, y = TPR, color = sheet)) +
    geom_line(na.rm = TRUE) + # 去除 NA 的行
    geom_point(aes(shape = sheet), size = size, na.rm = TRUE) +
    scale_color_manual(values = colors, labels = legend_labels) + # 为不同sheet设置颜色和标签
    scale_shape_manual(values = shapes, labels = legend_labels) + # 为不同sheet设置形状和标签
    labs(title = paste0("ROC_KAh=",KAh), x = "False Positive Rate (FPR)", y = "True Positive Rate (TPR)") +
    theme_minimal() +
    theme(legend.title = element_text(size = 12), # 保留图例标题
          legend.text = element_text(size = 10), # 图例文本大小
          plot.title = element_text(hjust = 0.5, size = 15)) # 保留标题，并设置居中和大小
  
  # 设置白色背景并保存
  roc_plot <- roc_plot + theme_minimal(base_size = 15) +
    theme(panel.background = element_rect(fill = "white"),
          plot.background = element_rect(fill = "white"))
  
  # 保存ROC曲线
  ggsave(filename = paste0("ROC_", ROC_PR_Otc_File,'.png'), plot = roc_plot, width = 8, height = 6)
  
  
  # 将所有PR数据组合到一个数据框中
  pr_data_combined <- do.call(rbind, pr_data)
  pr_data_combined$sheet <- factor(pr_data_combined$sheet, levels = legend_labels)
  ### 绘制PR曲线 ###
  pr_plot <- ggplot(pr_data_combined, aes(x = TPR, y = Precision, color = sheet)) +
    geom_line(na.rm = TRUE) + # 去除 NA 的行
    geom_point(aes(shape = sheet), size = size, na.rm = TRUE) +
    scale_color_manual(values = colors, labels = legend_labels) + # 为不同sheet设置颜色和标签
    scale_shape_manual(values = shapes, labels = legend_labels) + # 为不同sheet设置形状和标签
    labs(title = paste0("PR_KAh=",KAh), x = "TRUE Positive Rate (TPR)", y = "Precision (1-FDR)") +
    theme_minimal() +
    theme(legend.title = element_text(size = 12), # 保留图例标题
          legend.text = element_text(size = 10), # 图例文本大小
          plot.title = element_text(hjust = 0.5, size = 15)) # 保留标题，并设置居中和大小
  
  pr_plot <- pr_plot + theme_minimal(base_size = 15) +
    theme(panel.background = element_rect(fill = "white"),
          plot.background = element_rect(fill = "white"))
  
  ggsave(filename = paste0("PR_", ROC_PR_Otc_File,'.png'), plot = pr_plot, width = 8, height = 6)
}

draw_l2_error_boxplot <- function(all_results, method_names, iter_num, title = "L2 Error Comparison") {
  K <- length(all_results)
  
  # 重新组织数据结构以便绘图
  # 创建一个数据框：包含条件、方法、误差值
  plot_data <- data.frame()
  
  for(k in 1:K) {
    KAh_average_otc <- all_results[[k]]
    
    for(method_idx in 1:length(method_names)) {
      method_values <- numeric(iter_num)
      
      for(iter_idx in 1:iter_num) {
        data_once <- KAh_average_otc$DeltaNorm_Repeat.list[[iter_idx]]
        method_values[iter_idx] <- data_once[[method_idx]]
      }
      
      # 创建当前方法在当前条件下的数据
      temp_df <- data.frame(
        condition = k,
        method = method_names[method_idx],
        value = method_values
      )
      
      plot_data <- rbind(plot_data, temp_df)
    }
  }
  
  # 计算每个条件和方法的均值和标准差（用于误差棒）
  library(dplyr)
  
  summary_data <- plot_data %>%
    group_by(condition, method) %>%
    summarise(
      mean_value = mean(value),
      sd_value = sd(value),
      .groups = 'drop'
    )
  
  # 绘图
  library(ggplot2)
  
  # 定义颜色方案：参考图中的橙色和青色
  # naive-Lasso 对应橙色，A_h-Trans-GLM 对应青色
  color_values <- c("#E74C3C", "#1ABC9C", "#3498DB", "#9B59B6", "#F39C12")  # 橙  # 红、青、蓝、紫
  names(color_values) <- method_names
  
  p <- ggplot(summary_data, aes(x = condition, y = mean_value, color = method)) +
    # 绘制误差棒（均值 ± 标准差）
    geom_errorbar(aes(ymin = mean_value - sd_value, ymax = mean_value + sd_value), 
                  width = 0.2, linewidth = 0.8) +
    # 绘制折线
    geom_line(linewidth = 1.2) +
    # 绘制点
    geom_point(size = 3, fill = "white", shape = 21, stroke = 1.2) +
    # 设置坐标轴
    scale_x_continuous(breaks = 1:K, labels = 1:K) +
    # 设置颜色
    scale_color_manual(values = color_values) +
    # 标签和主题
    labs(
      title = title,
      x = "K",
      y = "l2-Estimation error",
      color = "methods"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 11),
      legend.key.size = unit(1.2, "lines"),
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.title = element_text(size = 12, face = "bold"),
      axis.text = element_text(size = 11),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "gray90"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    ) +
    # 确保y轴从0开始或根据数据自动调整
    expand_limits(y = 0)
  
  # 保存图形
  width <- 8
  height <- 6
  dpi <- 300
  
  file_name <- paste0(gsub("[^[:alnum:]]", "_", title), ".png")
  save_path <- file.path(getwd(), file_name)
  
  ggsave(save_path, plot = p, width = width, height = height, dpi = dpi)
  message(paste("图形已保存到:", normalizePath(save_path)))
  
  # 返回绘图数据（可选）
  invisible(list(plot = p, data = summary_data))
}

####--------------- UseFul--------------------------
Sig_Weight <- function(SigmaX.list, SigmaY.list, nx.vec, ny.vec, wgt.mtd.idx) {
  alpha.num <- nx.vec/sum(nx.vec)
  K <- length(nx.vec)-1
  if (length(SigmaX.list) == 2 && length(SigmaY.list) == 2) {
    # 直接根据样本量加权，并对结果进行归一化（除以总样本量）
    SigmaX.A.wgt <- alpha.num[1] * SigmaX.list[[1]] + alpha.num[2] * SigmaX.list[[2]]
    SigmaY.A.wgt <- alpha.num[1] * SigmaY.list[[1]] + alpha.num[2] * SigmaY.list[[2]]
  } else{
  if (wgt.mtd.idx == 1) {
    # 使用 alpha.num 加权
    SigmaX.A.wgt <- Reduce("+", lapply(1:(K+1), function(i) alpha.num[i] * SigmaX.list[[i]]))
    SigmaY.A.wgt <- Reduce("+", lapply(1:(K+1), function(i) alpha.num[i] * SigmaY.list[[i]]))
  } else if (wgt.mtd.idx == 2) {
    # 使用 num 和 l1 范数加权
    alpha.dis.x <- alpha.num_div_dis(SigmaX.list[-1], SigmaX.list[[1]], K, nx.vec[-1])
    alpha.dis.y <- alpha.num_div_dis(SigmaY.list[-1], SigmaY.list[[1]], K, ny.vec[-1])
    
    SigmaX.A.wgt <- Reduce("+", lapply(1:length(alpha.dis.x), function(i) alpha.dis.x[i] * SigmaX.list[-1][[i]]))
    SigmaY.A.wgt <- Reduce("+", lapply(1:length(alpha.dis.y), function(i) alpha.dis.y[i] * SigmaY.list[-1][[i]]))
    
    # 加权后的ΣX和ΣY按样本量进行调整
    SigmaX.A.wgt <- (SigmaX.A.wgt * sum(nx.vec[-1]) + SigmaX.list[[1]] * nx.vec[1]) / sum(nx.vec)
    SigmaY.A.wgt <- (SigmaY.A.wgt * sum(ny.vec[-1]) + SigmaY.list[[1]] * ny.vec[1]) / sum(ny.vec)
  }
}
  return(list(SigmaX.A.wgt = SigmaX.A.wgt, SigmaY.A.wgt = SigmaY.A.wgt))
}

generate_dense_matrix <- function(nrow, ncol, density = 1) {
  # density: 稠密程度（0 到 1 之间，1 表示完全稠密）
  mat <- matrix(runif(nrow * ncol, -1.5, 1.5), nrow = nrow, ncol = ncol)
  if (density < 1) {
    zero_indices <- sample(nrow * ncol, size = round((1 - density) * nrow * ncol))
    mat[zero_indices] <- 0
  }
  return(mat)
}





# set.seed(123)    # 调用示例，保证可重复性
# dense_matrix <- generate_dense_matrix(nrow = 5, ncol = 5, density = 0.8)

# 计算矩阵中零元素的比例
Spars_Rate <- function(mat) {
  zero_count <- sum(mat == 0)   # 计算零元素的数量
  total_count <- length(mat)    # 计算矩阵中总的元素数量
  sparsity <- zero_count / total_count  # 稀疏度 = 零元素数 / 总元素数
  return(sparsity)
}

flatten_list <- function(x) {
  if (is.list(x)) {return(unlist(lapply(x, flatten_list), recursive = FALSE))
  } else {return(list(x))}
}

round_list_mat <- function(obj, k = 4) {
  lapply(obj, function(m) round(m, k))
}


####--------------- Useless --------------------------
###### 这个在Initial.diffnetΔ文件中
# 计算Sigma.list中每个元素矩阵距离Sigma.targ的范数值
# dis1_infi.sigma <- function(Sigma.list, Sigma.targ, K, ni.vec) {
#   dis.Sigma <- numeric(K)
#   for (i in 1:K) {
#     dis.Sigma[i] <- ni.vec[i]/(max(apply(abs(Sigma.list[[i]] - Sigma.targ),2, sum)))
#   }
#   return(dis.Sigma)
# }

# 输出一个矩阵的多个范数
# 能够输出二者之差的多个范数
Mat.Norms <- function(Mat, Tmat = NULL) {
  if (!is.null(Tmat)) {
    Mat_Diff <- Tmat - Mat
    norms <- list(
      Max_Mat_Minus_Tmat = max(abs(Mat_Diff)),  # max norm
      L1_Mat_Minus_Tmat = sum(abs(Mat_Diff)),  # L1 norm, element-wise
      Matrix_LInf_Mat = max(apply(Mat_Diff, 1, function(r){ sum(abs(r)) })),  # matrix L∞ norm (row sum norm)
      Spectral_Mat_Minus_Tmat = svd(Mat_Diff, nu = 0, nv = 0)$d[1],  # spectral norm
      Frobenius_Mat_Minus_Tmat = sqrt(sum((Mat_Diff)^2)),  # Frobenius norm
      Nuclear_Mat_Minus_Tmat = sum(svd(Mat_Diff, nu = 0, nv = 0)$d),  # nuclear norm
      L1_Infi_Mat_Minus_Tmat = max(apply(abs(Mat_Diff), 2, sum))  # L1,∞ norm if Tmat is provided
    )
  }
  else{
    norms <- list(
      Max_Mat = max(abs(Mat)),  # max norm
      L1_Mat = sum(abs(Mat)),  # L1 norm, element-wise
      Matrix_LInf_Mat = max(apply(Mat, 1, function(r){ sum(abs(r)) })),  # matrix L∞ norm (row sum norm)
      Spectral_Mat = svd(Mat, nu = 0, nv = 0)$d[1],  # spectral norm
      Frobenius_Mat = sqrt(sum(Mat^2)),  # Frobenius norm
      Nuclear_Mat = sum(svd(Mat, nu = 0, nv = 0)$d),  # nuclear norm
      L1_Infi_Mat = max(apply(abs(Mat), 2, sum))  # L1,∞ norm if Tmat is not provided
    )
    
  }
  
  return(norms)
}

# 计算一个Mat.list中的每个元素与Tmat的距离
Dis_MatList_TMat <- function(Mat.list, Tmat){
  K <- length(Mat.list)
  Dis <- list()
  for( i in 1:K){
    Dis[[i]] <- Mat.Norms(Mat.list[[i]], Tmat)
  }
  return (Dis)
}







## Old_Versions
if(F){

Data.Generation.Old <- function(K, A.size, n.vec, p, graph = "scale-free", m = 2, seed = 1212,seed2, ntest = 100) {
  set.seed(seed1)
  # 生成初始的 Theta 矩阵
  Theta <- graph.generate(p, graph = graph, m = m)
  Theta <- diag(max(0.1 - min(eigen(Theta)$values), 0), p) + Theta  # 调整最小特征值
  Sig <- solve(Theta)
  X <- rmvnorm(n.vec[1], rep(0, p), sigma = Sig)
  
  Theta.out <- diag(1, p)
  Omega.vec <- numeric(K); ThetaA.list <- list()
  for (k in 1:K) {
    if (k <= A.size) {
      Delta.k <- matrix(rbinom(p^2, size = 1, prob = 0.1) * runif(p^2, -1/p, 1/p), ncol = p)
      Sig.k <- (diag(1, p) + Delta.k) %*% Sig 
      Sig.k <- (Sig.k + t(Sig.k)) / 2
      ThetaA.list[[k]] <- solve(Sig.k)
      if (min(eigen(Sig.k)$values) < 0.05) {
        Sig.k <- Sig.k + diag(0.1 - min(eigen(Sig.k)$values), p)
      }
      set.seed(seed2+k)
      X <- rbind(X, rmvnorm(n.vec[k + 1], rep(0, p), sigma = Sig.k))
    } else {
      # 生成 Delta.out 并计算 Sig.k
      Delta.out <- diag(1, p) + matrix(rbinom(p^2, size = 1, prob = 0.1) * 0.4, ncol = p)
      Sig.k <- (diag(1, p) + Delta.out) %*% Sig
      Sig.k <- (Sig.k + t(Sig.k)) / 2
      ThetaA.list[[k]] <- solve(Sig.k)
      if (min(eigen(Sig.k)$values) < 0.05) {
        Sig.k <- Sig.k + diag(0.1 - min(eigen(Sig.k)$values), p)
      }
      set.seed(seed2 + 2 +k)
      X <- rbind(X, rmvnorm(n.vec[k + 1], rep(0, p), sigma = Sig.k))
    }
    Omega.vec[k] <- max(colSums(abs(diag(1, p) - Sig.k %*% Theta)))
  }
  # cat(Omega.vec, '\n')   # 打印在控制台上
  list( X = X, Theta0 = Theta, X.test = rmvnorm(ntest, rep(0, p), sigma = Sig ), Omega.l1 = max(Omega.vec), ThetaA.list = ThetaA.list)
}

Data.Generation <- function(K, A.size, n.vec, p, graph = "scale-free", m = 2, seed1 = 1212, seed2, ntest = 100) {
  set.seed(seed1)
  # 生成初始的 Theta 矩阵
  Theta <- graph.generate(p, graph = graph, m = m)
  Theta <- diag(max(0.1 - min(eigen(Theta)$values), 0), p) + Theta  # 调整最小特征值
  Sig <- solve(Theta)
  write.table(Sig, file = "Theta_Sig_Mat.txt", sep = "\t", row.names = FALSE, col.names = FALSE, append = TRUE)
  X <- rmvnorm(n.vec[1], rep(0, p), sigma = Sig)
  
  Theta.out <- diag(1, p)
  Omega.vec <- numeric(K); ThetaA.list <- list()
  for (k in 1:K) {
    set.seed(seed1 + k)  # 控制 sig.k 的生成
    if (k <= A.size) {
      Delta.k <- matrix(rbinom(p^2, size = 1, prob = 0.1) * runif(p^2, -1/p, 1/p), ncol = p)
      Sig.k <- (diag(1, p) + Delta.k) %*% Sig 
      Sig.k <- (Sig.k + t(Sig.k)) / 2
      ThetaA.list[[k]] <- solve(Sig.k)
      if (min(eigen(Sig.k)$values) < 0.05) {
        Sig.k <- Sig.k + diag(0.1 - min(eigen(Sig.k)$values), p)
      }
      set.seed(seed2 + k)  # 控制 X 的生成
      X <- rbind(X, rmvnorm(n.vec[k + 1], rep(0, p), sigma = Sig.k))
    } else {
      Delta.out <- diag(1, p) + matrix(rbinom(p^2, size = 1, prob = 0.1) * 0.4, ncol = p)
      Sig.k <- (diag(1, p) + Delta.out) %*% Sig
      Sig.k <- (Sig.k + t(Sig.k)) / 2
      ThetaA.list[[k]] <- solve(Sig.k)
      if (min(eigen(Sig.k)$values) < 0.05) {
        Sig.k <- Sig.k + diag(0.1 - min(eigen(Sig.k)$values), p)
      }
      set.seed(seed2 + 2 + k)  # 控制 X 的生成
      X <- rbind(X, rmvnorm(n.vec[k + 1], rep(0, p), sigma = Sig.k))
    }
    Omega.vec[k] <- max(colSums(abs(diag(1, p) - Sig.k %*% Theta)))
  }
  list(X = X, Theta0 = Theta, X.test = rmvnorm(ntest, rep(0, p), sigma = Sig), Omega.l1 = max(Omega.vec), ThetaA.list = ThetaA.list)
}

# 2024-09-12
Data.Generation.Theta_Differ <- function(K, A.size, n.vec, p, graph = "scale-free", m = 2, seed.1st = 1212, seed.2nd, ntest = 100, wb) {
  Graph.list <- c("star", "hub", "banded", "scale-free", "Barabasi-Albert",
                  "small-world", "Watts-Strogatz", "random","Erdos-Renyi")
  
  set.seed(seed.1st)
  # 生成目标集的 DiffNet
  Theta.X <- graph.generate(p, graph = graph, m = m)
  
  Random_mat <- 2 * matrix(runif(p * p), nrow = p, ncol = p)
  sign_mat <- matrix(sample(c(-1, 1), p * p, replace = TRUE), nrow = p, ncol = p)
  Random_mat <- sign_mat * Random_mat
  Random_mat<- (Random_mat +t(Random_mat ))/2
  
  diag(Random_mat) <- 1
  Theta.X <- Theta.X * Random_mat
  
  
  Theta.X <- diag(max(0.1 - min(eigen(Theta.X)$values), 0), p) + Theta.X  # 调整最小特征值
  Sig.X <- solve(Theta.X)
  # diag_sd.X <- sqrt(diag(Sig.X))  # 提取对角线的标准差
  # Sig.X <- Sig.X / (diag_sd.X %*% t(diag_sd.X))  # 标准化生成相关矩阵
  X <- rmvnorm(n.vec[1], rep(0, p), sigma = Sig.X)
  
  set.seed(seed.2nd)
  
  Theta.Y <- Theta.X  # 是对称阵
  Charge <- sample(1:p, size = 0.6 * p, replace = F)
  Theta.Y[, Charge] <- -Theta.Y[, Charge]
  Theta.Y[Charge,] <- -Theta.Y[Charge, ]
  
  Theta.Y <- diag(max(0.1 - min(eigen(Theta.Y)$values), 0), p) + Theta.Y  # 调整最小特征值
  Sig.Y <- solve(Theta.Y)
  diag_sd.Y <- sqrt(diag(Sig.Y))  # 提取对角线的标准差
  Sig.Y <- Sig.Y / (diag_sd.Y %*% t(diag_sd.Y))  # 标准化生成相关矩阵
  Y <- rmvnorm(n.vec[1], rep(0, p), sigma = Sig.Y)
  
  # TDiffNet <- Theta.Y - Theta.X
  TDiffNet <- solve(Sig.Y) - solve(Sig.X)
  TDiffNet <- TDiffNet / sqrt(sum(TDiffNet^2))
  print(paste('max(colSums(TDiffNet)) is', max(colSums(TDiffNet))))
  
  addWorksheet(wb, paste0('True_DiffNet'))
  writeData(wb, paste0('True_DiffNet'), TDiffNet)
  
  Graph.list <- setdiff(Graph.list, graph); ThetaAX.list <- ThetaAY.list <- list()
  n.vec <- n.vec[-1]
  for (k in 1:K) {
    u <- k%%8 + 1
    # set.seed(seed.1st + k)  # 控制 sig.k 的生成
    if (k <= A.size) {
      set.seed(seed.1st+k)
      # 生成初始的 Theta 矩阵
      Theta.X <- graph.generate(p, graph = Graph.list[u], m = m)
      Theta.X <- diag(max(0.1 - min(eigen(Theta.X)$values), 0), p) + Theta.X  # 调整最小特征值
      Sig.X <- solve(Theta.X)
      diag_sd.X <- sqrt(diag(Sig.X))  # 提取对角线的标准差
      Sig.X <- Sig.X / (diag_sd.X %*% t(diag_sd.X))  # 标准
      X <- rbind(X, rmvnorm(n.vec[k], rep(0, p), sigma = Sig.X))
      set.seed(seed.2nd+k)
      # TDiffNet.A <-  TDiffNet + matrix(rbinom(p^2, size = 1, prob = 0.2) * runif(p^2, -1/p, 1/p), ncol = p)
      # TDiffNet.A <-  TDiffNet + matrix(rbinom(p^2, size = 1, prob = 0.1) * 0.02, ncol = p) * 0.5 * max(colSums(TDiffNet))
      
      # Theta.Y <- ((Theta.X + TDiffNet.A) + t(Theta.X + TDiffNet.A))/2
      # Theta.Y <- ((Theta.X + TDiffNet) + t(Theta.X + TDiffNet))/2
      Theta.Y <- Theta.X + TDiffNet
      Sig.Y <- solve(Theta.Y)
      if (min(eigen(Sig.Y)$values) < 0.05) {
        Sig.Y <- Sig.Y + diag(0.1 - min(eigen(Sig.Y)$values), p)
      }
      diag_sd.Y <- sqrt(diag(Sig.Y))  # 提取对角线的标准差
      Sig.Y <- Sig.Y / (diag_sd.Y %*% t(diag_sd.Y))  # 标准化生成相关矩阵
      Y <- rbind(Y, rmvnorm(n.vec[k], rep(0, p), sigma = Sig.Y))
    } else {
      set.seed(seed.1st+k)
      # 生成初始的 Theta 矩阵
      Theta.X <- graph.generate(p, graph = Graph.list[u], m = m)
      Theta.X <- diag(max(0.1 - min(eigen(Theta.X)$values), 0), p) + Theta.X  # 调整最小特征值
      Sig.X <- solve(Theta.X)
      diag_sd.X <- sqrt(diag(Sig.X))  # 提取对角线的标准差
      Sig.X <- Sig.X / (diag_sd.X %*% t(diag_sd.X))  # 标准
      X <- rbind(X, rmvnorm(n.vec[k], rep(0, p), sigma = Sig.X))
      
      set.seed(seed.2nd+k)
      # TDiffNet.A <-  TDiffNet + matrix(rbinom(p^2, size = 1, prob = 0.3) * 0.1, ncol = p)
      # Theta.Y <- ((Theta.X + TDiffNet.A) + t(Theta.X + TDiffNet.A))/2
      # Theta.Y <- ((Theta.X + TDiffNet) + t(Theta.X + TDiffNet))/2
      Theta.Y <- Theta.X + TDiffNet
      
      Sig.Y <- solve(Theta.Y)
      if (min(eigen(Sig.Y)$values) < 0.05) {
        Sig.Y <- Sig.Y + diag(0.1 - min(eigen(Sig.Y)$values), p)
      }
      diag_sd.Y <- sqrt(diag(Sig.Y))  # 提取对角线的标准差
      Sig.Y <- Sig.Y / (diag_sd.Y %*% t(diag_sd.Y))  # 标准化生成相关矩阵
      Y <- rbind(Y, rmvnorm(n.vec[k], rep(0, p), sigma = Sig.Y))
    }
    ThetaAX.list[[k]] <- solve(Sig.X)
    ThetaAY.list[[k]] <- solve(Sig.Y)
  }
  list(X = X, Y = Y, TDiffNet = TDiffNet, X.test = rmvnorm(ntest, rep(0, p), sigma = Sig.X), 
       Y.test = rmvnorm(ntest, rep(0, p), sigma = Sig.Y), ThetaAX.list = ThetaAX.list, ThetaAY.list = ThetaAY.list)
}


process_Dpmdtl <- function(X, Y, nx.vec, ny.vec, i){
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
  startX <- if (i == 1) 1 else sum(nx.vec[1:(i-1)]) + 1
  endX <- sum(nx.vec[1:i])
  startY <- if (i == 1) 1 else sum(ny.vec[1:(i-1)]) + 1
  endY <- sum(ny.vec[1:i])
  
  Dtl.re <- Dpmdtl(X[startX:endX, ], Y[startY:endY, ], correlation=TRUE, tuning="aic")
  SigmaX <- Dtl.re$SigmaX
  SigmaY <- Dtl.re$SigmaY
  ret.list <- Dtl.re$Dpmdtl
  n <- nx.vec[i]+ny.vec[i]
  
  DeltaBest.idx <- Dtl.re$opt[[2]]
  return(    
    list(SigmaX = SigmaX, SigmaY = SigmaY, Delta = ret.list[[DeltaBest.idx]])
  )
  # }
}


OracleDetect <- function(SigmaX.list, SigmaY.list, delta.0.hat, nx.vec,
                         wgt.mtd.idx, rho, alpha.num, i, lam2 = NULL){
  # i >= 2
  SigmaX.list <- SigmaX.list[c(1,i)]
  SigmaY.list <- SigmaY.list[c(1,i)]
  nx.vec <- nx.vec[c(1,i)]
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
  Oracle_Auxi_Otc <- DeltaA.MNO.Dts(SigmaX.list, SigmaY.list, delta.0.hat, BDiff.est.stf = NULL, nx.vec,
                                    wgt.mtd.idx, rho, lam2 = NULL,alpha.num, norm_idx = 2, Orac_Detect = T)
  #  返回的是Δ from Target+One_Auxi 的loss函数值
  loss.norms <- Oracle_Auxi_Otc$loss.norms
  loss.norms <- c(i, loss.norms)
  # Dynamically create the logfile name based on the value of i
  logfile <- paste0("loss_log_", i, ".txt")
  
  # Log the loss.norms into the dynamically generated logfile
  write(paste("i =", i, "Loss Norms:", paste(loss.norms, collapse = ", ")), 
        file = logfile, append = TRUE)
  close(logfile)
  
  auxi_optIdx <- c(i, Oracle_Auxi_Otc$opt)  # 返回六个norm下使得loss最低的索引
  DiffNet.ret.list <- Oracle_Auxi_Otc$DiffNet.ret.list
  lam2.list <- Oracle_Auxi_Otc$lam2.list
  return(list(loss.norms = loss.norms,  auxi_optIdx = auxi_optIdx,    # 返回的是vec
              DiffNet.ret.list = DiffNet.ret.list, lam2.list = lam2.list))  # 返回的是list
}

ROC_PR_Paints <- function(Mtd_Combined_File, selected_sheets, ROC_PR_Otc_File) {
  
  # 设置绘图所需的颜色、形状、大小
  colors <- c("red", "green", "purple", "orange","#32CD32", 'black', "blue",'cyan','indianred')
  legend_labels <- c('STF', 'ADMM', 'Dtl_re', 'Dtl.Sig_wgt','Dtl.A2T', 'Biasdelta', 'Dtrace', 'Dts_Data_Pooled','Dtl.A2T_OraStruc')
  shapes <- c(16, 17, 18, 22, 20,22, 15, 14,21)
  size <- 2.5  # 点的大小
  
  roc_data <- pr_data <- list()
  
  # 遍历每个选定的sheet，读取数据并保存TPR、FPR和Precision，并加入`sheet`列
  for (i in seq_along(selected_sheets)) {
    sheet <- as.integer(selected_sheets[i])
    data <- read_excel(Mtd_Combined_File, sheet = sheet)
    data <- na.omit(data)  # 移除缺失值
    data <- data[complete.cases(data), ]  # 保留完整的数据行
    
    # 检查数据是否为空
    if (nrow(data) > 0) {
      # 如果不为空，则加入到 roc_data 和 pr_data 中
      data$sheet <- factor(legend_labels[i], levels = legend_labels)  # 使用传入的标签顺序
      roc_data[[legend_labels[i]]] <- data[, c("FPR", "TPR", "sheet")]
      pr_data[[legend_labels[i]]] <- data[, c("TPR", "Precision", "sheet")]
    } else {
      # 如果为空，保留标签但不添加数据
      roc_data[[legend_labels[i]]] <- data.frame(FPR = 0, TPR = 0, sheet = factor(legend_labels[i], levels = legend_labels))
      pr_data[[legend_labels[i]]] <- data.frame(TPR = 0, Precision = 0, sheet = factor(legend_labels[i], levels = legend_labels))
    }
  }
  
  # 将所有ROC数据组合到一个数据框中
  roc_data_combined <- do.call(rbind, roc_data)
  roc_data_combined$sheet <- factor(roc_data_combined$sheet, levels = legend_labels)
  ### 绘制ROC曲线 ###
  roc_plot <- ggplot(roc_data_combined, aes(x = FPR, y = TPR, color = sheet)) +
    geom_line(na.rm = TRUE) +  # 去除 NA 的行
    geom_point(aes(shape = sheet), size = size, na.rm = TRUE) +
    scale_color_manual(values = colors, labels = legend_labels) +  # 为不同sheet设置颜色和标签
    scale_shape_manual(values = shapes, labels = legend_labels) +  # 为不同sheet设置形状和标签
    labs(title = "ROC Curves", x = "False Positive Rate (FPR)", y = "True Positive Rate (TPR)") +
    theme_minimal() +
    theme(legend.title = element_text(size = 12), # 保留图例标题
          legend.text = element_text(size = 10),  # 图例文本大小
          plot.title = element_text(hjust = 0.5, size = 15))  # 保留标题，并设置居中和大小
  
  # 设置白色背景并保存
  roc_plot <- roc_plot + theme_minimal(base_size = 15) +
    theme(panel.background = element_rect(fill = "white"),
          plot.background = element_rect(fill = "white"))
  
  # 保存ROC曲线
  ggsave(filename = paste0("ROC_", ROC_PR_Otc_File), plot = roc_plot, width = 8, height = 6)
  
  
  # 将所有PR数据组合到一个数据框中
  pr_data_combined <- do.call(rbind, pr_data)
  pr_data_combined$sheet <- factor(pr_data_combined$sheet, levels = legend_labels)
  ### 绘制PR曲线 ###
  pr_plot <- ggplot(pr_data_combined, aes(x = TPR, y = Precision, color = sheet)) +
    geom_line(na.rm = TRUE) +  # 去除 NA 的行
    geom_point(aes(shape = sheet), size = size, na.rm = TRUE) +
    scale_color_manual(values = colors, labels = legend_labels) +  # 为不同sheet设置颜色和标签
    scale_shape_manual(values = shapes, labels = legend_labels) +  # 为不同sheet设置形状和标签
    labs(title = "PR Curves", x = "TRUE Positive Rate (TPR)", y = "Precision (1-FDR)") +
    theme_minimal() +
    theme(legend.title = element_text(size = 12), # 保留图例标题
          legend.text = element_text(size = 10),  # 图例文本大小
          plot.title = element_text(hjust = 0.5, size = 15))  # 保留标题，并设置居中和大小
  
  pr_plot <- pr_plot + theme_minimal(base_size = 15) +
    theme(panel.background = element_rect(fill = "white"),
          plot.background = element_rect(fill = "white"))
  
  ggsave(filename = paste0("PR_", ROC_PR_Otc_File), plot = pr_plot, width = 8, height = 6)
}

}
