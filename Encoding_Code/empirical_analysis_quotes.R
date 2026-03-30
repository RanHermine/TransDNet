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


DeltaTL_parallel <- function(RX.list, RY.list, nx.vec, ny.vec, DeltaA_Ret, lambdaA_Ret, 
                             rho, tuning, CMNO) {
  
  # 加载必要的包
  if (!requireNamespace("parallel", quietly = TRUE)) {
    install.packages("parallel")
  }
  library(parallel)
  
  # 创建集群
  no_cores <- detectCores() - 1
  cl <- makeCluster(no_cores)
  
  # 获取编码路径并导出
  Encoding_Code_path <- Sys.getenv('Encoding_Code_path')
  
  # 导出所有需要的变量到集群
  clusterExport(cl, varlist = c('RX.list', 'RY.list', 'nx.vec', 'ny.vec', 
                                'DeltaA_Ret', 'lambdaA_Ret', 'rho', 'tuning', 'CMNO',
                                'Encoding_Code_path'), 
                envir = environment())
  
  # 在每个worker中source需要的函数
  clusterEvalQ(cl, {
    library(openxlsx)
    library(doParallel)
    source(file.path(Encoding_Code_path, 'Orig_loss_Func', 'Dtrace_Functions_revised.R'))
    source(file.path(Encoding_Code_path, 'Funcs_0227.R'))
        
    source(file.path(Encoding_Code_path, 'Orig_loss_Func', 'Validation_DiffNet_TL.R'))
  })
  
  results <- parLapply(cl, 1:length(DeltaA_Ret), function(i) {
    DeltaA_Est <- DeltaA_Ret[[i]]
    
    Otc_DeltaΔTL <- Dpmdtl_0304(SigmaX = RX.list[[1]], 
                                SigmaY = RY.list[[1]], 
                                nsum = nx.vec[1] + ny.vec[1],
                                lambda = lambdaA_Ret, 
                                nlambda = 5,
                                lambda.min.ratio = 0.3, 
                                rho = rho,
                                shrink = 1.5,
                                prec = 0.005,
                                tuning = tuning, 
                                Cmax = CMNO, 
                                DeltaA_Est = DeltaA_Est, 
                                retname = 'empirical_analysis_TDN')
    
    # 返回需要的结果
    list(
      DeltaTL = Otc_DeltaΔTL$Dpmdtl[[Otc_DeltaΔTL$opt[5]]],
      lambdaTL = Otc_DeltaΔTL$lambda[Otc_DeltaΔTL$opt[5]],
      # 如果需要保存所有结果供后续使用
      full_result = Otc_DeltaΔTL
    )
  })
  
  stopCluster(cl)

  DeltaTL.list <- lapply(results, function(res) res$DeltaTL)
  lambdaTL.list <- lapply(results, function(res) res$lambdaTL)
  
  bias.list <- Map(function(x, y) x - y, DeltaTL.list, DeltaA_Ret)
  
  list(
    DeltaTL.list = DeltaTL.list,
    lambdaTL.list = lambdaTL.list,
    bias.list = bias.list,
    full_results = results  # 包含所有详细结果
  )
}









