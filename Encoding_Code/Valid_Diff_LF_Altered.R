
# Validation Steps，获得了delta.outcome.list，是一个二维列表，内部元素均为列表
# ①Dtrace.loss函数,将获得的Δ.outcome代入SigmaX.targ, SigmaY.targ的Dtrace.F.loss中，即为损失值

##--------------------Functions-------------------##
# 生成元素的num-diff权重值
dis1_infi.wgt <- function(Sigma.list, Sigma.targ, K, ni.vec) {
  dis.Sigma <- numeric(K)
  for (i in 1:K) {
    dis_1infi <- max(apply(abs(Sigma.list[[i]] - Sigma.targ),2, sum))
    dis.Sigma[i] <- ni.vec[i]/(dis_1infi)
  }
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

Delta_Targ <- function(SigmaX,SigmaY, nSum, lambda=NULL,nlambda=10,
                       lambda.min.ratio=NULL, rho=NULL,shrink=NULL,
                       prec=0.001,
                       tuning="aic"){
  Targ <- Dpmdtl.revised(SigmaX,SigmaY, nsum = nSum, # nsum = n1+n0
                         lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                         rho=NULL,shrink=NULL,prec=0.001,
                         tuning="aic")
  ret <- Targ$Dpmdtl
  str(ret)
  DeltaBest.idx <-Targ$opt
  Targ_loss <- Targ$loss_min
  
  Targ_loss <- format(Targ_loss, format = "f", digits = 6)
  
  # cat('Targ_loss is', paste(Targ_loss), '\n')
  return(list(delta = ret[[DeltaBest.idx]], Dpmdtl = ret, lambda = Targ$lambda, loss_min = Targ_loss))
}


OracleDetect <- function(SigmaX.list, SigmaY.list, delta.0.hat, nx.vec,
                         wgt.mtd.idx, rho, i, lam2 = NULL){
  SigmaX.list <- SigmaX.list[c(1,i)]   # i >= 2
  SigmaY.list <- SigmaY.list[c(1,i)]
  nx.vec <- nx.vec[c(1,i)]
  Orale_Auxi_Otc <- DeltaA.MNO.Dts(SigmaX.list, SigmaY.list, delta.0.hat, BDiff.est.stf = NULL, nx.vec,
                                   wgt.mtd.idx, rho, lam2 = NULL,norm_idx = 2, Orac_Detect = T)
  #  返回的是Δ from Target+One_Auxi 的loss函数值
  # Orale_Auxi_Otc <- c(i, Orale_Auxi_Otc)
  return(Orale_Auxi_Otc)  # 返回的是个num
}

CV_Dpmdtl.Targ <- function(X, Y, correlation=F, cl){
  
  n_samples <- nrow(Y)
  third_size <- floor(n_samples / 3)   # 默认将剩余的1或2个样本放在最后一折
  
  Y_no_first <- Y[(third_size + 1):n_samples, ]
  X_no_first <- X[(third_size + 1):n_samples, ]
  
  Y_no_middle <- rbind(Y[1:third_size, ], Y[(2 * third_size + 1):n_samples, ])
  X_no_middle <- rbind(X[1:third_size, ], X[(2 * third_size + 1):n_samples, ])
  
  Y_no_last <- Y[1:(2 * third_size), ]
  X_no_last <- X[1:(2 * third_size), ]
  
  folds <- list(
    list(X_train = X_no_first, Y_train = Y_no_first, X_valid = X[1:third_size, ], Y_valid = Y[1:third_size, ]),
    list(X_train = X_no_middle, Y_train = Y_no_middle, X_valid = X[(third_size + 1):(2 * third_size), ], Y_valid = Y[(third_size + 1):(2 * third_size), ]),
    list(X_train = X_no_last, Y_train = Y_no_last, X_valid = X[(2 * third_size + 1):n_samples, ], Y_valid = Y[(2 * third_size + 1):n_samples, ])
  )
  
  # 并行化计算
  loss_values <- foreach(i = 1:3, .combine = c) %dopar% {
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_LossF_Altered.R')
    fold <- folds[[i]]
    X_train <- fold$X_train
    Y_train <- fold$Y_train
    X_valid <- fold$X_valid
    Y_valid <- fold$Y_valid
    if(correlation){
      SigmaY_test <- cor(Y_valid)
      SigmaX_test <- cor(X_valid)
    }
    else{
      SigmaY_test <- cov(Y_valid)
      SigmaX_test <- cov(X_valid)
    }
    
    n.valid <- nrow(X_valid) + nrow(Y_valid)
    
    # 调用 Dpmdtl 函数进行模拟
    tuning <- 'aic'
    result.cv <- Dpmdtl(X_train, Y_train, nlambda = 10,tuning = tuning, correlation) 
    ret <- result.cv$Dpmdtl
    
    opt <- switch(tuning, ## default is "none"               # 取决于tuning[1]的取值，如果取bic，则用dpmdtl.ic(SigmaX,SigmaY[[1]],ret,n1+n0,log(2*nx.vec[1])),
                  none=NA,
                  aic=dpmdtl.ic(SigmaX_test,SigmaY_test,ret,n.valid,2),
                  bic=dpmdtl.ic(SigmaX_test,SigmaY_test,ret,n.valid,log(n.valid)),
                  nbic=dpmdtl.ic(SigmaX_test,SigmaY_test,ret,n.valid,2*log(n.valid)/(n.valid)))
    DeltaBest <- ret[[opt[1]]]
    loss_value <- opt[2]
    
    return(loss_value)  # 返回的是个num_vec,length=6
  }
  # loss_values_Mean <- mean(loss_values)
  return(loss_values)
}

# 对Target集同时进行整体Dtrace和三折验证
CV_Dpmdtl.Targ_1106 <- function(X, Y, correlation=F, cl){
  n_samples <- nrow(Y)
  third_size <- floor(n_samples / 3)   # 默认将剩余的1或2个样本放在最后一折
  
  Y_no_first <- Y[(third_size + 1):n_samples, ]
  X_no_first <- X[(third_size + 1):n_samples, ]
  
  Y_no_middle <- rbind(Y[1:third_size, ], Y[(2 * third_size + 1):n_samples, ])
  X_no_middle <- rbind(X[1:third_size, ], X[(2 * third_size + 1):n_samples, ])
  
  Y_no_last <- Y[1:(2 * third_size), ]
  X_no_last <- X[1:(2 * third_size), ]
  
  folds <- list(
    list(X_train = X, Y_train = Y, X_valid = X, Y_valid = Y),
    list(X_train = X_no_first, Y_train = Y_no_first, X_valid = X[1:third_size, ], Y_valid = Y[1:third_size, ]),
    list(X_train = X_no_middle, Y_train = Y_no_middle, X_valid = X[(third_size + 1):(2 * third_size), ], Y_valid = Y[(third_size + 1):(2 * third_size), ]),
    list(X_train = X_no_last, Y_train = Y_no_last, X_valid = X[(2 * third_size + 1):n_samples, ], Y_valid = Y[(2 * third_size + 1):n_samples, ])
  )
  
  # 并行化计算
  loss_values <- foreach(i = 1:4, .combine = 'c') %dopar% {
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_LossF_Altered.R')
    fold <- folds[[i]]
    X_train <- fold$X_train
    Y_train <- fold$Y_train
    X_valid <- fold$X_valid
    Y_valid <- fold$Y_valid
    if(correlation){
      SigmaY_test <- cor(Y_valid)
      SigmaX_test <- cor(X_valid)
    }
    else{
      SigmaY_test <- cov(Y_valid)
      SigmaX_test <- cov(X_valid)
    }
    
    n.valid <- nrow(X_valid) + nrow(Y_valid)
    
    # 调用 Dpmdtl 函数进行模拟
    tuning <- 'aic'
    result.cv <- Dpmdtl(X_train, Y_train,lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                        rho=NULL,shrink=NULL,prec=0.001, correlation = correlation, tuning = tuning)
    ret <- result.cv$Dpmdtl
    # 为什么这里返回的ret，length(ret)都是1，而不是10？
    if(i == 1){
      DeltaBest.idx <-result.cv$opt
      Targ_loss <- result.cv$loss_min
      return(list(delta = ret[[DeltaBest.idx]], Dpmdtl = ret, lambda = result.cv$lambda, loss_min = Targ_loss))
    }else{
      opt <- switch(tuning, ## default is "none"               # 取决于tuning[1]的取值，如果取bic，则用dpmdtl.ic(SigmaX,SigmaY[[1]],ret,n1+n0,log(2*nx.vec[1])),
                    none=NA,
                    aic=dpmdtl.ic(SigmaX_test,SigmaY_test,ret,n.valid,2),
                    bic=dpmdtl.ic(SigmaX_test,SigmaY_test,ret,n.valid,log(n.valid)),
                    nbic=dpmdtl.ic(SigmaX_test,SigmaY_test,ret,n.valid,2*log(n.valid)/(n.valid)))
      DeltaBest <- ret[[opt[1]]]
      loss_value <- opt[2]
      
      return(loss_value)  # 返回的是个num_vec,length=6
    }
  }
  # loss_values_Mean <- mean(loss_values)
  return(loss_values)
}


CV_Dpmdtl.Auxi <- function(X, Y, delta.0.hat, ny.vec, nx.vec, wgt.mtd.idx, rho,lam2 = NULL, alpha.num, j, correlation){
  #  i>=2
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
    list(X_train = X_no_first, Y_train = Y_no_first, X_valid = X[1:third_size, ], Y_valid = Y[1:third_size, ]),
    list(X_train = X_no_middle, Y_train = Y_no_middle, X_valid = X[(third_size + 1):(2 * third_size), ], Y_valid = Y[(third_size + 1):(2 * third_size), ]),
    list(X_train = X_no_last, Y_train = Y_no_last, X_valid = X[(2 * third_size + 1):n_samples, ], Y_valid = Y[(2 * third_size + 1):n_samples, ])
  )
  
  loss_values <- vec()
  for (i in 1:3) {
    fold <- folds[[i]]
    
    if(correlation){
      SigmaX.list <- list(cor(fold$X_train), cor(X[(sum(nx.vec[1:(j-1)]) + 1):sum(nx.vec[1:j]), ]))
      SigmaY.list <- list(cor(fold$Y_train),cor(Y[(sum(ny.vec[1:(j-1)]) + 1):sum(ny.vec[1:j]), ]))
      
      SigmaX_test <- cor(fold$X_valid)
      SigmaY_test <- cor(fold$Y_valid)
    }  # 求
    else{
      SigmaX.list <- list(cov(fold$X_train), cov(X[(sum(nx.vec[1:(j-1)]) + 1):sum(nx.vec[1:j]), ]))
      SigmaY.list <- list(cov(fold$Y_train),cov(Y[(sum(ny.vec[1:(j-1)]) + 1):sum(ny.vec[1:j]), ]))
      
      SigmaX_test <- cov(fold$X_valid)
      SigmaY_test <- cov(fold$Y_valid)
    }
    result.cv_loss <- DeltaA.MNO.Dts(SigmaX.list, SigmaY.list, delta.0.hat, BDiff.est.stf = NULL, nx.vec[c(1,j)],
                                     wgt.mtd.idx, rho, lam2 = NULL,alpha.num, Orac_Detect = T )
    loss_values <- c(loss_values, result.cv_loss)
  }
  return(mean(loss_values))   # 返回的是一个num_vec中平均后的num
    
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
  
  TPR.vec <- TNR.vec <- TDR.vec <- FDR.vec <- FPR.vec <- F1.vec <- Accuracy.vec <- Precision.vec <- numeric(n.mtd)
  TP.vec <- FN.vec <- TN.vec <- FP.vec <- numeric(n.mtd)
  
  for (i in 1:n.mtd) {
    delta <- delta.TL.list[[i]]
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
      roc_data[[legend_labels[i]]] <- data[, c("Avg_FPR", "Avg_TPR", "sheet")]
      pr_data[[legend_labels[i]]] <- data[, c("Avg_TPR", "Avg_Precision", "sheet")]
    } else {
      # 如果为空，保留标签但不添加数据
      roc_data[[legend_labels[i]]] <- data.frame(Avg_FPR = 0, Avg_TPR = 0, sheet = factor(legend_labels[i], levels = legend_labels))
      pr_data[[legend_labels[i]]] <- data.frame(Avg_TPR = 0, Avg_Precision = 0, sheet = factor(legend_labels[i], levels = legend_labels))
    }
  }
  
  # 将所有ROC数据组合到一个数据框中
  roc_data_combined <- do.call(rbind, roc_data)
  roc_data_combined$sheet <- factor(roc_data_combined$sheet, levels = legend_labels)
  ### 绘制ROC曲线 ###
  roc_plot <- ggplot(roc_data_combined, aes(x = Avg_FPR, y = Avg_TPR, color = sheet)) +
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
  pr_plot <- ggplot(pr_data_combined, aes(x = Avg_TPR, y = Avg_Precision, color = sheet)) +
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


save_matrices_to_excel <- function( ThetaAX.list, file_name = "ThetaAX_matrices.xlsx") {
  wb <- createWorkbook()
  for (i in seq_along(ThetaAX.list)) {
    addWorksheet(wb, sheetName = paste0("Matrix_", i))  # 添加新的工作表
    writeData(wb, sheet = i, ThetaAX.list[[i]])     # 将数据写入相应的工作表
  }
  saveWorkbook(wb, file = file_name, overwrite = TRUE)
}

# 示例调用（假设 TThetaX 和 ThetaAX.list 是已定义的）
# save_matrices_to_excel(TThetaX, ThetaAX.list, "output.xlsx")

Sig_Weight <- function(SigmaX.list, SigmaY.list,  K, nx.vec,ny.vec, wgt.mtd.idx) {
  alpha.num <- nx.vec/sum(nx.vec)
  # SigmaX 和 SigmaY 的加权计算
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
  return(list(SigmaX.A.wgt = SigmaX.A.wgt, SigmaY.A.wgt = SigmaY.A.wgt))
}


####--------------- UseFul--------------------------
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


####--------------- Useless --------------------------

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

process_Dpmdtl_parallel <- function(X, Y, nx.vec, ny.vec) {
  
  no_cores <- detectCores() - 1
  cl <- makeCluster(no_cores)
  clusterExport(cl, varlist = c('X', 'Y', "nx.vec", "ny.vec"), envir = environment())
  clusterEvalQ(cl, source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_LossF_Altered.R'))  
  process_single <- function(i) {
    startX <- if (i == 1) 1 else sum(nx.vec[1:(i-1)]) + 1
    endX <- sum(nx.vec[1:i])
    startY <- if (i == 1) 1 else sum(ny.vec[1:(i-1)]) + 1
    endY <- sum(ny.vec[1:i])
    
    Otc <- Dpmdtl(X[startX:endX, ], Y[startY:endY, ], lambda=NULL, nlambda=10, lambda.min.ratio=NULL,
                  rho=NULL, shrink=NULL, prec=0.001, correlation=FALSE, tuning="aic")

    list(SigmaX = Otc$SigmaX, SigmaY = Otc$SigmaY, Delta = Otc$Dpmdtl[[Otc$opt]])
  }
  
  results <- parLapply(cl, 1:length(nx.vec), process_single)
  
  stopCluster(cl)
  
  SigmaX.list <- lapply(results, function(res) res$SigmaX)
  SigmaY.list <- lapply(results, function(res) res$SigmaY)
  Delta.list <- lapply(results, function(res) res$Delta)
  
  list(Delta.list = Delta.list, SigmaX.list = SigmaX.list, SigmaY.list = SigmaY.list)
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
  
  
  process_Dpmdtl <- function(X, Y, nx.vec, ny.vec){

    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_LossF_Altered.R')
    SigmaX.list <- SigmaY.list <- Delta.list <- list()
    for (i in 1:length(nx.vec)){
      startX <- if (i == 1) 1 else sum(nx.vec[1:(i-1)]) + 1
      endX <- sum(nx.vec[1:i])
      startY <- if (i == 1) 1 else sum(ny.vec[1:(i-1)]) + 1
      endY <- sum(ny.vec[1:i])
      
      Otc <- Dpmdtl(X[startX:endX, ], Y[startY:endY, ],lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                    rho=NULL,shrink=NULL,prec=0.001,
                    correlation=FALSE,
                    tuning="aic")
      SigmaX.list[[i]] <- Otc$SigmaX
      SigmaY.list[[i]] <- Otc$SigmaY
      
      ret <- Otc$Dpmdtl; DeltaBest.idx <- Otc$opt
      Delta.list[[i]] <- ret[[DeltaBest.idx]]
    }
      list(Delta.list = Delta.list, SigmaX.list = SigmaX.list, SigmaY.list = SigmaY.list)
  }
  
}
