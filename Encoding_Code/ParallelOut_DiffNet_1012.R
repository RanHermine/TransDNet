# 2024-10-10 周四
# 吴尘染_金融研究院_应用统计


# 若要放入Xftp7中，需要修改Dtrace_Functions_revised.R和DiffNet_Gen_4mtds_Big_Loop.R中的dll后缀为so

# Circle_To be improved
# 1. 如何确定多个Δ.auix中与Δ0.hat相近的标准？__Done
# 2. 对于近的，即设置为A.orac集，怎么处理？__或许处理好了Oracle，能提高TDR
# 3. 生成横跨整个坐标轴的ROC曲线，不同λ2.inuse的取值，多次循环的结果全部rbind一起，最后STF和ADMM合并画一个ROC
# 4. 制成和Dtrace_paper一样的图表

if(T){
  library(parallel)
  library(foreach)
  library(doParallel)
  library(ggplot2)
  library(openxlsx)
  library(dplyr)
  library(igraph)
  library(abind)
  library(MASS)
  library(Matrix)
  library(mvtnorm)
  library(pROC)
  library(writexl)
  library(tidyr)
  library(readxl)
  # setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_4_Test')
  # setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Outcome_Output_Demo')
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1014')
  # setwd('/home/chenran/Outcome_Output')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.DiffNet.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_Functions_revised.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_STF_ADMM.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/dtl_TL_Solus.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_Gen_4mtds_Big_Loop.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet.GGM.trans_rewrite.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/MVDN_Code/graph.generate.R')
}

# c('STF', 'ADMM', 'Dtl.re', 'Dtl.Sig_wgt','Dtl.A2T', 'Dtrace', 'Dts_Data_Pooled','Dtl.A2T_OraStruc')
###---------------------------- Funcs_Test -----------------------------###
run_parallel_simulation <- function(i,K,A.size,p,n.vec) {
  if(TRUE){
    set.seed(0619)  # 保证每次产生的seed.list不变
    seed.list <- sample(1000:100000, 100, replace = FALSE)
    rho <- 1; Cents <- 1; ratio.min <- 0.9; ratio.max <- 1
    stf.all.Gns <- admm.all.Gns <- Method_3rd_4th.all.Gns <- BDiff.STF.all.Gns <- BDiff.ADMM.all.Gns <- Ora_DifNet <- data.frame()
    TdeltaA.list <- list(); nx.vec <- ny.vec <- n.vec/2
    wgt.mtd <- 'num-diff'
    wgt.mtd.vec = c('num', 'num-diff') # 这是Δ加权方式
    wgt.mtd.idx <- match(wgt.mtd, wgt.mtd.vec)  # wgt.mtd是加权方式，取其索引
    alpha.num <- n.vec[-1]/sum(n.vec[-1])
    
    seed1.X <- seed.list[[91]]
    seed1.Y <- seed.list[[73]]
    seed2.X <- seed.list[[5*i+1]]
    seed2.Y <- seed.list[[5*i+2]]
  }
  {
  timestamp <- format(Sys.time(), "%m%d_%H%M")
  output_file_name <- paste0("Once_p=", p, "_A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2], "_", timestamp)
  output_dir <- file.path(getwd(), output_file_name)
  if (!dir.exists(output_dir)) {dir.create(output_dir)}
  setwd(output_dir)
  }
  Data.X <- Data.Generation.IG(K, A.size, nx.vec, p, graph = "small-world", m = 2, seed1.X, seed2.X, ntest = 100)
  X <- Data.X$X
  TThetaX <- Data.X$Theta0
  ThetaAX.list <- Data.X$ThetaA.list
  
  Data.Y <- Data.Generation.HG(TThetaX,K, A.size, nx.vec, p, graph = "small-world", m = 2, seed1.Y, seed2.Y, ntest = 100)
  Y <- Data.Y$X
  TThetaY <- Data.Y$Theta0
  ThetaAY.list <- Data.Y$ThetaA.list    # 这里之前一直都写错_已改正
  Tdelta <- TThetaY - TThetaX
  TdeltaA.list <- mapply(function(A, B) A - B, ThetaAY.list, ThetaAX.list, SIMPLIFY = FALSE)
  {
  sparsity_list <- lapply(ThetaAY.list, Spars_Rate)
  sparsity_list <- unlist(sparsity_list)
  # 输出每个矩阵的稀疏度
  cat('辅助集中ThetaY稀疏比例为\n')
  cat(unlist(sparsity_list), '\n')
  save_matrices_to_excel(TThetaX, ThetaAX.list,'ThtaAX.list.xlsx')
  save_matrices_to_excel(TThetaY, ThetaAY.list,'ThtaAY.list.xlsx')
  save_matrices_to_excel(Tdelta, TdeltaA.list,'TdeltaA.list.xlsx')
  } # 矩阵list写入xlsx
  
  SigmaX.list <- SigmaY.list <- Delta.list <- list()
  for (i in 1:(K+1)){
    startX <- if (i == 1) 1 else sum(nx.vec[1:(i-1)]) + 1
    endX <- sum(nx.vec[1:i])
    startY <- if (i == 1) 1 else sum(ny.vec[1:(i-1)]) + 1
    endY <- sum(ny.vec[1:i])
    SigmaY.list[[i]] <- cor(Y[startY:endY, ])
    SigmaX.list[[i]] <- cor(X[startX:endX, ])
  }
  
  TargData.Otc <- Delta_Targ(SigmaY.list[[1]], SigmaX.list[[1]], nSum = 2*nx.vec[1], correlation=T)
  delta.0.hat <- Delta.list[[1]] <- TargData.Otc$delta
  delta_Dtrace_ret <- TargData.Otc$Dpmdtl
  lam2_Dts_list <- TargData.Otc$lambda
  Targloss <- as.numeric(TargData.Otc$loss)
  
  # # 检测Oracle数据集
  # 将单个辅助集与目标集用Mtd[[5]]来判断获得的Δ的loss.vec
  if(F){
  num_cores <- min(detectCores()-2,K)   # 单线
  # num_cores <- min(detectCores()-2, 4)    # 并行
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  
  
  
  
  
  ###------------------- 下面需要修改 ------------------###
  
  
  loss.Orac_detect <- foreach(j = 2:(K+1), .combine=list)%dopar%{
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
    OracleDetect(SigmaX.list, SigmaY.list, delta.0.hat, nx.vec,
                 wgt.mtd.idx, rho, alpha.num, j, lam2 = NULL)
  }
  stopCluster(cl)
  # for(i in seq_along(loss.Orac_detect)) print(loss.Orac_detect[[i]])
  
  
  {
  loss_flat_list <- flatten_list(loss.Orac_detect)
  loss.Orac_detect_df <- as.data.frame(do.call(rbind, loss_flat_list))
  }  # 将返回后的list转化为dataframe
  print(loss.Orac_detect_df)
  cat('p = ',p,' nx.Targ = ', nx.vec[1], ' K = ',K, ' A.size = ',A.size, '\n')
  
  stop()
  
  
  
  
  # 将Target_Only和K个Target&AUxi的loss值合并起来
  loss.Orac_detect <- as.numeric(c(Targloss, loss.Orac_detect))
  loss.Orac_detect <- format(round(loss.Orac_detect, 2), nsmall = 2)
  cat('Target and Targ_Auxi_bind Δ のloss 是：', paste(loss.Orac_detect), '\n')
  }
  
  # 对target数据集进行三折交叉验证，获取σ^
  if(F)
  {
  num_cores <- 3
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  loss_values.Targ <- CV_Dpmdtl.Targ(Y[1:ny.vec[1],], X[1: nx.vec[1],], cl)
  stopCluster(cl)

    rms_value <- sqrt(mean((loss_values.Targ - Targloss)^2))
  cat('Target 3折获得的loss：',loss_values.Targ,'\n')
  cat('Target 数据选出的Δ の loss =', Targloss,'\n')
  print(paste("differences 向量的均方根 (RMS) 值:", rms_value))
  loss.targ.Mean <- mean(loss_values.Targ)  # 即L0(0)
  }
  
  
  
  
  ###---------------------------- Prob Here! -----------------------------###
  ###----------------------- 用最终版MNO进行计算 -----------------------------###
  # # 检测Oracle数据集, 用transglm方法
  if(T){
  num_cores <- K
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  loss.Auxi_CV <- foreach(j = 2:(K+1), .combine=list)%dopar%{
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
    log_file <- paste0('j=',j,'_p =', p, '_K =', K, '_A.size =', A.size, '_nT=', n.vec[1],'_',timestamp, '.txt')
    sink(log_file)
    result <- CV_Dpmdtl.Auxi(Y,X, delta.0.hat, ny.vec, nx.vec, wgt.mtd.idx,
                   rho,lam2 = NULL, alpha.num, j)
    sink()
    result
    }
  stopCluster(cl)
  
  Orac_Det.flat <- flatten_list(loss.Auxi_CV)
  
  loss.Auxi_CV_df <- as.data.frame(do.call(rbind, Orac_Det.flat))
  
  colnames(loss.Auxi_CV_df) <- paste0("Norm_", 1:ncol(loss.Auxi_CV_df))
  print(loss.Auxi_CV_df)
  cat('p = ',p,' nx.Targ = ', nx.vec[1], ' K = ',K, ' A.size = ',A.size, '\n')
  stop()
  
  
  
  {
    # 假设每个核返回6个元素向量，我们需要将长向量按6个元素一组进行切分
    # 将 loss.Auxi_CV 转换为矩阵，每行6个元素
    num_elements_per_core <- 6
    loss.Auxi_CV_matrix <- matrix(loss.Auxi_CV, ncol = num_elements_per_core, byrow = TRUE)
    
    # 将矩阵转换为数据框
    loss.Auxi_CV_df <- as.data.frame(loss.Auxi_CV_matrix)
    
    # 为数据框的列命名（可根据实际含义命名）
    colnames(loss.Auxi_CV_df) <- paste0("V", 1:num_elements_per_core)
    
    # 打印转换后的数据框
    print(loss.Auxi_CV_df)
    
  }
  str(loss.Auxi_CV)         # undone 这里有问题  # print出来的结果是NULL
  print(loss.Auxi_CV)  # 与Target_3 Folds 差别很小，到0.0001分位上才有变化
  }
  
  ###------------------- C0_Test ------------------###
{
  C0.final <- NA  # c(0.52, 0.5, 0.48, 0.45)
  loss.Orac_detect <- as.numeric(loss.Orac_detect)
  for(C0 in c(0.2, 0.48, 0.45)){
    Thres <- loss.Orac_detect[1] - C0 * rms_value
    A.orac.idx<- c()
    for(t in 2:(K+1)) {
      if(loss.Orac_detect[[t]] < Thres){
        A.orac.idx <- c(A.orac.idx,t-1)
      }}
    if(!is.null(A.orac.idx)){
      cat('C0 is ', C0, ', Threshold is ',Thres,',', '\n')
      cat('Transferable sources index are:', A.orac.idx, '\n')
      C0.final <- C0
      break
    }
    else{cat('C0 is ', C0, ', Threshold is ',Thres,',', ' No oracle Source Detected!','\n')}
  }
}
  # return(list(has_oracle = FALSE,u = 11))
  

  if(T){
    if (length(A.orac.idx) < 1 ) {
      
      return(list(has_oracle = FALSE, u = 11))  # 返回一个标志，表示没有Oracle集
    } else {
      TdeltaA.list <- TdeltaA.list[A.orac.idx]
    }
  }
  
  #  Target 和 Data_pooled(Σ_Wgt_All)の操作
  if(T){
    sorted_indices <- order(lam2_Dts_list)    # 首先获取 lam2_Dts_list 的排序索引
    lam2_Dts_list <- lam2_Dts_list[sorted_indices]    # 使用排序索引对 lam2_Dts_list 进行排序
    delta_Dtrace_ret <- delta_Dtrace_ret[sorted_indices]     # 使用相同的排序索引对 delta_Dtrace_ret 进行排序
    
    # 获得Dtrace对Target数据集的λ2.list和DiffNet.list,将其与Tdelta做比较
    Dtrace_TargRet <- Fitness.Est.lam2list(delta_Dtrace_ret, Tdelta, lam2_Dts_list)
    Dtrace_TargRet <- Dtrace_TargRet[complete.cases(Dtrace_TargRet), ]
  
    Dts.Data_Pooled <- DeltaA.MNO.Dts(SigmaX.list, SigmaY.list, delta.0.hat, BDiff.est.stf = NULL, nx.vec,
                                      wgt.mtd.idx, rho, lam2 = NULL,alpha.num)
    DiffNet_Data_Pooled.Gns <- Fitness.Est.lam2list(Dts.Data_Pooled$DiffNet.ret.list, Tdelta, Dts.Data_Pooled$lam2.list)
    
    # Dts.Data_Pooled <- Dpmdtl(Y[1:sum(ny.vec[1:(A.size+1)]), ],X[1:sum(ny.vec[1:(A.size+1)]), ], correlation=T, tuning='bic')
    # Dts.Data_Pooled <- Dpmdtl(Y, X, correlation=T, tuning='bic')  # 所有数据pool到一起
    # DiffNet_Data_Pooled.Gns <- Fitness.Est.lam2list(Dts.Data_Pooled$Dpmdtl, Tdelta, Dts.Data_Pooled$lambda)
  }  
  
  print("已经完成TL准备工作")
  if(T){
    lam2.inuse <-max(apply(abs(Delta.list[[1]]), 2, sum)) / (log(p) * n.vec[1])  # lam1过大
    deltaTL_BDiffest.Otc <- delta.GGM.trans(Delta.list, SigmaX.list, SigmaY.list, n.vec, nx.vec,
                                            A.size, A.lambda = NULL, A.orac.idx = A.orac.idx, wgt.mtd, 
                                            method = NULL, rho = 1, lam1 = NULL, lam2 = NULL,
                                            lam2.inuse, Cents, ratio.min, ratio.max)
    deltaTL.outcome.mtd <- deltaTL_BDiffest.Otc$delta.outcome.list 
    print("已经完成Trans工作")
    
    if (wgt.mtd == 'num') {
      alpha.vec <- n.vec[c(1, A.orac.idx+1)] / sum(n.vec[c(1, A.orac.idx+1)])
    } else {
      alpha.vec <- dis1_infi.wgt(TdeltaA.list, Tdelta, length(A.orac.idx), nx.vec[c(1, A.orac.idx+1)][-1])
    }
    
    
    BDiff.STF.Gns <- fitness.te(deltaTL_BDiffest.Otc$BDiff.est.stf, Tdelta - Reduce('+', mapply(function(A, B) A * B, TdeltaA.list, alpha.vec, SIMPLIFY = FALSE)))
    BDiff.ADMM.Gns <- fitness.te(deltaTL_BDiffest.Otc$BDiff.est.admm, Tdelta - Reduce('+', mapply(function(A, B) A * B, TdeltaA.list, alpha.vec, SIMPLIFY = FALSE)))
    lam1 <- deltaTL_BDiffest.Otc$lam1  
    
    lam2_stf.list <- lam2_admm.list <- delta.TL.admm <- delta.TL.stf <- list()
    for (j in 1:(ratio.max*Cents+1)) {
      lam2_stf.list[[j]] <- deltaTL.outcome.mtd[[1]][[j]]$lam2
      lam2_admm.list[[j]] <- deltaTL.outcome.mtd[[2]][[j]]$lam2
      delta.TL.stf[[j]] <- deltaTL.outcome.mtd[[1]][[j]]$delta
      delta.TL.admm[[j]] <- deltaTL.outcome.mtd[[2]][[j]]$delta
    }
    stf.TL.Gns <- Fitness.Est.lam2list(delta.TL.stf, Tdelta, lam2_stf.list)
    admm.TL.Gns <- Fitness.Est.lam2list(delta.TL.admm, Tdelta, lam2_admm.list)
    
    print("已经完成Mtdの分流工作")
    
    Dtl.re.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[3]]$delta.dtl.re.list, Tdelta, deltaTL.outcome.mtd[[3]]$nlambda.list)
    Dtl_sigma_wgt.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[4]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[4]]$lam2.list)
    Dtl.A2T.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[5]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[5]]$lam2.list)
    Dtl.A2T_OraStruc.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[6]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[6]]$lam2.list)
    
    list(
      has_oracle = TRUE,  # 标志是否有Oracle集
      BDiff.STF.Gns = BDiff.STF.Gns,
      BDiff.ADMM.Gns = BDiff.ADMM.Gns,
      stf.TL.Gns = stf.TL.Gns, 
      admm.TL.Gns = admm.TL.Gns, 
      Dtl_re.Gns = Dtl.re.Gns,
      Dtl_sigma_wgt.Gns = Dtl_sigma_wgt.Gns,
      Dtl.A2T.Gns = Dtl.A2T.Gns,
      Dtrace_TargRet = Dtrace_TargRet,
      DiffNet_Data_Pooled.Gns = DiffNet_Data_Pooled.Gns,
      Dtl.A2T_OraStruc.Gns = Dtl.A2T_OraStruc.Gns,
      lam1 = lam1
    )
  }
  
}


Parallel_Otc_Combined <- function(i,K,A.size,p,n.vec){
  if(T){
    library(parallel)
    library(foreach)
    library(doParallel)
    library(ggplot2)
    library(openxlsx)
    library(dplyr)
    library(igraph)
    library(abind)
    library(MASS)
    library(Matrix)
    library(mvtnorm)
    library(pROC)
    library(writexl)
    library(tidyr)
    library(readxl)
    # setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Outcome_Output_Demo')
    setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1014')
    # setwd('/home/chenran/Outcome_Output')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.DiffNet.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_Functions_revised.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_STF_ADMM.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/dtl_TL_Solus.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_Gen_4mtds_Big_Loop.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet.GGM.trans_rewrite.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/MVDN_Code/graph.generate.R')
  }
  valid_results  <- run_parallel_simulation(i,K,A.size,p,n.vec)
  # valid_results <- Filter(function(x) x$has_oracle, valid_results)  # 提取有效的结果并保存
  
  if(valid_results$has_oracle == FALSE){
    cat('No oracle source is detected, please use the Target data only!\n')
  }
  else{
    BDiff.STF.all.Gns <- valid_results$BDiff.STF.Gns
    BDiff.ADMM.all.Gns <- valid_results$BDiff.ADMM.Gns
    lam1 <- valid_results$lam1
    # 将lam1作为一个常数列，添加到BDiff.STF.Gns的第一列
    BDiff.STF.all.Gns <- cbind(lam1 = lam1, BDiff.STF.all.Gns)
    BDiff.ADMM.all.Gns <- cbind(lam1 = lam1, BDiff.ADMM.all.Gns)
    
    stf.TL.Gns <- valid_results$stf.TL.Gns
    admm.TL.Gns <- valid_results$admm.TL.Gns
    
    Dtl_re.Gns <- valid_results$Dtl_re.Gns
    
    Dtl_sigma_wgt.Gns <- valid_results$Dtl_sigma_wgt.Gns
    Dtl.A2T.Gns <- valid_results$Dtl.A2T.Gns
    Dtl.A2T_OraStruc.Gns <- valid_results$Dtl.A2T_OraStruc.Gns
    Dtrace_TargRet <- valid_results$Dtrace_TargRet
    # Dtrace_TargRet <- Dtrace_TargRet[order(Dtrace_TargRet$Lam2), ]
    DiffNet_Data_Pooled.Gns <- valid_results$DiffNet_Data_Pooled.Gns
    # DisRate.df <- valid_results$DisRate.df
    #
    output_file_name <- paste0("Once_p=", p, ",A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2])
    
    Mtd_Combined_File <- paste0(output_file_name, ".xlsx")
    Combine_All_Results(BDiff.STF.all.Gns, BDiff.ADMM.all.Gns, stf.TL.Gns, admm.TL.Gns, Dtl_re.Gns, Dtl_sigma_wgt.Gns, 
                        Dtl.A2T.Gns, Dtrace_TargRet, DiffNet_Data_Pooled.Gns,  Dtl.A2T_OraStruc.Gns, Mtd_Combined_File)
    print("Combine_All_Results完毕")
    ###---------------------------- ROC&PR_Paint_Area -----------------------------###
    print(paste0("绘制p=", p, "_A.size=", A.size, ",nT=", n.vec[1], ",nS=", n.vec[2], "的ROC/PR曲线"))
    ROC_PR_Otc_File  <- paste0(output_file_name, ".png")
    ROC_PR_Paints(Mtd_Combined_File, c(2,3,4,5,6,7,8,9), ROC_PR_Otc_File = ROC_PR_Otc_File)
  }
}

###---------------------------- Crunch_Area -----------------------------###
StartTime <- Sys.time()
print(StartTime)

options(error = NULL)
K <- 10; A.size = 5
i = 5; p=100

{
n.vec <- c(100, rep(200, K));    # nx <- ny <- 60
# n.vec <- c(150, rep(300, K))   # nx <- ny <- 100
# n.vec <- c(180, rep(360, K))   # nx <- ny <- 100
# n.vec <- c(200, rep(400, K))   # nx <- ny <- 100
# n.vec <- c(300, rep(600, K))   # nx <- ny <- 100
# n.vec <- c(400, rep(800, K))   # nx <- ny <- 200
# n.vec <- c(600, rep(1200, K))  # nx <- ny <- 200
# n.vec <- c(1000, rep(2000, K)) # nx <- ny <- 500
# lam2.inuse <- if(Norms_Dts.delta>1) sqrt(log(n.vec[1])/p)/Norms_Dts.delta else Norms_Dts.delta/sqrt(log(n.vec[1])/p)
} 
Parallel_Otc_Combined(i, K, A.size,p=100,n.vec)   # p = 120



  ###----------------------------Once_Crunch p Differs -----------------------------###
# 
# # p/n.vec in c, 连续进行多轮并行运算
# dim_values <- c(100)  # Define the p values to iterate over
# A.size_values <- list(
#   c(3,5) # First set of A.size values
# )
# 
# for (p in dim_values) {
#   for (A_set in A.size_values) {
#     timestamp <- format(Sys.time(), "%m%d_%H%M")
#     num_cores_Outer <- 2
#     cl_outer <- makeCluster(num_cores_Outer)
#     registerDoParallel(cl_outer)
# 
#     foreach(A.size = A_set) %dopar% {
#       setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1014')
#       log_file <- paste0('p =', p, '_K =', K, '_A.size =', A.size, '_nT=', n.vec[1],'_',timestamp, '.txt')
#       sink(log_file)
#       Parallel_Otc_Combined(i, K, A.size, p, n.vec)
#       sink()
#     }
# 
#     stopCluster(cl_outer)
# }
# }


EndTime <- Sys.time()
Progress_Time <- EndTime - StartTime
print(Progress_Time)


rm(list = ls())
gc()


  
# 全注释
{
# Parallel_Otc_Combined(i, K,A.size,p=20,n.vec)   # p = 20 for test
# Parallel_Otc_Combined(i, K,A.size,p=50,n.vec)   # p = 50
# Parallel_Otc_Combined(i, K,A.size,p=80,n.vec)   # p = 80
# Parallel_Otc_Combined(i, K,A.size,p=100,n.vec)   # p = 100
# Parallel_Otc_Combined(i, K,A.size,p=120,n.vec)   # p = 120
# Parallel_Otc_Combined(i, K,A.size,p=150,n.vec)   # p = 150
# Parallel_Otc_Combined(i, K,A.size,p=180,n.vec)   # p = 180
# Parallel_Otc_Combined(i, K,A.size,p=200,n.vec)   # p = 200
# Parallel_Otc_Combined(i, K,A.size,p=260,n.vec)   # p = 200
# Parallel_Otc_Combined(i, K,A.size,p=300,n.vec)   # p = 300
# Parallel_Otc_Combined(i, K,A.size,p=400,n.vec)   # p = 300
# Parallel_Otc_Combined(i, K,A.size,p=500,n.vec)   # p = 500
# Parallel_Otc_Combined(i, K,A.size,p=1000,n.vec)   # p = 1000
}