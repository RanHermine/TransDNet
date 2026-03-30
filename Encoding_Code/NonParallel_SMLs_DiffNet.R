# 2024-08-23周五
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
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1009')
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

#  c('STF', 'ADMM', 'Dtl.re', 'Dtl.Sig_wgt','Dtl.A2T', 'Dtrace', 'Dts_Data_Pooled','Dtl.A2T_OraStruc')
###---------------------------- Funcs_Test -----------------------------###
run_parallel_simulation <- function(i,K,A.size,p,n.vec) {
  # cat("这是第", i, "次实验\n")
  # cat(paste("这是第", i, "次实验\n"), file = "parallel_log.txt", append = TRUE)
  if(TRUE){
    set.seed(0619)  # 保证每次产生的seed.list不变
    seed.list <- sample(1:100, 100, replace = FALSE)
    rto <- 1.5; rho <- 1
    delta.Dtrace.Orig.list <- list()
    Cents <- 1; ratio.min <- 0.9; ratio.max <- 1
    stf.all.Gns <- admm.all.Gns <- Method_3rd_4th.all.Gns <- BDiff.STF.all.Gns <- BDiff.ADMM.all.Gns <- DisRate.df <- data.frame()
    
    delta.Dtrace.Auxi <- TdeltaA.list <- list()
    nx.vec <- ny.vec <- n.vec/2
    
    seed1.X <- seed.list[[91]]
    seed1.Y <- seed.list[[73]]
    seed2.X <- seed.list[[5*i+1]]
    seed2.Y <- seed.list[[5*i+2]]
    seed3.X <- seed.list[[5*i+3]]
    seed3.Y <- seed.list[[5*i]]
  }
  Data.X <- Data.Generation.IG(K, A.size, nx.vec, p, graph = "small-world", m = 2, seed1.X, seed2.X, seed3.X, ntest = 100)
  X <- Data.X$X
  TThetaX <- Data.X$Theta0
  ThetaAX.list <- Data.X$ThetaA.list
  
  Data.Y <- Data.Generation.HG(TThetaX,K, A.size, nx.vec, p, graph = "small-world", m = 2, seed1.Y, seed2.Y, seed3.Y, ntest = 100)
  Y <- Data.Y$X
  TThetaY <- Data.Y$Theta0
  ThetaAY.list <- Data.X$ThetaA.list
  
  Tdelta <- TThetaY - TThetaX
  TdeltaA.list <- mapply(function(A, B) A - B, ThetaAY.list, ThetaAX.list, SIMPLIFY = FALSE)
  # cat(paste("这是第", i, "次实验\n"), file = "parallel_log.txt", append = TRUE)
  
  
  
  # ### ------------对X和Y直接做Dtrace _包括Target & Auxi-------------###
  
  # Dts.Data_Pooled <- Dpmdtl(Y[1:sum(ny.vec[1:A.size]), ],X[1:sum(ny.vec[1:A.size]), ], correlation=TRUE, tuning='bic')
  # DiffNet_Data_Pooled.Gns <- Fitness.Est.lam2list(Dts.Data_Pooled$Dpmdtl, Tdelta, Dts.Data_Pooled$lambda)
  # 
  SigmaX.list <- SigmaY.list <- Delta.list <- list()
  for (j in 1:(K + 1)) {
    result <- process_Dpmdtl(Y=Y, X=X, nx.vec, ny.vec, j)
    SigmaX.list[[j]] <- result$SigmaX
    SigmaY.list[[j]] <- result$SigmaY
    Delta.list[[j]] <- result$Delta
    if(j == 1){
      print('开始进行Dtrace初始运算')
      # str(result)
      DiffNet_Dts.list <- result$ret.Dts.list
      lam2_Dts_list <- result$lam2.Dts.list
    }
  } 
  if(F){
    #  Tdelta和Target.ret.list的矩阵一览
    wb <- createWorkbook()
    
    addWorksheet(wb, "Tdelta")
    writeData(wb, sheet = "Tdelta", as.data.frame(Tdelta))
    
    for (i in seq_along(DiffNet_Dts.list)) {
      sheet_name <- paste0("TRet", i )  # 从第二个工作表开始
      addWorksheet(wb, sheet_name)
      writeData(wb, sheet = sheet_name, as.data.frame(DiffNet_Dts.list[[i]]))
    }
    saveWorkbook(wb, file = "TargetRet & Tdelta.xlsx", overwrite = TRUE)
  }
  
  sorted_indices <- order(lam2_Dts_list)    # 首先获取 lam2_Dts_list 的排序索引
  lam2_Dts_list <- lam2_Dts_list[sorted_indices]    # 使用排序索引对 lam2_Dts_list 进行排序
  DiffNet_Dts.list <- DiffNet_Dts.list[sorted_indices]     # 使用相同的排序索引对 DiffNet_Dts.list 进行排序
  
  # 获得Dtrace对Target数据集的λ2.list和DiffNet.list,将其与Tdelta做比较
  DiffNet_Dts.Gns <- Fitness.Est.lam2list(DiffNet_Dts.list, Tdelta, lam2_Dts_list)
  # DiffNet_Dts.Gns <- DiffNet_Dts.Gns[complete.cases(DiffNet_Dts.Gns), ]
  
  delta.Dtrace.Auxi[[i]]<- Delta.list[-1]
  Dis_Once <- sapply(1:K, function(k) Mat.Norms(delta.Dtrace.Auxi[[i]][[k]], Delta.list[[1]])$L1_Infi_Mat_Minus_Tmat)
  
  Norms_Dts.delta <- Mat.Norms(Delta.list[[1]])$L1_Infi_Mat
  print(paste('Norms_Dts.delta is',Norms_Dts.delta,', sqrt(log(n)/p) is', sqrt(log(n.vec[1])/p) ))
  
  DisRate <- Dis_Once/Norms_Dts.delta
  DisRate <- c(Norms_Dts.delta,DisRate)
  A.orac.idx <- which(DisRate <= rto)
  A.orac.idx <- A.orac.idx[order(DisRate[A.orac.idx])]
  
  A.orac.idx_str <- paste(A.orac.idx, collapse = ",")
  DisRate.df <- rbind(DisRate.df, c(i, DisRate, A.orac.idx_str))  # 将 DisRate 和 A.orac.idx_str 作为新行绑定到 DisRate.df 中
  colnames(DisRate.df) <- c("Times", 'Norms_Dts.delta',paste0("DisRate_Auxi_Targ_", 1:K), 'Orac_Index')
  
  A.orac.idx <- A.orac.idx[-1]
  if(F){
    if (length(A.orac.idx) < 3 ) {
      return(list(has_oracle = FALSE,
                  Norms_Dts.delta = Norms_Dts.delta,
                  DisRate.df = DisRate.df))  # 返回一个标志，表示没有Oracle集
    } else {
      A.orac.idx <- A.orac.idx[1:3]   ####只取前三个Auxi_Studies
      TdeltaA.list <- TdeltaA.list[A.orac.idx]
      A.orac.idx <- c(1, A.orac.idx + 1)
      
      Delta.list <- Delta.list[A.orac.idx]
      SigmaX.list <- SigmaX.list[A.orac.idx]
      SigmaY.list <- SigmaY.list[A.orac.idx]
      n.vec <- n.vec[A.orac.idx]
      nx.vec <- nx.vec[A.orac.idx]
      ny.vec <- ny.vec[A.orac.idx]
    }
  }
  if(T){
    # A.orac.idx <- c(1:A.size)
    A.orac.idx <- c(1:A.size)
    A.orac.idx <- c(1, A.orac.idx + 1)
    TdeltaA.list <- TdeltaA.list[A.orac.idx[-1]]
    Delta.list <- Delta.list[A.orac.idx]
    SigmaX.list <- SigmaX.list[A.orac.idx]
    SigmaY.list <- SigmaY.list[A.orac.idx]
    n.vec <- n.vec[A.orac.idx]
    nx.vec <- nx.vec[A.orac.idx]
    ny.vec <- ny.vec[A.orac.idx]
  }
  # print(sum(ny.vec[1:A.size]))
  Dts.Data_Pooled <- Dpmdtl(Y[1:sum(ny.vec[1:(A.size+1)]), ],X[1:sum(ny.vec[1:(A.size+1)]), ], correlation=TRUE, tuning='bic')
  # Dts.Data_Pooled <- Dpmdtl(Y,X, correlation=TRUE, correlation=TRUE, tuning='bic')
  DiffNet_Data_Pooled.Gns <- Fitness.Est.lam2list(Dts.Data_Pooled$Dpmdtl, Tdelta, Dts.Data_Pooled$lambda)
  
  # 写出delta.Pooled_Oracle与Tdelta的大致比较情况
  if(F){
    sigmax.pooled <- Dts.Data_Pooled$SigmaX
    sigmay.pooled <- Dts.Data_Pooled$SigmaY
    ret.list.pooled <- Dts.Data_Pooled$Dpmdtl
    n.pooled <- sum(ny.vec[1:(A.size+1)])
    penalty.pooled <- log(n.pooled)
    DeltaBest.idx <- dpmdtl.ic(sigmax.pooled, sigmay.pooled, ret.list.pooled, n.pooled, penalty.pooled)[[4]]
   
    wb <- createWorkbook()
    addWorksheet(wb,'Tdelta')
    writeData(wb,sheet = 'Tdelta', as.data.frame(Tdelta))
    
    addWorksheet(wb,'Delta.pooled')
    writeData(wb,sheet = 'Delta.pooled',as.data.frame(ret.list.pooled[[DeltaBest.idx]]))
    saveWorkbook(wb,file='Target & Pooled_Oracle.xlsx')
    print(paste0('tr(Δ.TL) = ', sum(diag(ret.list.pooled[[DeltaBest.idx]]))))
    
}
    print("已经完成TL准备工作")
  
  wgt.mtd <- 'num-diff'
  # wgt.mtd <- 'num'
  # lam2.inuse <-0.01*max(apply(abs(Delta.list[[1]]), 2, sum)) / sqrt(log(p) * n.vec[1])  # lam1过大
  lam2.inuse <-max(apply(abs(Delta.list[[1]]), 2, sum)) / (log(p) * n.vec[1])  # lam1过大
  # lam2.inuse <- 0
  cat('λ2 = ', lam2.inuse,'\n')
  
  deltaTL_BDiffest.Otc <- delta.GGM.trans(Delta.list, SigmaX.list, SigmaY.list, n.vec, nx.vec,
                                          A.lambda = NULL, A.orac = NULL, wgt.mtd, 
                                          method = NULL, rho = 1, lam1 = NULL, lam2 = NULL,
                                          lam2.inuse, Cents, ratio.min, ratio.max)
  deltaTL.outcome.mtd <- deltaTL_BDiffest.Otc$delta.outcome.list 
  print("已经完成Trans工作")
  
  alpha.vec <- if (wgt.mtd == 'num') n.vec[-1]/sum(n.vec[-1]) else dis1_infi.wgt(TdeltaA.list, Tdelta, length(A.orac.idx)-1, nx.vec[-1])
  
  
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
  list(
    has_oracle = TRUE,  # 标志是否有Oracle集
    BDiff.STF.Gns = BDiff.STF.Gns,
    BDiff.ADMM.Gns = BDiff.ADMM.Gns,
    stf.TL.Gns = stf.TL.Gns, 
    admm.TL.Gns = admm.TL.Gns, 
    Dtl_re.Gns = Dtl.re.Gns,
    Dtl_sigma_wgt.Gns = Dtl_sigma_wgt.Gns,
    Dtl.A2T.Gns = Dtl.A2T.Gns,
    DiffNet_Dts.Gns = DiffNet_Dts.Gns,
    DiffNet_Data_Pooled.Gns = DiffNet_Data_Pooled.Gns,
    DisRate.df = DisRate.df,
    lam1 = lam1
  )
}

ROC_PR_Paints <- function(Mtd_Combined_File, selected_sheets, ROC_PR_Otc_File) {
  
  # 设置绘图所需的颜色、形状、大小
  colors <- c("red", "green", "purple", "orange","#32CD32", "blue",'cyan')
  legend_labels <- c('STF', 'ADMM', 'Dtl.re', 'Dtl.Sig_wgt','Dtl.A2T', 'Dtrace', 'Dts_Data_Pooled')
  shapes <- c(16, 17, 18, 19, 20, 15, 14)
  size <- 1.5  # 点的大小
  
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

Parallel_Otc_Combined <- function(K,A.size,p,n.vec){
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
    setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1009')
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
  valid_results  <- run_parallel_simulation(i=3,K,A.size,p,n.vec)
  
  # valid_results <- Filter(function(x) x$has_oracle, result_list)  # 提取有效的结果并保存
  if(valid_results[[1]]==FALSE){
    print(valid_results[[2]])
    print(valid_results[[3]])
    EndTime <- Sys.time()
    Progress_Time <- EndTime - StartTime
    print(Progress_Time)
    stop(paste('本次实验p=',p,'nT=', n.vec[1],'nS=', n.vec[2],'没有Oracle集，无法迁移'))
  }
  
  BDiff.STF.all.Gns <- valid_results$BDiff.STF.Gns
  BDiff.ADMM.all.Gns <- valid_results$BDiff.ADMM.Gns
  lam1 <- valid_results$lam1
  # 将lam1作为一个常数列，添加到BDiff.STF.Gns的第一列
  BDiff.STF.all.Gns <- cbind(lam1 = lam1, BDiff.STF.all.Gns)
  BDiff.ADMM.all.Gns <- cbind(lam1 = lam1, BDiff.ADMM.all.Gns)
  
  stf.TL.Gns <- valid_results$stf.TL.Gn
  admm.TL.Gns <- valid_results$admm.TL.Gns
  
  Dtl_re.Gns <- valid_results$Dtl_re.Gns
  Dtl_sigma_wgt.Gns <- valid_results$Dtl_sigma_wgt.Gns
  Dtl.A2T.Gns <- valid_results$Dtl.A2T.Gns
  
  DiffNet_Dts.all.Gns <- valid_results$DiffNet_Dts.Gns
  DiffNet_Dts.all.Gns <- DiffNet_Dts.all.Gns[order(DiffNet_Dts.all.Gns$Lam2), ]
  DiffNet_Data_Pooled.Gns <- valid_results$DiffNet_Data_Pooled.Gns
  DisRate.df <- valid_results$DisRate.df
  
  timestamp <- format(Sys.time(), "%m%d_%H%M")
  # output_file_name <- paste0("Once_p=", p, ",A.size", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2], "_", timestamp)
  output_file_name <- paste0("Once_p=", p, ",A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2])
  
  dir.create(file.path(getwd(), output_file_name))
  setwd(file.path(getwd(), output_file_name))
  
  Mtd_Combined_File <- paste0(output_file_name, ".xlsx")
  Combine_All_Results(BDiff.STF.all.Gns, BDiff.ADMM.all.Gns, stf.TL.Gns, admm.TL.Gns, Dtl_re.Gns, Dtl_sigma_wgt.Gns, Dtl.A2T.Gns, DiffNet_Dts.all.Gns, DiffNet_Data_Pooled.Gns, DisRate.df, Mtd_Combined_File)
  print("Combine_All_Results完毕")
  ###---------------------------- ROC&PR_Paint_Area -----------------------------###
  print(paste0("现在开始画p=", p, ",A.size=", A.size, ",nT=", n.vec[1], ",nS=", n.vec[2], "的ROC曲线"))
  ROC_PR_Otc_File  <- paste0(output_file_name, ".png")
  ROC_PR_Paints(Mtd_Combined_File, c(2,3,4,5,6,7,8), ROC_PR_Otc_File = ROC_PR_Otc_File)
}


###---------------------------- Crunch_Area -----------------------------###
options(error = NULL)

K <- 10
A.size <- 7
# n.vec <- c(40, rep(60, K))     # nx <- ny <- 50
# n.vec <- c(100, rep(200, K))   # nx <- ny <- 100
# n.vec <- c(200, rep(400, K))   # nx <- ny <- 100
n.vec <- c(300, rep(600, K))   # nx <- ny <- 100
# n.vec <- c(400, rep(800, K))   # nx <- ny <- 200
# n.vec <- c(600, rep(1200, K))    # nx <- ny <- 200
# n.vec <- c(1000, rep(2000, K)) # nx <- ny <- 500
# lam2.inuse <- if(Norms_Dts.delta>1) sqrt(log(n.vec[1])/p)/Norms_Dts.delta else Norms_Dts.delta/sqrt(log(n.vec[1])/p)

StartTime <- Sys.time(); 
print(StartTime)
###----------------------------Once_Crunch p Differs -----------------------------###
# Parallel_Otc_Combined(K,A.size,p=20,n.vec)   # p = 20
# Parallel_Otc_Combined(K,A.size,p=50,n.vec)   # p = 20
# Parallel_Otc_Combined(K,A.size,p=100,n.vec)   # p = 100
Parallel_Otc_Combined(K,A.size,p=120,n.vec)   # p = 120
# Parallel_Otc_Combined(K,A.size,p=150,n.vec)   # p = 150
# Parallel_Otc_Combined(K,A.size,p=180,n.vec)   # p = 180
# Parallel_Otc_Combined(K,A.size,p=200,n.vec)   # p = 200
# Parallel_Otc_Combined(K,A.size,p=300,n.vec)   # p = 300
# Parallel_Otc_Combined(K,A.size,p=500,n.vec)   # p = 500
# Parallel_Otc_Combined(K,A.size,p=1000,n.vec)   # p = 1000


# 
# for(A.size in c(3,5,7,9)){
#   n.vec <- c(100, rep(200, K))   # nx <- ny <- 100
#   Parallel_Otc_Combined(K,A.size,p=150,n.vec)   # p = 150
# }


EndTime <- Sys.time()
Progress_Time <- EndTime - StartTime
print(Progress_Time)


rm(list = ls())
gc()

getwd()
###---------------------------- 在ROC和PR上注明λ2.bm的大小 -----------------------------###

