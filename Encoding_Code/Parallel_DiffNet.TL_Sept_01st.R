# 2024-08-30-Friday
# 吴尘染_金融研究院_应用统计

# Circle_To be improved
# 1. 生成横跨整个坐标轴的ROC曲线，不同λ2.inuse的取值，多次循环的结果全部rbind一起，最后STF和ADMM合并画一个ROC
# 2. 制成和Dtrace_Article一样的图表 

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
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_4_Test')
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

###---------------------------- Functions_Area -----------------------------###

run_parallel_simulation <- function(i,K,p,n.vec,lam2.inuse) {
  # cat("这是第", i, "次实验\n")
  # cat(paste("这是第", i, "次实验\n"), file = "parallel_log.txt", append = TRUE)
  if(TRUE){
    setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Outcome_Output')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.DiffNet.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_Functions_revised.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_STF_ADMM.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_Solu_3rd_4th_DTL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_Gen_4mtds_Big_Loop.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet.GGM.trans_rewrite.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/MVDN_Code/graph.generate.R')
  }
  if(TRUE){
    set.seed(1203)  # 保证每次产生的seed.list不变
    seed.list <- sample(1:10000000, 3000, replace = FALSE)
    rto <- 1; A.size <- 3; rho <- 1
    delta.Dtrace.Orig.list <- list()
    Cents <- 10; ratio.min <- 0.1; ratio.max <- 10
    stf.all.Gns <- admm.all.Gns <- Method_3rd_4th.all.Gns <- BDiff.STF.all.Gns <- BDiff.ADMM.all.Gns <- DisRate.df <- data.frame()
    
    delta.Dtrace.Auxi <- TdeltaA.list <- list()
    nx.vec <- ny.vec <- n.vec/2
    
    seed1.X <- seed.list[[19]]
    seed1.Y <- seed.list[[06]]
    seed2.X <- seed.list[[4*i+1]]
    seed2.Y <- seed.list[[4*i+2]]
    seed3.X <- seed.list[[4*i+3]]
    seed3.Y <- seed.list[[4*i]]
  }
  rm(seed.list)
  # Data.X <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.X, seed2.X, seed3.X, ntest = 100)
  Data.X <- Data.Generation.IG(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.X, seed2.X, seed3.X, ntest = 100)
  X <- Data.X$X
  TThetaX <- Data.X$Theta0
  ThetaAX.list <- Data.X$ThetaA.list
  
  # Data.Y <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.Y, seed2.Y, seed3.Y, ntest = 100)
  Data.Y <- Data.Generation.HG(TThetaX, K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.Y, seed2.Y, seed3.Y, ntest = 100)
  Y <- Data.Y$X
  TThetaY <- Data.Y$Theta0
  ThetaAY.list <- Data.Y$ThetaA.list
  
  Tdelta <- TThetaY - TThetaX
  TdeltaA.list <- mapply(function(A, B) A - B, ThetaAY.list, ThetaAX.list, SIMPLIFY = FALSE)
  
  SigmaX.list <- SigmaY.list <- Delta.list <- list()
  for (j in 1:(K + 1)) {
    result <- process_Dpmdtl(X, Y, nx.vec, ny.vec, j)
    SigmaX.list[[j]] <- result$SigmaX
    SigmaY.list[[j]] <- result$SigmaY
    Delta.list[[j]] <- result$Delta
    if(j == 1){
      print('j==1')
      # str(result)
      DiffNet_Dts.list <- result$ret.Dts.list
      lam2_Dts_list <- result$lam2.Dts.list
    }
  }
  rm(Data.X, X, Data.Y, Y)
  sorted_indices <- order(lam2_Dts_list)    # 首先获取 lam2_Dts_list 的排序索引
  lam2_Dts_list <- lam2_Dts_list[sorted_indices]    # 使用排序索引对 lam2_Dts_list 进行排序
  DiffNet_Dts.list <- DiffNet_Dts.list[sorted_indices]     # 使用相同的排序索引对 DiffNet_Dts.list 进行排序
  
  # 获得Dtrace对Target数据集的λ2.list和DiffNet.list,将其与Tdelta做比较
  DiffNet_Dts.Gns <- Fitness.Est.lam2list(DiffNet_Dts.list, Tdelta, lam2_Dts_list)
  
  delta.Dtrace.Auxi[[i]]<- Delta.list[-1]
  Dis_Once <- sapply(1:K, function(k) Mat.Norms(delta.Dtrace.Auxi[[i]][[k]], Delta.list[[1]])$L1_Infi_Mat_Minus_Tmat)
  
  Norms_Dts.delta <- Mat.Norms(Delta.list[[1]])$L1_Infi_Mat
  DisRate <- Dis_Once/Norms_Dts.delta
  A.orac.idx <- which(DisRate <= rto)
  
  A.orac.idx_str <- paste(A.orac.idx, collapse = ",")
  DisRate.df <- rbind(DisRate.df, c(i, DisRate, A.orac.idx_str))  # 将 DisRate 和 A.orac.idx_str 作为新行绑定到 DisRate.df 中
  colnames(DisRate.df) <- c("Times", paste0("DisRate_Auxi_Targ_", 1:K), 'Orac_Index')

  if(F)
{  if (length(A.orac.idx) < 3) {
    return(list(has_oracle = FALSE,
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
    A.orac.idx <- c(1,2,3,4)
    
    Delta.list <- Delta.list[A.orac.idx]
    SigmaX.list <- SigmaX.list[A.orac.idx]
    SigmaY.list <- SigmaY.list[A.orac.idx]
    n.vec <- n.vec[A.orac.idx]
    nx.vec <- nx.vec[A.orac.idx]
    ny.vec <- ny.vec[A.orac.idx]
  }
  wgt.mtd <- 'num-diff'
  deltaTL_BDiffest.Otc <- delta.GGM.trans(Delta.list, SigmaX.list, SigmaY.list, n.vec, nx.vec,
                                          A.lambda = NULL, A.orac = NULL, wgt.mtd, 
                                          method = NULL, rho = 1, lam1 = NULL, lam2 = NULL,
                                          lam2.inuse, Cents, ratio.min, ratio.max)
  deltaTL.outcome.mtd <- deltaTL_BDiffest.Otc$delta.outcome.list 
  
  alpha.vec <- if (wgt.mtd == 'num') n.vec[-1]/sum(n.vec[-1]) else dis1_infi.wgt(TdeltaA.list, Tdelta, length(A.orac.idx)-1, nx.vec[-1])
  
  BDiff.STF.Gns <- fitness.te(deltaTL_BDiffest.Otc$BDiff.est.stf, Tdelta - Reduce('+', mapply(function(A, B) A * B, TdeltaA.list, alpha.vec, SIMPLIFY = FALSE)))
  BDiff.ADMM.Gns <- fitness.te(deltaTL_BDiffest.Otc$BDiff.est.admm, Tdelta - Reduce('+', mapply(function(A, B) A * B, TdeltaA.list, alpha.vec, SIMPLIFY = FALSE)))
  lam1 <- deltaTL_BDiffest.Otc$lam1
  rm(Delta.list, TDeltaA.list, SigmaX.list, SigmaY.list,deltaTL_BDiffest.Otc) # 删除部分obj，以释放内存
  
  lam2_stf.list <- lam2_admm.list <- delta.TL.admm <- delta.TL.stf <- list()
  for (j in 1:(ratio.max*Cents+1)) {
    lam2_stf.list[[j]] <- deltaTL.outcome.mtd[[1]][[j]]$lam2
    lam2_admm.list[[j]] <- deltaTL.outcome.mtd[[2]][[j]]$lam2
    delta.TL.stf[[j]] <- deltaTL.outcome.mtd[[1]][[j]]$delta
    delta.TL.admm[[j]] <- deltaTL.outcome.mtd[[2]][[j]]$delta
  }
  stf.TL.Gns <- Fitness.Est.lam2list(delta.TL.stf, Tdelta, lam2_stf.list)
  admm.TL.Gns <- Fitness.Est.lam2list(delta.TL.admm, Tdelta, lam2_admm.list)
  
  
  ###---------------------------- Dtl.re需要单独处理 -----------------------------###
  # Dtl.re.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[3]]$delta.dtl.re.list, Tdelta, deltaTL.outcome.mtd[[3]]$nlambda.list)
  
  Dtl_sigma_wgt.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[4]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[4]]$lam2.list)
  
  cat(paste("这是p=",p,"的第", i,"次实验\n"), file = "parallel_log_Dim.txt", append = TRUE)
  list(
    has_oracle = TRUE,  # 标志是否有Oracle集
    BDiff.STF.Gns = BDiff.STF.Gns,
    BDiff.ADMM.Gns = BDiff.ADMM.Gns,
    stf.TL.Gns = stf.TL.Gns, 
    admm.TL.Gns = admm.TL.Gns, 
    Dtl_re.Gns = Dtl.re.Gns,
    Dtl_sigma_wgt.Gns = Dtl_sigma_wgt.Gns,
    DiffNet_Dts.Gns = DiffNet_Dts.Gns,
    DisRate.df = DisRate.df,
    lam1 = lam1
  )
}

ROC_PR_Paints <- function(Mtd_Combined_File, selected_sheets, output_dir = getwd(), ROC_PR_Otc_File) {
  # 设置工作目录
  setwd(output_dir)
  
  # 设置绘图所需的颜色、形状、大小
  colors <- c("red", "green", "purple", "orange", "blue")
  legend_labels <- c('STF', 'ADMM', 'Dtl.re', 'Dtl.Sig_wgt', 'Dtrace')
  shapes <- c(16, 17, 18, 19, 15)
  size <- 1.5  # 点的大小
  
  roc_data <- pr_data <- list()
  
  # 遍历每个选定的sheet，读取数据并保存TPR、FPR和Precision，并加入`sheet`列
  for (i in seq_along(selected_sheets)) {
    sheet <- as.integer(selected_sheets[i])
    data <- read_excel(Mtd_Combined_File, sheet = sheet)
    data <- na.omit(data)  # 移除缺失值
    data <- data[complete.cases(data), ]  # 保留完整的数据行
    
    # 将 sheet 转换为指定的标签
    data$sheet <- factor(legend_labels[i], levels = legend_labels)  # 使用传入的标签顺序
    
    roc_data[[legend_labels[i]]] <- data[, c("Avg_FPR", "Avg_TPR", "sheet")]
    pr_data[[legend_labels[i]]] <- data[, c("Avg_TPR", "Avg_Precision", "sheet")]
  }
  
  # 将所有ROC数据组合到一个数据框中
  roc_data_combined <- do.call(rbind, roc_data)
  
  ### 绘制ROC曲线 ###
  roc_plot <- ggplot(roc_data_combined, aes(x = Avg_FPR, y = Avg_TPR, color = sheet)) +
    geom_line() +
    geom_point(aes(shape = sheet), size = size) +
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
  
  print(roc_plot)
  # 保存ROC曲线
  ggsave(filename = paste0("ROC_", ROC_PR_Otc_File), plot = roc_plot, width = 8, height = 6)
  
  
  
  
  # 将所有ROC数据组合到一个数据框中
  pr_data_combined <- do.call(rbind, pr_data)
  
  ### 绘制PR曲线 ###
  pr_plot <- ggplot(pr_data_combined, aes(x = Avg_TPR, y = Avg_Precision, color = sheet)) +
    geom_line() +
    geom_point(aes(shape = sheet), size = size) +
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
  
  
  print(pr_plot) 
  ggsave(filename = paste0("PR_", ROC_PR_Otc_File), plot = pr_plot, width = 8, height = 6)
  }

Parallel_Otc_Combined <- function(K,p,n.vec,lam2.inuse, Start, Times){
  
  result_list <- foreach(i = Start:Times,
                         # .combine = 'append',
                         .packages = c("ggplot2", "openxlsx", "dplyr",
                                       "MVDN", "igraph", "abind", "MASS", "Matrix", "mvtnorm", "pROC", "writexl")
  ) %dopar% {
    result <- run_parallel_simulation(i,K,p,n.vec,lam2.inuse)
  }
  
  valid_results <- Filter(function(x) x$has_oracle, result_list)  # 提取有效的结果并保存
  DisRate.df <- do.call(rbind, lapply(result_list, function(x) x$DisRate.df))
  rm(result_list)
  BDiff.STF.all.Gns <- do.call(rbind, lapply(valid_results, function(x) x$BDiff.STF.Gns))
  BDiff.ADMM.all.Gns <- do.call(rbind, lapply(valid_results, function(x) x$BDiff.ADMM.Gns))
  
  lam1 <- valid_results[[1]]$lam1     # 将lam1作为一个常数列，添加到BDiff.STF.Gns的第一列
  BDiff.STF.all.Gns <- cbind(lam1 = lam1, BDiff.STF.all.Gns)
  BDiff.ADMM.all.Gns <- cbind(lam1 = lam1, BDiff.ADMM.all.Gns)
  
  stf.TL.Gns <- do.call(rbind, lapply(valid_results, function(x) x$stf.TL.Gns))
  admm.TL.Gns <- do.call(rbind, lapply(valid_results, function(x) x$admm.TL.Gns))
  
  Dtl_re.Gns <- do.call(rbind, lapply(valid_results, function(x) x$Dtl_re.Gns))
  Dtl_sigma_wgt.Gns <- do.call(rbind, lapply(valid_results, function(x) x$Dtl_sigma_wgt.Gns))
  
  DiffNet_Dts.all.Gns <- do.call(rbind, lapply(valid_results, function(x) x$DiffNet_Dts.Gns))
  DiffNet_Dts.all.Gns <- DiffNet_Dts.all.Gns[order(DiffNet_Dts.all.Gns$Lam2), ]
  
  timestamp <- format(Sys.time(), "%m%d_%H%M")
  output_file_name <- paste0("Once_Mtds_p=", p, "_Times=", Times - Start + 1 , "_nT=", n.vec[1], "_nS=", n.vec[2], "_", timestamp)
  Mtd_Combined_File <- paste0(output_file_name, ".xlsx")
  Combine_All_Results(BDiff.STF.all.Gns, BDiff.ADMM.all.Gns, stf.TL.Gns, admm.TL.Gns, Dtl_re.Gns, Dtl_sigma_wgt.Gns, DiffNet_Dts.all.Gns, DisRate.df, Mtd_Combined_File)
  
  print("Combine_All_Results没有问题")
  rm(valid_results, BDiff.STF.all.Gns,  BDiff.ADMM.all.Gns,stf.TL.Gns, admm.TL.Gns,
     Dtl_re.Gns, Dtl_sigma_wgt.Gns,DiffNet_Dts.all.Gns, DisRate.df)
  ###---------------------------- ROC&PR_Area -----------------------------###
  print("现在开始画ROC曲线")
  ROC_PR_Otc_File  <- paste0(output_file_name, ".png")
  ROC_PR_Paints(Mtd_Combined_File, c(2,3,4,5,6), output_dir = getwd(), ROC_PR_Otc_File)
}




###---------------------------- Crunch_Area -----------------------------###

numCores <- detectCores() - 1
cl <- makeCluster(numCores)
registerDoParallel(cl)
clusterExport(cl, varlist = c("run_parallel_simulation"))  ##显式将定义在主空间的函数传到子空间中
Start <- 486
Times <- 500

K <- 10   # 修改K时，主空间和分空间都需要变更


n.vec <- c(200, rep(400, K))   # nx <- ny <- 100
# n.vec <- c(400, rep(800, K))  # nx <- ny <- 200
# n.vec <- c(600, rep(1200, K))  # nx <- ny <- 200
# n.vec <- c(1000, rep(2000, K)) # nx <- ny <- 500

lam2.inuse <- 0.08


StartTime <- Sys.time(); 

    ###--------------- p Differs -----------------###
Parallel_Otc_Combined (K,p=20,n.vec,lam2.inuse, Start, Times)   # p = 20
# Parallel_Otc_Combined (K,p=100,n.vec,lam2.inuse, Start, Times)   # p = 100
# Parallel_Otc_Combined (K,p=200,n.vec,lam2.inuse, Start, Times)   # p = 200
# Parallel_Otc_Combined (K,p=500,n.vec,lam2.inuse, Start, Times)   # p = 500
# Parallel_Otc_Combined (K,p=1000,n.vec,lam2.inuse, Start, Times)                 # p = 1000

EndTime <- Sys.time()
Progress_Time <- EndTime - StartTime
print(Progress_Time)

on.exit(stopCluster(cl))

rm(list = ls())
gc()





##---------------------------- Notes_Area -----------------------------###


# cat(paste("p=",p,"的第", i,"次实验已结束\n"), file = "parallel_log.txt", append = TRUE)