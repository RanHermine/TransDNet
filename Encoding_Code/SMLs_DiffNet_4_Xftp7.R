# 2024-08-23周五
# 吴尘染_金融研究院_应用统计

# Circle_To be improved
# 1. 如何确定多个Δ.auix中与Δ0.hat相近的标准？__Done
# 2. 对于近的，即设置为A.orac集，怎么处理？__或许处理好了Oracle，能提高TDR
# 3. 生成横跨整个坐标轴的ROC曲线，不同λ2.inuse的取值，多次循环的结果全部rbind一起，最后STF和ADMM合并画一个ROC
# 4. 制成和Dtrace_paper一样的图表

{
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
  # setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Outcome_Output')
  setwd('/home/chenran/Outcome_Output')
  source('/home/chenran/Source_Code/Initial.DiffNet.R')
  source('/home/chenran/Source_Code/Dtrace_Functions_revised.R')
  source('/home/chenran/Source_Code/Validation_DiffNet_TL.R')
  source('/home/chenran/Source_Code/DiffNet_STF_ADMM.R')
  source('/home/chenran/Source_Code/DiffNet_Solu_3rd_4th_DTL.R')
  source('/home/chenran/Source_Code/DiffNet_Gen_4mtds_Big_Loop.R')
  source('/home/chenran/Source_Code/DiffNet.GGM.trans_rewrite.R')
  source('/home/chenran/Source_Code/Validation_DiffNet_TL.R')
  source('/home/chenran/Source_Code/graph.generate.R')
}


###---------------------------- 函数区 -----------------------------###

run_parallel_simulation <- function(i,K,p,n.vec,lam2.inuse) {
  # cat("这是第", i, "次实验\n")
  # cat(paste("这是第", i, "次实验\n"), file = "parallel_log.txt", append = TRUE)
  if(TRUE){
    setwd('/home/chenran/Outcome_Output')
    source('/home/chenran/Source_Code/Initial.DiffNet.R')
    source('/home/chenran/Source_Code/Dtrace_Functions_revised.R')
    source('/home/chenran/Source_Code/Validation_DiffNet_TL.R')
    source('/home/chenran/Source_Code/DiffNet_STF_ADMM.R')
    source('/home/chenran/Source_Code/DiffNet_Solu_3rd_4th_DTL.R')
    source('/home/chenran/Source_Code/DiffNet_Gen_4mtds_Big_Loop.R')
    source('/home/chenran/Source_Code/DiffNet.GGM.trans_rewrite.R')
    source('/home/chenran/Source_Code/Validation_DiffNet_TL.R')
    source('/home/chenran/Source_Code/graph.generate.R')
  }
  if(TRUE){
    set.seed(1203)  # 保证每次产生的seed.list不变
    seed.list <- sample(1:10000000, 3000, replace = FALSE)
    rto <- 1; A.size <- 3; rho <- 1
    delta.Dtrace.Orig.list <- list()
    Cents <- 10; ratio.min <- 0.1; ratio.max <- 9.9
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
  Data.X <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.X, seed2.X, seed3.X, ntest = 100)
  X <- Data.X$X
  TThetaX <- Data.X$Theta0
  ThetaAX.list <- Data.X$ThetaA.list
  
  Data.Y <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.Y, seed2.Y, seed3.Y, ntest = 100)
  Y <- Data.Y$X
  TThetaY <- Data.Y$Theta0
  ThetaAY.list <- Data.X$ThetaA.list
  
  Tdelta <- TThetaY - TThetaX
  TdeltaA.list <- mapply(function(A, B) A - B, ThetaAY.list, ThetaAX.list, SIMPLIFY = FALSE)
  # cat(paste("这是第", i, "次实验\n"), file = "parallel_log.txt", append = TRUE)
  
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
  sorted_indices <- order(lam2_Dts_list)    # 首先获取 lam2_Dts_list 的排序索引
  lam2_Dts_list <- lam2_Dts_list[sorted_indices]    # 使用排序索引对 lam2_Dts_list 进行排序
  DiffNet_Dts.list <- DiffNet_Dts.list[sorted_indices]     # 使用相同的排序索引对 DiffNet_Dts.list 进行排序
  
  # 获得Dtrace对Target数据集的λ2.list和DiffNet.list,将其与Tdelta做比较
  DiffNet_Dts.Gns <- Fitness.Est.lam2list(DiffNet_Dts.list, Tdelta, lam2_Dts_list)
  # DiffNet_Dts.Gns <- DiffNet_Dts.Gns[complete.cases(DiffNet_Dts.Gns), ]
  
  
  delta.Dtrace.Auxi[[i]]<- Delta.list[-1]
  # Dtrace.Orig.Gns <- Fitness.Est(Delta.list[1], Tdelta, c('Dtrace.Orig'))
  
  # Dtrace.Orig.Gns <- Dtrace.Orig.Gns[complete.cases(Dtrace.Orig.Gns), ]
  # cat(paste("这是第", i, "次实验\n"), file = "parallel_log.txt", append = TRUE)
  Dis_Once <- sapply(1:K, function(k) Mat.Norms(delta.Dtrace.Auxi[[i]][[k]], Delta.list[[1]])$L1_Infi_Mat_Minus_Tmat)
  
  Norms_Dts.delta <- Mat.Norms(Delta.list[[1]])$L1_Infi_Mat
  DisRate <- Dis_Once/Norms_Dts.delta
  A.orac.idx <- which(DisRate <= rto)
  
  A.orac.idx_str <- paste(A.orac.idx, collapse = ",")
  DisRate.df <- rbind(DisRate.df, c(i, DisRate, A.orac.idx_str))  # 将 DisRate 和 A.orac.idx_str 作为新行绑定到 DisRate.df 中
  DisLen <- ncol(DisRate.df)
  colnames(DisRate.df) <- c("Times", paste0("DisRate_Auxi_Targ_", 1:K), 'Orac_Index')
  
  
  if (length(A.orac.idx) == 0) {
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
  print("已经完成TL准备工作")
  # cat(paste("这是第", i, "次实验\n"), file = "parallel_log.txt", append = TRUE)
  wgt.mtd <- 'num-diff'; nalmbda <- 20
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
  
  ###--------------------------deltaTL_BDiffest.Otc_3rd_4th未更改，未debug_08/31——-----------------------###
  Dtl.re.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[3]]$delta.dtl.re.list, Tdelta, deltaTL.outcome.mtd[[3]]$nlambda.list)
  print('Dtl.re.Gns中Δ.list计算没有问题')
  Dtl_sigma_wgt.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[4]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[4]]$lam2.list)
  print('Dtl_sigma_wg中Δ.list计算没有问题')
  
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

Parallel_Otc_Combined <- function(K,p,n.vec,lam2.inuse){
  
  valid_results  <- run_parallel_simulation(i=19,K,p,n.vec,lam2.inuse)
  
  # valid_results <- Filter(function(x) x$has_oracle, result_list)  # 提取有效的结果并保存
  if(valid_results[[1]]==FALSE){
    print(valid_results[[2]])
    print(valid_results[[3]])
    
    stop('本次实验没有Oracle集，无法迁移')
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
  
  
  DiffNet_Dts.all.Gns <- valid_results$DiffNet_Dts.Gns
  DiffNet_Dts.all.Gns <- DiffNet_Dts.all.Gns[order(DiffNet_Dts.all.Gns$Lam2), ]
  print("DiffNet_Dts.all.Gns没有问题")
  
  DisRate.df <- valid_results$DisRate.df
  # print("以上没有问题")
  
  timestamp <- format(Sys.time(), "%m%d_%H%M")
  output_file <- paste0("Once_Mtds_p=", p, "_Times=", 1, "_nT=", n.vec[1], "_nS=", n.vec[2], "_", timestamp, ".xlsx")
  
  Combine_All_Results(BDiff.STF.all.Gns, BDiff.ADMM.all.Gns, stf.TL.Gns, admm.TL.Gns, Dtl_re.Gns, Dtl_sigma_wgt.Gns, DiffNet_Dts.all.Gns, DisRate.df, output_file)
  print("Combine_All_Results没有问题")
  
  ###---------------------------- ROC&PR_Area -----------------------------###
  print("现在开始画ROC曲线")
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
}
# 
###---------------------------- Crunch_Area -----------------------------###
options(error = NULL)

K <- 6   # 修改K时，主空间和分空间都需要变更
# n.vec <- c(200, rep(400, K))   # nx <- ny <- 100
# n.vec <- c(400, rep(800, K))  # nx <- ny <- 200
n.vec <- c(1000, rep(2000, K)) # nx <- ny <- 500
lam2.inuse <- 0.06


StartTime <- Sys.time(); 
###----------------------------Once_Crunch p Differs -----------------------------###
# Parallel_Otc_Combined (K,p=20,n.vec,lam2.inuse)   # p = 20
# Parallel_Otc_Combined (K,p=100,n.vec,lam2.inuse)   # p = 100
# Parallel_Otc_Combined (K,p=200,n.vec,lam2.inuse)   # p = 100
Parallel_Otc_Combined (K,p=500,n.vec,lam2.inuse)   # p = 100
# Parallel_Otc_Combined (K,p=1000,n.vec,lam2.inuse)   # p = 100

EndTime <- Sys.time()
Progress_Time <- EndTime - StartTime
print(Progress_Time)









rm(list = ls())
gc()




###---------------------------- 在ROC和PR上注明p和λ2.bm的大小 -----------------------------###































