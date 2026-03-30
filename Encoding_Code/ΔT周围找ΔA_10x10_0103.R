#  2024-12-28 周六 蒋震图书馆

# 将Σ.wgt获得的ret，都作为初始ΔA

if(TRUE){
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
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1229')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DataGen_1022.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.DiffNet.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
  # source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_LossF_Altered.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
  # source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Valid_Diff_LF_Altered.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_STF_ADMM.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
  # source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/dtl_LossF_Altered.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Big_Loop.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet.GGM.trans_rewrite.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/graph.generate.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/FuncTest.R')
}

# c('STF', 'ADMM', 'Dtl.re', 'Dtl.Sig_wgt','Dtl.A2T', 'Dtrace', 'Dts_Data_Pooled','Dtl.A2T_OraStruc')
###---------------------------- Funcs_Test -----------------------------###
run_parallel_simulation <- function(K,A.size,p,n.vec) {
  if(TRUE){
    sparse_rate <- 0.4
    rho <- 1; Cents <- 1; ratio.min <- 0.9; ratio.max <- 1
    stf.all.Gns <- admm.all.Gns <- Method_3rd_4th.all.Gns <- BDiff.STF.all.Gns <- BDiff.ADMM.all.Gns <- Ora_DifNet <- data.frame()
    nx.vec <- ny.vec <- n.vec/2
    wgt.mtd <- 'num-diff'
    wgt.mtd.vec = c('num', 'num-diff') # 这是Δ加权方式
    wgt.mtd.idx <- match(wgt.mtd, wgt.mtd.vec)  # wgt.mtd是加权方式，取其索引
    alpha.num <- n.vec[-1]/sum(n.vec[-1])
    correlation = F
    
    timestamp <- format(Sys.time(), "%m%d_%H%M")
    output_file_name <- paste0("p=", p, "_A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2], "_", timestamp)
    output_dir <- file.path(getwd(), output_file_name)
    if (!dir.exists(output_dir)) {dir.create(output_dir)}
    setwd(output_dir)
  }
  
  
  if(T){
    current_time <- Sys.time()
    formatted_time <- format(current_time, "%OS3")  # 获取精确到毫秒的时间
    seed1 <- as.numeric(substr(gsub("\\.", "", formatted_time), nchar(formatted_time)-3, nchar(formatted_time)))
    
    Data <- Data.Generation_1015(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1)
    X <- Data$X; Y <- Data$Y
    ThetaX.list <- Data$ThetaX.list
    ThetaY.list <- Data$ThetaY.list
    deltaTA.list <- Data$delta.list
    SigmaX_GenData.list <- Data$SigmaX.list
    SigmaY_GenData.list <- Data$SigmaY.list
    Tdelta <- deltaTA.list[[1]]
    save_matrices_to_excel(ThetaX.list,'ThetaX.list.xlsx')
    save_matrices_to_excel(ThetaY.list,'ThetaY.list.xlsx')
  } # 1015のdata_Gen_Method
  if(F){
    Data_X <- DataX.Generation.IG_1022(K, A.size, nx.vec, p, sparse_rate, graph = "scale-free", m = 2, seed1)
    X <- Data_X$X
    ThetaX.list <- Data_X$ThetaX.list
    SigmaX_DataGen.list <- Data_X$SigmaX.list
    
    Data_Y <- DataY.Generation.HG_1022(ThetaX.list[[1]], K, A.size, ny.vec, p, graph = "scale-free", m = 2, seed2)
    Y <- Data_Y$Y
    ThetaY.list <- Data_Y$ThetaY.list
    SigmaY_DataGen.list <- Data_Y$SigmaY.list
    deltaTA.list <- mapply('-',ThetaY.list, ThetaX.list, SIMPLIFY = FALSE)
    Tdelta <- deltaTA.list[[1]]
    
    ####----- -------------------------------------------------------------- ---###
    correlation = F
    ####----- 此处Δ = solve(ΣY) - solve(ΣY), 后面的Dpmdtl需要correlation = F ---###
    ####----- -------------------------------------------------------------- ---###
    Gap <- SigmaY_DataGen.list[[1]]-SigmaX_DataGen.list[[1]]
    Gap.max <- max(apply(Gap,1,sum))
    lam.Gap <- exp(seq(log(Gap.max),log(Gap.max*0.04), length=10))
    cat('Gap.max = ', Gap.max, ' | Gap.min = ', Gap.max * 0.04, '\n')
    cat(paste(lam.Gap), '\n')
    
    save_matrices_to_excel(ThetaX.list, 'ThetaX.list.xlsx')
    save_matrices_to_excel(ThetaY.list, 'ThetaY.list.xlsx')
    save_matrices_to_excel(deltaTA.list, 'delta_TA.list.xlsx')   # 这个是数据产生中的Δ
  }  # 现有的数据产生方式
  
  TADelta_Otc <- process_Dpmdtl_parallel(X, Y, nx.vec, ny.vec)
  Delta.list <- TADelta_Otc$Delta.list
  delta.0.hat <- Delta.list[[1]]
  SigmaX.list <- TADelta_Otc$SigmaX.list
  SigmaY.list <- TADelta_Otc$SigmaY.list
  
  # 保存的是计算出来Targ集与Auxi集的Delta.list和Sigma.list
  {
    save_matrices_to_excel(Delta.list,  'Delta.list.xlsx')   # 这个是数据根据Dtrace获得的Δ.list
    save_matrices_to_excel(SigmaX.list, 'SigmaX.list.xlsx')
    save_matrices_to_excel(SigmaY.list, 'SigmaY.list.xlsx')
  }
  
  if(T){
    TargData.Otc <- Delta_Targ(SigmaX.list[[1]], SigmaY.list[[1]], nSum = 2*nx.vec[1])
    delta.0.hat <- Delta.list[[1]] <- TargData.Otc$delta
    delta_Dtrace_ret <- TargData.Otc$Dpmdtl
    lam2_Dts_list <- TargData.Otc$lambda
    Targloss <- TargData.Otc$loss  # 包含有索引1
  }  # 必须是T不能改动
  
  
  if(T){   ### 此处修改  241217
    sorted_indices <- order(lam2_Dts_list)    # 首先获取 lam2_Dts_list 的排序索引
    lam2_Dts_list <- lam2_Dts_list[sorted_indices]    # 使用排序索引对 lam2_Dts_list 进行排序
    delta_Dtrace_ret <- delta_Dtrace_ret[sorted_indices]     # 使用相同的排序索引对 delta_Dtrace_ret 进行排序
    
    # 获得Dtrace对Target数据集的λ2.list和DiffNet.list,将其与Tdelta做比较
    Dtrace_TargRet <- Fitness.Est.lam2list(delta_Dtrace_ret, Tdelta, lam2_Dts_list)
    Dtrace_TargRet <- Dtrace_TargRet[complete.cases(Dtrace_TargRet), ]
    
    Dts.Data_Pooled <- DeltaA.MNO.Dts(SigmaX.list, SigmaY.list, delta.0.hat, BDiff.est.stf = NULL, nx.vec,
                                      wgt.mtd.idx, rho, lam2 = NULL)
    DiffNet_Data_Pooled.Gns <- Fitness.Est.lam2list(Dts.Data_Pooled$DiffNet.ret.list, Tdelta, Dts.Data_Pooled$lam2.list)
  }  
  
  
  
  
  ########################################################################################################################################
                   ############## Prob DownBelow! ###############
  
  A.orac.idx <- c(1:5)
  DeltaT_ret <- delta_Dtrace_ret  # 是list of matrix

    # Parallel setup
  num_cores <- 10  # Use one less core than available
  cl <- makeCluster(num_cores)    # Create a cluster
  registerDoParallel(cl)          # Register the cluster for parallel execution
  clusterExport(cl, varlist = c("SigmaX.list", "SigmaY.list", "DeltaT_ret", "nx.vec", "wgt.mtd.idx","alpha.num", "A.orac.idx"), envir = environment())
  clusterEvalQ(cl, {
    # source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_LossF_Altered.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')})
  Otc_DeltaANearEstT <- foreach(i = seq_along(DeltaT_ret)) %dopar% {
    DeltaT_Est <- DeltaT_ret[[i]]
    DeltaA.MNO.Dts(SigmaX.list[c(1, A.orac.idx + 1)], SigmaY.list[c(1, A.orac.idx + 1)], DeltaT_Est, BDiff.est.stf = NULL, nx.vec,
                   wgt.mtd.idx, rho = 1, lam2 = NULL, alpha.num, norm_idx = NULL, Orac_Detect = F )
  }
  stopCluster(cl)
  cat('这里没有问题\n')
  
                    ############## Prob Above! ###############

  DeltaAtoTL.Gns <-vector('list', 12)
  DeltaAtoTL.Gns[[1]] <- Dtrace_TargRet
  DeltaAtoTL.Gns[[2]] <- Fitness.Est.lam2list(Otc_sigwgt$DiffNet.ret.list, Tdelta, Otc_sigwgt$lam2.list)
  colnames(DeltaAtoTL.Gns[[1]])[-1] <- colnames(DeltaAtoTL.Gns[[2]])[-1] <- paste0("Avg_", colnames(DeltaAtoTL.Gns[[1]])[-1])
  
  for(i in 1:10){
    DeltaAtoTL.Gns[[i+2]] <- Fitness.Est.lam2list(Otc_DeltaANearEstT[[i]]$DiffNet.ret.list, Tdelta, Otc_DeltaANearEstT[[i]]$lam2.list)
    colnames(DeltaAtoTL.Gns[[i+2]])[-1] <- paste0("Avg_", colnames(DeltaAtoTL.Gns[[i+2]])[-1])
  }
  print(DeltaAtoTL.Gns[[1]])
  PaintOtc <- paste0("p=", p, "_A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2],'.png')
  DeltaAtoTL_PRAUC(DeltaAtoTL.Gns, PaintOtc )
  
  writexl::write_xlsx(DeltaTtoA.Gns, "Delts_Mtd_Gns.xlsx")
  stop()
  
  
  
  
  
  ###################################################################################################################################
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  A.orac.idx <- c(1:5)
  Otc_sigwgt<- delta.dtl.re.sig.wgt(SigmaX.list[c(1, A.orac.idx + 1)], SigmaY.list[c(1, A.orac.idx + 1)], n.vec[c(1, A.orac.idx + 1)], 
                                    wgt.mtd.idx, rho, lam2 = NULL,nlambda = NULL, opt_needed = FALSE)
  DeltaA_Est_ret <- Otc_sigwgt$DiffNet.ret.list
  
  # Otc_DeltaNearEstA <- vector('list', 10)
  # for(i in length(DeltaA_Est_ret)){
  #   DeltaA_Est <- DeltaA_Est_ret[[i]]
  #   Otc_DeltaNearEstA[[i]] <- Mtd_3rd_MNO(SigmaX.list[[1]], SigmaY.list[[1]], DeltaA_Est, n.vec, wgt.mtd.idx)
  # }
  
  
  # Parallel setup
  num_cores <- 10  # Use one less core than available
  cl <- makeCluster(num_cores)    # Create a cluster
  registerDoParallel(cl)          # Register the cluster for parallel execution
  clusterExport(cl, varlist = c("SigmaX.list", "SigmaY.list", "DeltaA_Est_ret", "n.vec", "wgt.mtd.idx"), envir = environment())
  clusterEvalQ(cl, {
    # source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_LossF_Altered.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')})
  Otc_DeltaNearEstA <- foreach(i = seq_along(DeltaA_Est_ret)) %dopar% {
    DeltaA_Est <- DeltaA_Est_ret[[i]]
    Mtd_3rd_MNO(SigmaX.list[[1]], SigmaY.list[[1]], DeltaA_Est, n.vec, wgt.mtd.idx)
  }
  stopCluster(cl)
  
  DeltaAtoTL.Gns <-vector('list', 12)
  DeltaAtoTL.Gns[[1]] <- Dtrace_TargRet
  DeltaAtoTL.Gns[[2]] <- Fitness.Est.lam2list(Otc_sigwgt$DiffNet.ret.list, Tdelta, Otc_sigwgt$lam2.list)
  colnames(DeltaAtoTL.Gns[[1]])[-1] <- colnames(DeltaAtoTL.Gns[[2]])[-1] <- paste0("Avg_", colnames(DeltaAtoTL.Gns[[1]])[-1])
  
  for(i in 1:10){
    DeltaAtoTL.Gns[[i+2]] <- Fitness.Est.lam2list(Otc_DeltaNearEstA[[i]]$DiffNet.ret.list, Tdelta, Otc_DeltaNearEstA[[i]]$lam2.list)
    colnames(DeltaAtoTL.Gns[[i+2]])[-1] <- paste0("Avg_", colnames(DeltaAtoTL.Gns[[i+2]])[-1])
  }
  print(DeltaAtoTL.Gns[[1]])
  PaintOtc <- paste0("p=", p, "_A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2],'.png')
  DeltaAtoTL_PRAUC(DeltaAtoTL.Gns, PaintOtc )
  
  writexl::write_xlsx(DeltaAtoTL.Gns, "Delts_Mtd_Gns.xlsx")
  stop()
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  print("已经完成TL准备工作")
  
  
  if(T){
    lam2.inuse <-max(apply(abs(Delta.list[[1]]), 2, sum)) / (log(p) * n.vec[1])  # lam1过大
    deltaTL_BDiffest.Otc <- delta.GGM.trans(Delta.list, SigmaX.list, SigmaY.list, n.vec, nx.vec,
                                            A.size, A.lambda = NULL, A.orac.idx = A.orac.idx, wgt.mtd, 
                                            method = NULL, rho = 1, lam1 = NULL, lam2 = NULL,
                                            lam2.inuse, Cents, ratio.min, ratio.max)
    deltaTL.outcome.mtd <- deltaTL_BDiffest.Otc$delta.outcome.list 
    print("已经完成Trans工作")
    
    {if (wgt.mtd == 'num') {
      alpha.vec <- n.vec[c(1, A.orac.idx+1)] / sum(n.vec[c(1, A.orac.idx+1)])
    } else {
      alpha.vec <- dis1_infi.wgt(deltaTA.list[-1], Tdelta, length(A.orac.idx), nx.vec[c(1, A.orac.idx+1)][-1])
    }  # 确定矩阵加权vec
      {
        BDiff.STF.Gns <- fitness.te(deltaTL_BDiffest.Otc$BDiff.est.stf, Tdelta - Reduce('+', mapply(function(A, B) A * B, deltaTA.list[-1], alpha.vec, SIMPLIFY = FALSE)))
        BDiff.ADMM.Gns <- fitness.te(deltaTL_BDiffest.Otc$BDiff.est.admm, Tdelta - Reduce('+', mapply(function(A, B) A * B, deltaTA.list[-1], alpha.vec, SIMPLIFY = FALSE)))
        lam1 <- deltaTL_BDiffest.Otc$lam1  
        
        lam2_stf.list <- lam2_admm.list <- delta.TL.admm <- delta.TL.stf <- list()
        for (j in 1:(ratio.max*Cents+1)) {
          lam2_stf.list[[j]] <- deltaTL.outcome.mtd[[1]][[j]]$lam2
          lam2_admm.list[[j]] <- deltaTL.outcome.mtd[[2]][[j]]$lam2
          delta.TL.stf[[j]] <- deltaTL.outcome.mtd[[1]][[j]]$delta
          delta.TL.admm[[j]] <- deltaTL.outcome.mtd[[2]][[j]]$delta
        }  # 整理STF和ADMMのΔlist与λlist
        stf.TL.Gns <- Fitness.Est.lam2list(delta.TL.stf, Tdelta, lam2_stf.list)
        admm.TL.Gns <- Fitness.Est.lam2list(delta.TL.admm, Tdelta, lam2_admm.list)
      }   # ADMM & STF
      Dtl.re.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[4]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[3]]$lam2.list)
      Dtl_sigma_wgt.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[3]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[4]]$lam2.list)
      Dtl.A2T.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[5]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[5]]$lam2.list)
      Dtl.Biasdelta.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[7]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[7]]$lam2.list)
      ## 整理MtdsのΔlist与λlist
      
      if(A.size == 0){
        Dtl.A2T_OraStruc.Gns <- Dtrace_TargRet
      }else{
        Dtl.A2T_OraStruc.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[6]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[6]]$lam2.list)
      }
    }
    print("已经完成Mtdの分流工作")
    
    {list(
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
      Dtl.Biasdelta.Gns = Dtl.Biasdelta.Gns,
      Dtl.A2T_OraStruc.Gns = Dtl.A2T_OraStruc.Gns,
      lam1 = lam1
    )}   # 函数return
  }
}




Parallel_Otc_Combined <- function(K, A.size, p, n.vec){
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
    setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1229')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.DiffNet.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_STF_ADMM.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Big_Loop.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet.GGM.trans_rewrite.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/graph.generate.R')
  }
  valid_results  <- run_parallel_simulation(K,A.size,p,n.vec)
  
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
    Dtl.Biasdelta.Gns  <- valid_results$Dtl.Biasdelta.Gns
    Dtrace_TargRet <- valid_results$Dtrace_TargRet
    DiffNet_Data_Pooled.Gns <- valid_results$DiffNet_Data_Pooled.Gns
    
    output_file_name <- paste0("p=", p, ",A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2])
    
    Mtd_Combined_File <- paste0(output_file_name, ".xlsx")
    Combine_All_Results(BDiff.STF.all.Gns, BDiff.ADMM.all.Gns, stf.TL.Gns, admm.TL.Gns, Dtl_re.Gns, Dtl_sigma_wgt.Gns, 
                        Dtl.A2T.Gns, Dtl.Biasdelta.Gns, Dtrace_TargRet, DiffNet_Data_Pooled.Gns,  Dtl.A2T_OraStruc.Gns, Mtd_Combined_File)
    print("Combine_All_Results完毕")
    ###---------------------------- ROC&PR_Paint_Area -----------------------------###
    print(paste0("绘制p=", p, "_A.size=", A.size, ",nT=", n.vec[1], ",nS=", n.vec[2], "的ROC/PR曲线"))
    ROC_PR_Otc_File  <- paste0(output_file_name, ".png")
    ROC_PR_Paints(Mtd_Combined_File, c(2,3,4,5,6,7,8,9,10), ROC_PR_Otc_File = ROC_PR_Otc_File)
  }
}

StartTime <- Sys.time()
print(StartTime)

options(error = NULL)
K <- 10; A.size <- 5


n.vec <- c(100, rep(200, K));    # nx <- ny <- 60

Parallel_Otc_Combined(K, A.size, p=20, n.vec)   # p = 100

n.vecs <- list(
  c(100, rep(200, K)),
  c(600, rep(1200, K))  # nx <- ny <- 500
)
p_values <- c(200)

for (n.vec in n.vecs) {
  for (p in p_values) {
    # Parallel_Otc_Combined(K, A.size, p, n.vec)
  }
}

EndTime <- Sys.time()
Progress_Time <- EndTime - StartTime
print(Progress_Time)


rm(list = ls())
gc()


