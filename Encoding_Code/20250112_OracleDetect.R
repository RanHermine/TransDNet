# 取消OracleDetect的聚类，而是采用直接的Hard_Thres裁切定论；
#  如果要修改loss函数，应当如何修改？
# 当下用的DataGen方式经过修改，没有Δ部分行列取为0的情况

# 修改Oracle检测方式    --20250110
    ## 将原来的 DeltaA.MNO.Dts 函数改成在ΔA周围找ΔT的 Mtd_3rd_MNO 函数
    ## Follow Feng.Y老师的做法
        ## 将2/3Targ数据和一个辅助集数据的Σ加权后代入到Dtrace获得ΔA1，
             ### 再将2/3Targ数据的Σ和ΔA1带入到经过修改后的Dtrace，用剩余1/3的数据代入loss函数
             ### 重复三次，取平均值作为loss.k
            ## 上面说的可能有点问题，具体看冯阳老师的文章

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
  library(matrixcalc)
  library(tidyr)
  library(readxl)
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_0110')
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
    correlation = T
    
    timestamp <- format(Sys.time(), "%m%d_%H%M")
    output_file_name <- paste0("p=", p, "_A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2], "_", timestamp)
    output_dir <- file.path(getwd(), output_file_name)
    if (!dir.exists(output_dir)) {dir.create(output_dir)}
    setwd(output_dir)
    
    # 统一确定采用loss_matrix时所采用的范数
    Norm_Selected = 'max'
    Norms <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
    Norm_idx <- match(Norm_Selected, Norms)
    
    #  同意确定Dpmdtl的nlambda，即所产生的λ个数
      #  _最主要的还是将Mtd_MNO_Dts的λ最小值变小
    # nlambda = 20                               # 这个暂时没有必要
}
  
  if(T){
    current_time <- Sys.time()
    formatted_time <- format(current_time, "%OS3")  # 获取精确到毫秒的时间
    seed1 <- as.numeric(substr(gsub("\\.", "", formatted_time), nchar(formatted_time)-3, nchar(formatted_time)))
    
    Data <- Data.Generation_0110(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1)
    X <- Data$X; Y <- Data$Y
    deltaTA.list <- Data$delta.list
    Tdelta <- deltaTA.list[[1]]
    
    # SigmaX.list和SigmaY.list的获取
    TASigma_Otc <- Sigma_Count(X,Y,nx.vec,ny.vec,correlation)
    SigmaX.list <- TASigma_Otc$SigmaX.list
    SigmaY.list <- TASigma_Otc$SigmaY.list
    save_matrices_to_excel(SigmaX.list, 'From Dpmdtl_SigmaX.list.xlsx')
    save_matrices_to_excel(SigmaY.list, 'From Dpmdtl_SigmaY.list.xlsx')
  } # 1015のdata_Gen_Method
  
  
  
  ##### 这里需要修改_ 注意这里是corr，而不是cov##### 
  
  # 用的是valueloss函数来计算loss而不是matloss
  # 计算单独使用Target数据所获得的loss值_以Σx和Σy作为传入参数(无需correlation)
  if(F){
    num_cores <- 4
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)
    loss_values.Targ <- CV_Dpmdtl.Targ_Valueloss(X[1: nx.vec[1],], Y[1:ny.vec[1],], correlation, cl)
    stopCluster(cl)
    
    delta.0.hat  <- loss_values.Targ$delta
    delta_Dtrace_ret <- loss_values.Targ$Dpmdtl
    save_matrices_to_excel(delta_Dtrace_ret,  'delta_Dtrace_ret.xlsx')   # 这个是数据根据Dtrace获得的Δ.list
    lam2_Dts_list <- loss_values.Targ$lambda
    Targloss <- as.numeric(loss_values.Targ$loss_min)  # 是个常数
    loss_CV.Targ <- c(as.numeric(loss_values.Targ[[5]]), as.numeric(loss_values.Targ[[6]]), as.numeric(loss_values.Targ[[7]]))
    
    # 返回的loss_values.Targ是Targ3折后的平均值，即L0(0)
    cat('Target 数据选出的Δ の loss =', Targloss,'\n')
    cat('Target 3折获得的loss：',loss_CV.Targ,'\n')
    cat('三折验证后平均L0 = ', mean(as.numeric(loss_CV.Targ)),'\n')
    
    rms_value <- sqrt(mean((loss_CV.Targ - Targloss)^2))  # 是个vec
    print(paste("Target_CVの均方根 (RMS) 值:", rms_value))
  }
  
  
  #####
  # OracleDetect三折验证：2/3のTarg数据和1个Auxi集二者的Σ加权代入Dtrace获得ΔA
  # 将TargΣX、TargΣY和ΔA分别代入到修正后的Dtrace中，获取ret
  # 以获得的DiffNet.ret.list，算min_valueloss，三次取平均
  # num_cores <- detectCores()-2   # 单线
  if(F){
    num_cores <- 14
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)
    CV_Auxi_lossvec <- foreach(j = 7:(K+1), .combine=c)%dopar%{
      library(openxlsx)
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
      AuxiCV_Matloss(X, Y, ny.vec, nx.vec, rho,lam2 = NULL, j, correlation, norm1, norm2)
  }
    stopCluster(cl)
    str(CV_Auxi_lossvec)
  }

  
  # rm(list = ls())
  # gc()
  # stop()
  
  ######################################
  ######################################
  

  
  

  
  
  # 对Delta_Targ单独处理
  if(F){
    TargData.Otc <- Delta_Targ(SigmaY.list[[1]], SigmaX.list[[1]], nSum = 2*nx.vec[1])
    delta_Dtrace_ret <- TargData.Otc$Dpmdtl
    lam2_Dts_list <- TargData.Otc$lambda
    Targloss_SixNorm <- TargData.Otc$Targloss_SixNorm  # 包含有索引1  # undone
    Delta_SixIdx <- TargData.Otc$Delta_SixIdx
    delta.0.hat <- delta_Dtrace_ret[[Delta_SixIdx[1]]]   ####① Delta_SixIdx长度为6
    cat('Targloss_SixNorm is', Targloss_SixNorm,'\n')
  }  # 必须是T不能改动
  
  
  
  
  # 将单个辅助集与目标集用Mtd[[5]]来判断获得的Δ的loss.vec
  if(F){
    Otc_FindOracle <- Orac_Detect_Parallel(SigmaX.list, SigmaY.list, delta.0.hat, nx.vec, wgt.mtd.idx, rho, alpha.num, lam2 = NULL)
    loss.norms <-Otc_FindOracle$loss.norms
    auxi_optIdx <-Otc_FindOracle$auxi_optIdx
    DiffNet.ret.list <- Otc_FindOracle$DiffNet.ret.list
    lam2.list <- Otc_FindOracle$lam2.list
    print(loss.norms)
    print(auxi_optIdx)
    cat('p = ',p,' nx.Targ = ', nx.vec[1], ' K = ',K, ' A.size = ',A.size, '\n')
    
    Norms <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")  
    # Norm_idx <- match(norm, Norms)    # Norm_idx <- ifelse(is.na(Norm_idx),3, Norm_idx)
    l1_idx <- auxi_optIdx[, 2]   ####② [, Norm_idx+1] (第一行是索引号) #  选取L1_norm作为标准，也即opt[3]  # opt[1]是Index
    print(l1_idx)  # 范数决定，ValueLoss由此确定
    
    DeltaMNO_OraDet <- vector('list', K)
    DeltaMNO_OraDet <- lapply(seq_len(K), function(i) DiffNet.ret.list[[i]][[l1_idx[i]]])
    # 
    save_matrices_to_excel(DeltaMNO_OraDet, 'DeltaMNO_OraDet.xlsx')
    
    
    #  在max范数下，K个max范数下的Auxi_Δ已确定，获取ValueLoss
    OracDet_loss <- sapply(DeltaMNO_OraDet, function(D) value_loss(D,SigmaX.list[[1]],SigmaY.list[[1]]))
    TargVal <- value_loss(delta.0.hat, SigmaX.list[[1]], SigmaY.list[[1]])
    cat('Targ_loss(6_norms) is', paste(Targloss_SixNorm), '\n')
    cat('TargVal(ValueLoss) =',TargVal,'\n')
    
    cat('OracDet_loss =',OracDet_loss, '\n')  # 由具体某个范数选出来的idx_Δ获得的ValueLoss的Auxi_Vec
  }
  
  # loss.norms[,2]  # loss.norms是6个norm的dataframe
  
  
  
  
  ################# Oracle Detect_Revised ##################
  if(F){
  # 考虑直接对OracDet_loss进行聚类判别Oracle集  
  #  Targloss_SixNorm长度为7，第一位是索引     # 选择的Δ中，不允许有零矩阵
  #  先用l1_row试试水，到时候loss.norms[,4]需要修改
  ####③④ loss.norms[,3] 如果变范数，列数也需要变, Targloss_SixNorm[3]也需要变
  
  # Cluster_OracleDetetct  
  # A.orac.idx <- KMeans_OracDet(1.3, Targloss_SixNorm[2], loss.norms[,2], norm = 'max')
  # A.orac.idx <- KMeans_OracDet(2, TargVal, OracDet_loss, norm = 'l1')
  
  # HardEdge_OracleDetetct 
  A.orac.idx <- HardLine_OracDet(1.5, Targloss_SixNorm[2], loss.norms[,2], norm = 'Max' )
  cat('第', paste(A.orac.idx),'个辅助样本可迁移！','\n')
  
  # A.orac.idx <- HardLine_OracDet(1000, TargVal, OracDet_loss, norm = 'Max' )
  
  
  if(is.null(A.orac.idx) | length(A.orac.idx) == 0){   return(list(has_oracle = FALSE,u = 11))
  }else{cat('第', paste(A.orac.idx),'个辅助样本可迁移！','\n')  
  }
  # stop()  # 关于OracleDetect仍需优化
  }
  #################Prob Above! ##################
  #  145行的C0和Thres的设置存在问题，仍需优化

  
  
  
  
  #### 问题在于Oracle选择时和最终求Δ（在ΔA周围找一个ΔT）的方法不一致
  #  Oracle选择用的是旧有方法（在ΔT周围找ΔA）
  
  
  
  if(F){   ### 此处修改  241217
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
  
  
  
  
  
  
  ############################## #20250112# ###############################
  
  
  # 单独拎出Σ.wgt_Dtrace，和Second_ΔA—Dtrace_revised
  #  注意这里并不规范，用的一整个Targ.Σ与Auxi.Σ;
  #  而不是2/3的TargData与一个Auxi的数据
  
  A.orac.idx <- 10
  Otc_sigwgt<- delta.dtl.re.sig.wgt(SigmaX.list[c(1, A.orac.idx + 1)], SigmaY.list[c(1, A.orac.idx + 1)],
                                    n.vec[c(1, A.orac.idx + 1)], wgt.mtd.idx, rho, lam2 = NULL,nlambda = NULL, 
                                    opt_needed = FALSE, norm1 = 'l1_row')
  DeltaA_Est_ret <- Otc_sigwgt$DiffNet.ret.list
  
  DeltaA_Est <- Otc_sigwgt$DeltaA_Est
  
  Oracle_Auxi_Otc <- Mtd_3rd_MNO(SigmaX.list[[1]], SigmaY.list[[1]], DeltaA_Est, 2*nx.vec[c(1, A.orac.idx + 1)], 
                                 Orac_Detect=F, norm2 = 'l1_row')  # ########### 注意这里有做改动
  
  # 获取这六个范数值
  
  
  
  
  
  
  
  
  
  
  Oracle_Auxi.Gns <- Fitness.Est.lam2list(Oracle_Auxi_Otc$DiffNet.ret.list, Tdelta, Oracle_Auxi_Otc$lam2.list)
  
  
  
  
  stop()
  
  
  
  #########################################################################
  
  
  
  
  
  
  {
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
  # print(DeltaAtoTL.Gns[[1]])   # 获取Targ集的Dtrace结果
  PaintOtc <- paste0("p=", p, "_A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2],'.png')
  DeltaAtoTL_PRAUC(DeltaAtoTL.Gns, PaintOtc )
  
  writexl::write_xlsx(DeltaAtoTL.Gns, "Delts_Mtd_Gns.xlsx")
  }
  #################################################################################################################################
  
  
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
      alpha.vec <- dis1_infi.wgt(deltaTA.list[c(1:(A.size+1))], Tdelta, length(A.orac.idx), nx.vec[c(1, A.orac.idx+1)][-1])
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
    setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_0110')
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


############################ Real_Runs #########################

options(error = NULL)  # 禁用 recover 模式

StartTime <- Sys.time()
print(StartTime)

# options(error = NULL)
K <- 10; A.size <- 5; p <- 30
n.vec <- c(100, rep(200, K));    # nx <- ny <- 60

Parallel_Otc_Combined(K, A.size, p, n.vec)   # p = 100

# rm(list = ls())
# gc()





############################ Circle_Runs #########################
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


