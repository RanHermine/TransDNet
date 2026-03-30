# 内容和ParallelOut_DiffNet_1211完全一致
# 吴尘染_金融研究院_应用统计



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
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1219')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DataGen_1022.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.DiffNet.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_LossF_Altered.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Valid_Diff_LF_Altered.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_STF_ADMM.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/dtl_LossF_Altered.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Big_Loop.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet.GGM.trans_rewrite.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/graph.generate.R')
}

# c('STF', 'ADMM', 'Dtl.re', 'Dtl.Sig_wgt','Dtl.A2T', 'Dtrace', 'Dts_Data_Pooled','Dtl.A2T_OraStruc')
###---------------------------- Funcs_Test -----------------------------###
run_parallel_simulation <- function(K,A.size,p,n.vec) {
  if(TRUE){
    set.seed(Sys.time())  # 使用当前时间作为种子
    seeds <- generate_seeds()
    cat('seeds = ',paste(seeds),'\n')
    seed1 <- seeds[1]
    seed2 <- seeds[2]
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
    Data <- Data.Generation_1015(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1 = 0619)
    X <- Data$X
    Y <- Data$Y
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
  save_matrices_to_excel(Delta.list,  'Delta.list.xlsx')   # 这个是数据根据Dtrace获得的Δ.list
  save_matrices_to_excel(SigmaX.list, 'SigmaX.list.xlsx')
  save_matrices_to_excel(SigmaY.list, 'SigmaY.list.xlsx')
  
  # A.orac.idx <- c(1:5)
  # Sig_wgt <- delta.dtl.re.sig.wgt(SigmaX.list[c(1, A.orac.idx + 1)], SigmaY.list[c(1, A.orac.idx + 1)], n.vec[c(1, A.orac.idx + 1)],
  #                                 wgt.mtd.idx, rho, lam2 = NULL,nlambda = NULL, opt_needed = FALSE)
  # return(list(has_oracle = FALSE,u = 11))
  # 
  
  # 计算单独使用Target数据所获得的loss值_以Σx和Σy作为传入参数(无需correlation)
  if(T){
    num_cores <- 4
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)
    loss_values.Targ <- CV_Dpmdtl.Targ_1106(X[1: nx.vec[1],], Y[1:ny.vec[1],], correlation, cl)
    stopCluster(cl)
    
    delta.0.hat <- Delta.list[[1]] <- loss_values.Targ$delta
    delta_Dtrace_ret <- loss_values.Targ$Dpmdtl
    lam2_Dts_list <- loss_values.Targ$lambda
    Targloss <- as.numeric(loss_values.Targ$loss_min)  # 是个常数
    loss_CV.Targ <- c(as.numeric(loss_values.Targ[[5]]), as.numeric(loss_values.Targ[[6]]), as.numeric(loss_values.Targ[[7]]))
    
    # 返回的loss_values.Targ是Targ3折后的平均值，即L0(0)
    cat('Target 数据选出的Δ の loss =', Targloss,'\n')
    cat('Target 3折获得的loss：',loss_CV.Targ,'\n')
    
    rms_value <- sqrt(mean((loss_CV.Targ - Targloss)^2))  # 是个vec
    print(paste("Target_CVの均方根 (RMS) 值:", rms_value))
  }
  
  ###------------------------- # 检测Oracle数据集 --------------------------###
  # 将单个辅助集与目标集用Mtd[[5]]来判断获得的Δ的loss.vec
  if(T){
    num_cores <- min(detectCores()-2,K)   # 单线
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)
    
    loss.Orac_detect <- foreach(j = 2:(K+1), .combine=c)%dopar%{
      library(openxlsx)  
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Valid_Diff_LF_Altered.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_LossF_Altered.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/dtl_LossF_Altered.R')
      OracleDetect(SigmaX.list, SigmaY.list, delta.0.hat, nx.vec,
                   wgt.mtd.idx, rho, j, lam2 = NULL)
    }
    stopCluster(cl)
    loss.Orac_detect_df <- data.frame(loss.Auxi = loss.Orac_detect)
    print(loss.Orac_detect_df)
    write.xlsx(loss.Orac_detect_df, file = 'loss.Orac_detect.xlsx')
    cat('p = ',p,' nx.Targ = ', nx.vec[1], ' K = ',K, ' A.size = ',A.size, '\n')
  }
  # return(list(has_oracle = FALSE,u = 11))
  
  ###------------------- C0_Test ------------------###
  # 无C0，直接对l1_Norm进行聚类
  if(T){
    # Prob:当全部是Oracle集或者无Oracle集时，kmeans仍会聚成两类
    A.orac.idx <- c(); C0 <- 0.7
    lossA_vec <- loss.Orac_detect  # 字面意义更加直观
    fixed = F
    if(length(unique(lossA_vec)) == 1){
      if(lossA_vec[1] <= C0 * Targloss){     # 数值相同，聚成一类，mean小
        A.orac.idx <- c(1:K)
      }else{
        A.orac.idx <- NULL
      }    # 数值相同，聚成一类，mean大
    }else{  # 聚成两类
      kmeans_result <- kmeans(lossA_vec, centers = 2)
      clusters <- kmeans_result$cluster
      mean_cluster1 <- mean(lossA_vec[clusters == 1])
      mean_cluster2 <- mean(lossA_vec[clusters == 2])
      
      # 全为Oracle_Set
      if(max(mean_cluster1, mean_cluster2) <= C0 * Targloss ){
        A.orac.idx <- 1:K
        fixed <- T
      } else if(min(mean_cluster1, mean_cluster2) > C0 * Targloss ){
        A.orac.idx <- NULL
        fixed <- T
      }  # 全为Non_Oracle_Set
      if(!fixed){        # Orac + Non_Oral
        if (mean_cluster1 <= mean_cluster2  ) {
          # if(sum(lossA_vec[clusters == 1] <= C0* Targloss) >= floor(0.8*length(lossA_vec[clusters == 1])))    # 看这个聚类中低于阈值的个数
          if(mean_cluster1 <= C0* Targloss)              # 只看该聚类均值是否低于阈值
          {A.orac.idx <- c(A.orac.idx,which(clusters == 1))}
        } else if (mean_cluster2 <= mean_cluster1){
          # if(sum(lossA_vec[clusters == 2] <= C0* Targloss) >= floor(0.8*length(lossA_vec[clusters == 2])))
          if(mean_cluster2 <= C0 * Targloss)
          {A.orac.idx <- c(A.orac.idx,which(clusters == 2))}}  # 挑mean小的类作为Oracle集
      }
    }
    
    if(is.null(A.orac.idx)){
      cat('A.orac.idx is NULL\n')
      # return(list(has_oracle = FALSE, A.orac.idx = A.orac.idx))
    } else{cat('第', paste(A.orac.idx),'个辅助样本可迁移！','\n')}
  }
  # # 原本有C0   A.orac.idx从辅助集的1开始取
  A.orac.idx <- c(1:5)
  
  #  Target 和 Data_pooled(Σ_Wgt_All)のdataframe操作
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
  
  print("已经完成TL准备工作")
  if(T){
    lam2.inuse <-max(apply(abs(Delta.list[[1]]), 2, sum)) / (log(p) * n.vec[1])  # lam1过大
    #  传入的都是Matrix_list,无需考虑是否correlation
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
    setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1219')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.DiffNet.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_LossF_Altered.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Valid_Diff_LF_Altered.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_STF_ADMM.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/dtl_LossF_Altered.R')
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


###---------------------------- Crunch_Area -----------------------------###
StartTime <- Sys.time()
print(StartTime)

options(error = NULL)
K <- 10; A.size <- 5

n.vec <- c(100, rep(200, K));    # nx <- ny <- 60
Parallel_Otc_Combined(K, A.size, p=150, n.vec)   # p = 100


n.vecs <- list(
  c(100, rep(200, K)),
  c(600, rep(1200, K))  # nx <- ny <- 500
)
p_values <- c(100, 200,300)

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


###----------------------------Once_Crunch p Differs -----------------------------###