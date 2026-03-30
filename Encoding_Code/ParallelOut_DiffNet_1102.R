# 2024-10-24 周四
# 吴尘染_金融研究院_应用统计


# Circle_To be improved
# 3. 生成横跨整个坐标轴的ROC曲线，不同λ2.inuse的取值，多次循环的结果全部rbind一起，最后STF和ADMM合并画一个ROC
# 4. 制成和Dtrace_paper一样的图表_要求获取多次重复实验的σ_std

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
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1220')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DataGen_1022.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.DiffNet.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_STF_ADMM.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Big_Loop.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet.GGM.trans_rewrite.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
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
    
    save_matrices_to_excel(ThetaX.list, 'ThtaX.list.xlsx')
    save_matrices_to_excel(ThetaY.list, 'ThtaY.list.xlsx')
    save_matrices_to_excel(deltaTA.list, 'delta_TA.list.xlsx')
    save_matrices_to_excel(SigmaX_DataGen.list, 'SigmaX_DataGen.list.xlsx')
    save_matrices_to_excel(SigmaY_DataGen.list, 'SigmaY_DataGen.list.xlsx')
  }  # 现有的数据产生方式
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
    save_matrices_to_excel(ThetaX.list,'ThtaX.list.xlsx')
    save_matrices_to_excel(ThetaY.list,'ThtaY.list.xlsx')
    save_matrices_to_excel(deltaTA.list,'delta_Gen.list.xlsx')
    save_matrices_to_excel(SigmaX_GenData.list,'SigmaX_GenData.list.xlsx')
    save_matrices_to_excel(SigmaY_GenData.list,'SigmaY_GenData.list.xlsx')
  } # 1015のdata_Gen_Method
  if(F) {
    Data.X <- Data.Generation.IG(K, A.size, nx.vec, p, graph = "small-world", m = 2, seed1=1312, ntest = 100)
    X <- Data.X$X
    TThetaX <- Data.X$Theta0
    ThetaAX.list <- Data.X$ThetaA.list
    
    Data.Y <- Data.Generation.HG(TThetaX,K, A.size, nx.vec, p, graph = "small-world", m = 2, seed1=19, ntest = 100)
    Y <- Data.Y$X
    TThetaY <- Data.Y$Theta0
    ThetaAY.list <- Data.Y$ThetaA.list  
    Tdelta <- TThetaY - TThetaX
    TdeltaA.list <- mapply(function(A, B) A - B, ThetaAY.list, ThetaAX.list, SIMPLIFY = FALSE)
    
    sparsity_list <- lapply(ThetaAY.list, Spars_Rate)
    sparsity_list <- unlist(sparsity_list)
    # 输出每个矩阵的稀疏度
    cat('辅助集中ThetaY稀疏比例为','\n')
    cat(unlist(sparsity_list), '\n')
    save_matrices_to_excel(ThetaAX.list,'ThtaX.list.xlsx')
    save_matrices_to_excel(ThetaAY.list,'ThtaY.list.xlsx')
    save_matrices_to_excel(TdeltaA.list,'delta_Gen.list.xlsx')
  }  # 原本的数据生成方式_1014  # 矩阵list写入xlsx
  
  SigmaX.list <- SigmaY.list <- Delta.list <- list()
  for (i in 1:(K+1)){
    startX <- if (i == 1) 1 else sum(nx.vec[1:(i-1)]) + 1
    endX <- sum(nx.vec[1:i])
    startY <- if (i == 1) 1 else sum(ny.vec[1:(i-1)]) + 1
    endY <- sum(ny.vec[1:i])
    if(correlation){
      SigmaY.list[[i]] <- cor(Y[startY:endY, ])
      SigmaX.list[[i]] <- cor(X[startX:endX, ])
    }else{
      SigmaY.list[[i]] <- cov(Y[startY:endY, ])
      SigmaX.list[[i]] <- cov(X[startX:endX, ])
    }
  }  # 将SigmaX.list 和 SigmaY.list 都传入矩阵
  
  # 计算单独使用Target数据所获得的loss值_以Σx和Σy作为传入参数(无需correlation)
  if(T){
    TargData.Otc <- Delta_Targ(SigmaY.list[[1]], SigmaX.list[[1]], nSum = 2*nx.vec[1])
    delta.0.hat <- Delta.list[[1]] <- TargData.Otc$delta
    delta_Dtrace_ret <- TargData.Otc$Dpmdtl
    lam2_Dts_list <- TargData.Otc$lambda
    Targloss <- TargData.Otc$loss  # 包含有索引1
  }  # 必须是T不能改动
  
  # 对target数据集进行三折交叉验证，获取σ^
  if(F){
    num_cores <- 3
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)
    loss_values.Targ <- CV_Dpmdtl.Targ(Y[1:ny.vec[1],], X[1: nx.vec[1],], correlation, cl)
    stopCluster(cl)
    # 返回的loss_values.Targ是Targ3折后的平均值，即L0(0)
    Targloss <- as.numeric(unlist(Targloss[-1]))  # 去掉开头索引
    rms_value <- sqrt(mean((loss_values.Targ - Targloss)^2))
    cat('Target 数据选出的Δ の loss =', Targloss,'\n')
    cat('Target 3折获得的loss：',loss_values.Targ,'\n')
    
    print(paste("differences 向量的均方根 (RMS) 值:", rms_value))
  }
  
  ###---------------------------- # 检测Oracle数据集 -----------------------------###
  # transglm
  if(F){
    num_cores <- 4
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)
    
    loss.Auxi_CV <- foreach(j = 2:(K+1), .combine=list) %dopar% {
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
      
      CV_Dpmdtl.Auxi(Y, X, delta.0.hat, ny.vec, nx.vec, wgt.mtd.idx, rho, lam2 = NULL, alpha.num, j, correlation)
    }
    stopCluster(cl)
    
    Orac_Det.flat <- flatten_list(loss.Auxi_CV)
    loss.Auxi_CV_df <- as.data.frame(do.call(rbind, Orac_Det.flat))
    colnames(loss.Auxi_CV_df) <- c('Index', 'max', 'l1', 'l1_row', 'spectral', 'Frob', 'Nuclear')
    print(loss.Auxi_CV_df)
    Targloss <- c(1,Targloss)
    loss.Auxi_CV_df <- rbind(Targloss, loss.Auxi_CV_df)
    write_xlsx(loss.Auxi_CV_df, path = "Loss_Auxi_CV_df.xlsx")
    
    cat('p = ', p, ' nx.Targ = ', nx.vec[1], ' K = ', K, ' A.size = ', A.size, '\n')
    return(list(has_oracle = FALSE,u = 11))
  }
  
  # 将单个辅助集与目标集用Mtd[[5]]来判断获得的Δ的loss.vec
  if(T){
    num_cores <- min(detectCores()-2,K)   # 单线
    # num_cores <- min(detectCores()-2, 4)    # 并行
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)
    
    loss.Orac_detect <- foreach(j = 2:(K+1), .combine=list)%dopar%{
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
      OracleDetect(SigmaX.list, SigmaY.list, delta.0.hat, nx.vec,
                   wgt.mtd.idx, rho, alpha.num, j, lam2 = NULL)
    }
    stopCluster(cl)
    
    {
      loss_flat_list <- flatten_list(loss.Orac_detect)
      loss.Orac_detect_df <- as.data.frame(do.call(rbind, loss_flat_list))
      colnames(loss.Orac_detect_df) <- c('Index', 'max', 'l1', 'l1_row', 'spectral', 'Frob', 'Nuclear')
      
      Targloss_df <- as.data.frame(t(Targloss))  # 转置向量为数据框
      colnames(Targloss_df) <- c('Index', 'max', 'l1', 'l1_row', 'spectral', 'Frob', 'Nuclear')  # 确保列名匹配
      
      print (loss.Orac_detect_df)  
      
      # 写进txt中
      loss.Orac_detect <- rbind(Targloss_df, loss.Orac_detect_df)
      write_xlsx(loss.Orac_detect, path = "loss.Orac_detect.xlsx")
      
      
    }  # 将返回后的list转化为dataframe并输出
    cat('p = ',p,' nx.Targ = ', nx.vec[1], ' K = ',K, ' A.size = ',A.size, '\n')
    
  }
  # return(list(has_oracle = FALSE,u = 11))
  
  ###------------------- C0_Test ------------------###
  # 无C0，直接对l1_Norm进行聚类
  if(T){
    # Prob:当全部是Oracle集或者无Oracle集时，kmeans仍会聚成两类
    l1_vec <- loss.Orac_detect_df[,3]    # 不包括Targ_loss作为首行
    Targloss <- as.numeric(unlist(Targloss))  # 去掉开头索引
    A.orac.idx <- c(); C0 <- 1.5
    fixed = F
    if(length(unique(l1_vec)) == 1){
      if(l1_vec[1] <= 1.5 * Targloss[3]){     # 数值相同，聚成一类，mean小
        A.orac.idx <- c(1:K)
      }else{
        A.orac.idx <- NULL
      }    # 数值相同，聚成一类，mean大
    }else{  # 聚成两类
      kmeans_result <- kmeans(l1_vec, centers = 2)
      clusters <- kmeans_result$cluster
      mean_cluster1 <- mean(l1_vec[clusters == 1])
      mean_cluster2 <- mean(l1_vec[clusters == 2])
      
      # 全为Oracle_Set
      if(max(mean_cluster1, mean_cluster2) <= 1.5 * Targloss[3] ){
        A.orac.idx <- 1:K
        fixed <- T
      } else if(min(mean_cluster1, mean_cluster2) > 1.5 * Targloss[3] ){
        A.orac.idx <- NULL
        fixed <- T
      }  # 全为Non_Oracle_Set
      if(!fixed){        # Orac + Non_Oral
        if (mean_cluster1 <= mean_cluster2  ) {
          # if(sum(l1_vec[clusters == 1] <= 1.5* Targloss[3]) >= floor(0.8*length(l1_vec[clusters == 1])))    # 看这个聚类中低于阈值的个数
          if(mean_cluster1 <= 1.5* Targloss[3])              # 只看该聚类均值是否低于阈值
          {A.orac.idx <- c(A.orac.idx,which(clusters == 1))}
        } else if (mean_cluster2 <= mean_cluster1){
          # if(sum(l1_vec[clusters == 2] <= 1.5* Targloss[3]) >= floor(0.8*length(l1_vec[clusters == 2])))
          if(mean_cluster2 <= 1.5 * Targloss[3])
          {A.orac.idx <- c(A.orac.idx,which(clusters == 2))}}  # 挑mean小的类作为Oracle集
      }
    }
    
    if(is.null(A.orac.idx)){     
      cat('A.orac.idx is NULL\n')
      # return(list(has_oracle = FALSE, A.orac.idx = A.orac.idx))
    } else{cat('第', paste(A.orac.idx),'个辅助样本可迁移！','\n')}
    }
  
  # # 原本有C0   A.orac.idx从辅助集的1开始取
  if(F){
    C0 <- 1.5
    Targloss <- as.numeric(unlist(Targloss))  # 去掉开头索引
    l1_vec <- loss.Orac_detect_df[,3]
    cat('C0*Targloss[3] is ', C0*Targloss[3],'\n')
    A.orac.idx <- c()
    for(i in seq_along(l1_vec)){
      if( l1_vec[i] <= C0*Targloss[3]){
        A.orac.idx <- c(A.orac.idx,i)
      }
    }
    cat('第', paste(A.orac.idx),'个辅助样本可迁移！','\n')
  }
  
  if(T){
    if (length(A.orac.idx) < 1 ) {
      
      return(list(has_oracle = FALSE, u = 11))  # 返回一个标志，表示没有Oracle集
    } else {
      deltaTA.list <- deltaTA.list[c(1,1+A.orac.idx)]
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
      Dtl.re.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[3]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[3]]$lam2.list)
      Dtl_sigma_wgt.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[4]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[4]]$lam2.list)
      Dtl.A2T.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[5]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[5]]$lam2.list)
      ## 整理MtdsのΔlist与λlist
      
      if(A.size == 0){
        Dtl.A2T_OraStruc.Gns <- Dtrace_TargRet
      }else{
        Dtl.A2T_OraStruc.Gns <- Fitness.Est.lam2list(deltaTL.outcome.mtd[[6]]$DiffNet.ret.list, Tdelta, deltaTL.outcome.mtd[[6]]$lam2.list)
      }
    }  
    print("已经完成Mtdの分流工作")
    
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
    setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1220')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.DiffNet.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_STF_ADMM.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Big_Loop.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet.GGM.trans_rewrite.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/graph.generate.R')
  }
  valid_results  <- run_parallel_simulation(K,A.size,p,n.vec)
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
    DiffNet_Data_Pooled.Gns <- valid_results$DiffNet_Data_Pooled.Gns
    
    output_file_name <- paste0("p=", p, ",A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2])
    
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
K <- 10; A.size <- 6


n.vec <- c(100, rep(200, K));    # nx <- ny <- 60

Parallel_Otc_Combined(K, A.size, p=20, n.vec)   # p = 100

n.vecs <- list(
  c(100, rep(200, K)),
  c(600, rep(1200, K))  # nx <- ny <- 500
)
p_values <- c(350)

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
# ①实验p和n.vec不同的情况


# ①多次重复实验p和n.vec不同的情况
