########### 改动基于ParallelOut_DiffNet_0401.R ###########
# ----------------------- To Do List -----------------------
# 2025-04-05
# 1. 在OracleDetect阶段中，将Δk与Δ0得出的Accuracy作为评价标准，取最高者对应的Oracle集。
# 规避当KAh = 1时出现的负迁移，尽量不多选/选错
# 2. 对10个ΔA，分别进行纠偏，获得10个ΔTL.k，用aic选择1个作为ΔTL[[K]]，获得ΔTL_Ret
# 要求ΔA整体估计得好，这里的ΔTL和ΔA在0/1矩阵意义上，近乎完全一致。
# 3. 获得10个ΔA，在ΔA基础上获得一个ΔTL，然后根据10个ΔTL获得loss


# 在OracleDetect阶段中，将ΔTL.k化为0/1矩阵和Δ0/Δtest相减然后求sparsity
# 要求用同一个λ对应的Δ来计算loss，都用的是Δ_4th来计算loss和Acc


###---------------------------- Funcs_Test -----------------------------###
# 每个KAh分别产生ROC/PR_Graph
# 需要将C0值归正
KAh_varies_parallel <- function(X_Targ_AllOrac, Y_Targ_AllOrac, Tdelta, K, A.size, Dtrace_TargOnly.gns, p, nx.vec, ny.vec, tuning, correlation, 
                                CDeltaA, CMNO, rho, wgt.mtd.idx, nlambda_DeltaA){
  original_dir1 <- getwd()
  folder_name <- paste0("KAh = ",A.size)
  if (!dir.exists(folder_name)) {dir.create(folder_name)}  # 创建文件夹
  setwd(folder_name)
  
  ############### Auxi_Gen ###############
  Data_KAh <- KAhVaries_DG_0410(K=K, A.size=A.size, nx.Auxi=nx.vec[-1], ny.Auxi=ny.vec[-1], p=p)  
  # 前面是Target_第1个，中间是Oracle，第2至(A.size+1)个，后面是NonOracle，第(A.size+2)至length(nx.vec)个
  if(A.size == K){
    X.list <- X_Targ_AllOrac    # 是Targ+K*Oracle数据，是个list
    Y.list <- Y_Targ_AllOrac
  }else{                                # 包含Targ+A.size*Oracle       # nx.vec[-1]是Auxi_vec
    # 取出1个Targ和A.size个Oracle集，取出K-A.size个NonOracle集
    X.list <- c(X_Targ_AllOrac[c(1:(A.size+1))],Data_KAh$X.list)   
    Y.list <- c(Y_Targ_AllOrac[c(1:(A.size+1))],Data_KAh$Y.list)
    if(length(X.list)!=(K+1)){stop(length(X.list))}
  }
  ######### 将Target和Auxi一同放入Dtrace中获得K+1个Δ 
  # 产生Target和Auxi一共1+K个Δ矩阵，加权后作为DeltaA参与step2中的lasso
  Otc_Dtrace_Multi <- process_Dpmdtl_parallel(X.list, Y.list, nx.vec, ny.vec)
  Delta_Dtrace.list <- Otc_Dtrace_Multi$Delta.list  
  save_matrices_to_excel(Delta_Dtrace.list,'Parallel_Delta_Dtrace.list.xlsx',T)
  SigmaX.list <- Otc_Dtrace_Multi$SigmaX.list   #   # # SigmaX.list和SigmaY.list的获取
  SigmaY.list <- Otc_Dtrace_Multi$SigmaY.list
  
  # 现在是根据Dtrace_Δk的稀疏度来排序,只用修改Sparsity_Diff，其他程序无需修改
  # rank——> Δk-Δ0的稀疏度    
  # Δ0-Δk 先相减，再求sparsity
  # MatDifference.list <- lapply(Delta_Dtrace.list[-1], function(x) Delta_Dtrace.list[[1]]-x)
  # Sparsity_Diff <- sapply(MatDifference.list, Matrix::nnzero)
  
  # 将Δk和Δ0都化为0/1矩阵后相减，根据bias的稀疏度来rank                        # 逻辑矩阵转数值矩阵（TRUE=1, FALSE=0）
  # 先将Δk/Δ0化为0/1矩阵，然后相减，求sparsity
  MatBinary.list <- lapply(Delta_Dtrace.list, function(x) {(abs(x) > 1e-3) * 1L })   # 将非零元素强制转化为1
  MatBinary.list <- lapply(MatBinary.list[-1], function(x) MatBinary.list[[1]]-x)
  Sparsity_Diff <- sapply(MatBinary.list, Matrix::nnzero)
  # 这里的MatBinary.list已经是OnlyAuxi
  top_idx <- order(Sparsity_Diff)
  write(c("Sparsity_Diff:",Sparsity_Diff), file = "Sparsity_Diff.txt")
  write(c("order of Sparsity_Diff:",order(Sparsity_Diff)), file = "Sparsity_Diff.txt", append = TRUE)
  
  
  ########################OracDet两折验证*3次,取平均 ########################
  # OracleDetect三折验证：1/2のTarg数据和前j-1(j∈[2,K+1])个Auxi集二者的Σ加权代入Dtrace获得ΔA
  # 将TargΣX_test、TargΣY_test和ΔA分别代入到修正后的Dtrace中，获取ret
  if(T){
    original_dir <- getwd()
    folder_name <- paste0("KAh=",A.size, "_Oracle_Detect")
    if (!dir.exists(folder_name)) {dir.create(folder_name)}  # 创建文件夹
    setwd(folder_name)
    
    num_cores <- detectCores()
    cl <- makeCluster(num_cores)
    clusterEvalQ(cl, {
      library(openxlsx)
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Funcs_0227.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
    })
    registerDoParallel(cl)        # 只看部分Oracle和NonOracle
    CV_Auxi_lossvec <- foreach(j = 1:K, .combine=c)%dopar%{
      AuxiCV_Matloss_0414(X.list=X.list, Y.list=Y.list, nx.vec=nx.vec, ny.vec=ny.vec, K =K, deltaTarg =Delta_Dtrace.list[[1]], 
                          Sparsity_Diff=Sparsity_Diff, CDeltaA=CDeltaA, CMNO=CMNO, rho=rho, j=j, correlation=correlation, 
                          tuning = tuning, lam2 = NULL, lambda = NULL, nlambda = 10,lambda.min.ratio = NULL,shrink=NULL,prec=0.001)
    }
    stopCluster(cl)
    setwd(original_dir)
    loss_values <- aic_val_A.list <- aic_val_TL.list <-  vector('list', K)
    for(i in 1:K){
      loss_values[[i]] <- CV_Auxi_lossvec[[i]]$loss_values_Mean
      aic_val_A.list[[i]] <- CV_Auxi_lossvec[[i]]$aic_val_A_Mean
      aic_val_TL.list[[i]] <- CV_Auxi_lossvec[[i]]$aic_val_TL_Mean
    }
    OracDet_7ValLoss_df <- data.frame(do.call(rbind, loss_values))
    colnames(OracDet_7ValLoss_df) <-  c('Index',"max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'ValMean')
    write_xlsx(OracDet_7ValLoss_df, "OracDet_7ValLoss.xlsx")
    
    aic_val_A_df <- data.frame(do.call(rbind, aic_val_A.list))
    colnames(aic_val_A_df) <-  c('Index',"max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
    write_xlsx(aic_val_A_df, "OracDet_aic_val_A.xlsx")
    
    aic_val_TL_df <- data.frame(do.call(rbind, aic_val_TL.list))
    colnames(aic_val_TL_df) <-  c('Index',"max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
    write_xlsx(aic_val_TL_df, "OracDet_aic_val_TL.xlsx")
    # cat('p = ',p,' nx.Targ = ', nx.vec[1], ' K = ',K, ' A.size = ',A.size, 'tuning = ',tuning, '\n')
  }
  
  ################# C0Clarify_Cluster_OracleDetetct  #############
  # 找出三折交叉验证中最小值的索引，如3或者4，注意这是采用了3或者4个辅助集，且辅助集的序号还在Sparsity_Diff中
  min_idx <- which.min(OracDet_7ValLoss_df$ValMean)
  A.orac.idx <- order(Sparsity_Diff)[1:min_idx]  # 找出前3或者4个
  
  if(is.null(A.orac.idx) | length(A.orac.idx) == 0){
    A.orac.idx <- c(1)
  }else{
    cat('第', paste(A.orac.idx),'个辅助样本可迁移！','\n') 
    A.orac.idx <- as.integer(c(1, 1+A.orac.idx))    # 此处将A.orac.idx加上了Targ集合
  }
  
  if(T){
    file_name <- paste0('KAh = ', A.size, '_OracDet = ', paste(A.orac.idx[-1]-1, collapse = ''), ".txt")
    con <- file(file_name, "w")
    writeLines(paste("可迁移的辅助集是：", paste(A.orac.idx[-1]-1, collapse = ", ")), con)
    writeLines(paste("Sparsity_Diff 的排序是：", paste(top_idx, collapse = ", ")), con)
    close(con)
  }
  
  ########### Idx_Differs ΔTLNearDeltaA_Est: All_Data & OracDetect_Data & TrueOrac_Data #############
  ##### !!!分OracIdx=NULL or Not 两种情况#######
  
  if(T){
    AllIdx <- c(1:(K+1));  TrueOrac_idx <- c(1:(A.size+1))
    index_list <- list(AllIdx, AllIdx, A.orac.idx, TrueOrac_idx, TrueOrac_idx)
    label_list <- c( "AllPooled_Dtrace", "AllData_NearA", "OracDet_NearA", "OracNearA", "OracPooled_Dtrace")
    
    original_dir <- getwd()
    folder_name <- paste0("正式验证阶段")
    if (!dir.exists(folder_name)) {dir.create(folder_name)}  # 创建文件夹
    setwd(folder_name)
    
    cl <- length(index_list) 
    cl <- makeCluster(cl)
    clusterEvalQ(cl, {
      library(openxlsx)
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Funcs_0227.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
    })
    registerDoParallel(cl)  
    AllwithOrac <- foreach(j = 1:length(index_list), .combine =c)%dopar%{
      if(j==1){
        X_AllPooled <- do.call(rbind, X.list); Y_AllPooled <- do.call(rbind, Y.list)
        Otc_AllPooled <- Dpmdtl(X1= X_AllPooled, X0=Y_AllPooled, lambda=NULL, nlambda=10,lambda.min.ratio=NULL,
                                rho=rho,shrink=NULL,prec=0.001, correlation=correlation, tuning= tuning) 
        save_matrices_to_excel(Otc_AllPooled$Dpmdtl,paste0(label_list[j],'.xlsx'),T)
        return(list(list(lambda_AllPooled = Otc_AllPooled$lambda, DeltaRet_AllPooled = Otc_AllPooled$Dpmdtl)))
      }else if(j == 5){
        X_OracPooled <- do.call(rbind, X.list[c(1:(A.size+1))]);  Y_OracPooled <- do.call(rbind, Y.list[c(1:(A.size+1))])
        Otc_OracPooled <- Dpmdtl(X1=X_OracPooled, X0=Y_OracPooled, lambda=NULL, nlambda=10,lambda.min.ratio=NULL,
                                 rho=rho,shrink=NULL,prec=0.001, correlation=correlation, tuning= tuning) 
        save_matrices_to_excel(Otc_OracPooled$Dpmdtl,paste(label_list[j],'.xlsx'))
        return(list(list(lambda_OracPooled = Otc_OracPooled$lambda, DeltaRet_OracPooled = Otc_OracPooled$Dpmdtl)))
      } 
      else{
        Otc_SigmaWgt <- Delta_SigWgt(SigmaX.list=SigmaX.list[index_list[[j]]], SigmaY.list=SigmaY.list[index_list[[j]]], nx.vec=nx.vec[index_list[[j]]], ny.vec=ny.vec[index_list[[j]]],
                                     tuning=tuning, wgt.mtd.idx=wgt.mtd.idx, rho,lambda = NULL, nlambda = nlambda_DeltaA, lambda.min.ratio = 0.04,shrink=1.5, prec=0.01, CDeltaA = CDeltaA)
        DeltaA_Ret <- Otc_SigmaWgt$DiffNet.ret.list
        lambdaA_Ret <- Otc_SigmaWgt$lam2.list
        
        if(T){
          log_file <- file(paste0('正式验证阶段logfile_', j, ".txt"), open = "a")
          writeLines('Delta_SigWgt已结束，DeltaA_Ret已结束', log_file)
          writeLines('--------------------', log_file)
          close(log_file)
        } # 记录参数
        
        DeltaTL.list <- lambdaTL.list <- vector('list',length(DeltaA_Ret))
        for(i in 1:length(DeltaA_Ret)){
          DeltaA_Est <- DeltaA_Ret[[i]]
          Otc_DeltaNearA <- Dpmdtl_0304(SigmaX=SigmaX.list[[1]], SigmaY=SigmaY.list[[1]], nsum = nx.vec[1]+ny.vec[1],   # nsum = n1+n0
                                        lambda=NULL,nlambda=5,lambda.min.ratio=0.3, rho=rho,shrink=1.5,prec=0.005,
                                        tuning=tuning, Cmax=CMNO, DeltaA_Est=DeltaA_Est)
          DeltaTL.list[[i]] <- Otc_DeltaNearA$Dpmdtl[[Otc_DeltaNearA$opt[1]]]   #以max范数选一个ΔA附近的Δ,不固定选取的idx
          lambdaTL.list[[i]] <- Otc_DeltaNearA$lambda[Otc_DeltaNearA$opt[1]]
        }
        bias.list <- Map(function(x, y) x - y, DeltaTL.list, DeltaA_Ret)
        
        if(T){
          log_file <- file(paste0('正式验证阶段logfile_', j, ".txt"), open = "a")
          writeLines(paste0('这是',label_list[j],'计算'), log_file)
          
          writeLines(paste('选取DeltaA_Est阶段,lambda='), log_file)
          writeLines(paste(as.vector(lambdaA_Ret),collapse = "   "), log_file)
          
          writeLines('--------------------', log_file)
          
          writeLines(paste('根据DeltaA_Est选取DeltaTL阶段,lambda='), log_file)
          writeLines(paste(as.vector(lambdaTL.list),collapse = "   "), log_file)
          writeLines('------------------------------------------------------------', log_file)
          close(log_file)
        }  # 记录参数
        
        save_matrices_to_excel(DeltaA_Ret, paste0('验证_',j,'_DeltaA_Ret_',label_list[j], ".xlsx"),T)
        save_matrices_to_excel(DeltaTL.list, paste0('验证_',j,'_DeltaTL.list_',label_list[j], ".xlsx"),T)
        save_matrices_to_excel(bias.list, paste0('验证_',j,'_bias.list_',label_list[j], ".xlsx"),T)
        return(list(list(DeltaA_Ret = DeltaA_Ret, lambdaA_Ret = lambdaA_Ret,
                         DeltaTL.list=DeltaTL.list, lambdaTL.list=lambdaTL.list)))
      }
      
    }
    stopCluster(cl)
    setwd(original_dir)
    
    AllData_Dtrace <- AllwithOrac[[1]] 
    AllDataNearA <- AllwithOrac[[2]]
    OracDet_NearA <- AllwithOrac[[3]]
    OracActual_NearA <- AllwithOrac[[4]]
    OracActualDtrace <- AllwithOrac[[5]]
    
    AllPooled_Dtrace.gns <- Fitness.Est.lam2list(AllData_Dtrace$DeltaRet_AllPooled, Tdelta, AllData_Dtrace$lambda_AllPooled)
    AllData_NearA.gns <- Fitness.Est.lam2list(AllDataNearA$DeltaTL.list, Tdelta, AllDataNearA$lambdaTL.list)
    OracDet_ΔA.gns <- Fitness.Est.lam2list(OracDet_NearA$DeltaA_Ret, Tdelta, OracDet_NearA$lambdaA_Ret)
    OracDet_NearA.gns <- Fitness.Est.lam2list(OracDet_NearA$DeltaTL.list, Tdelta, OracDet_NearA$lambdaTL.list)
    OracActual_NearA.gns <- Fitness.Est.lam2list(OracActual_NearA$DeltaTL.list, Tdelta, OracActual_NearA$lambdaTL.list)
    OracPooled_Dtrace.gns <- Fitness.Est.lam2list(OracActualDtrace$DeltaRet_OracPooled, Tdelta, OracActualDtrace$lambda_OracPooled)
    OracActual_DeltaA.gns <- Fitness.Est.lam2list(OracActual_NearA$DeltaA_Ret, Tdelta, OracActual_NearA$lambdaA_Ret)
    
    legend_DeltaAtoTL <- c("Dtrace_TargOnly", "AllPooled_Dtrace", "AllData_NearA", "OracDet_NearA", "OracActual_NearA", 'DeltaARet_OracAct', 'OracDet_ΔA',"Orac+Targ_Dtrace")
    DeltaAtoTL.Gns <-vector('list', length(legend_DeltaAtoTL))
    DeltaAtoTL.Gns[[1]] <- Dtrace_TargOnly.gns
    DeltaAtoTL.Gns[[2]] <- AllPooled_Dtrace.gns        # AllData_Σ加权代入Dtrace获得Δ.SigWgt,也即第一步のDeltaA_Est
    DeltaAtoTL.Gns[[3]] <- AllData_NearA.gns         # AllData_Σ加权并迁移后的ΔTL_ret
    DeltaAtoTL.Gns[[4]] <- OracDet_NearA.gns
    DeltaAtoTL.Gns[[5]] <- OracActual_NearA.gns
    DeltaAtoTL.Gns[[6]] <- OracActual_DeltaA.gns
    DeltaAtoTL.Gns[[7]] <- OracDet_ΔA.gns
    DeltaAtoTL.Gns[[8]] <- OracPooled_Dtrace.gns
    save_matrices_to_excel(DeltaAtoTL.Gns, file_name = paste('KAh = ', A.size ,'_DeltaAtoTL.Gns.xlsx'))
  }
  setwd(original_dir1)   # 使后面产生的ROC/PR位于主文件夹里
  save_matrices_to_excel(DeltaAtoTL.Gns, file_name = paste('KAh = ', A.size ,'_DeltaAtoTL.Gns.xlsx'))
  
  DeltaAtoTL_PRAUC(DeltaAtoTL.Gns, legend_DeltaAtoTL, list(), KAh = A.size, paste0('KAh = ', A.size,'_A.orac.odx = ', paste(A.orac.idx[-1]-1, collapse = ""),'_withDeltaTLs'))
}

################################ Main #########################
run_parallel_simulation <- function(K,A.size,p,n.vec,tuning) {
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
    library(MVDN)
    setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_0411')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DataGen_1022.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/graph.generate.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Data.Generation_0225.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Funcs_0227.R')
  }
  if(T){
    rho <- 1; correlation = T
    nx.vec <- ny.vec <- n.vec/2
    wgt.mtd <- 'num-diff'
    wgt.mtd.vec = c('num', 'num-diff') # 这是Δ加权方式
    wgt.mtd.idx <- match(wgt.mtd, wgt.mtd.vec)  # wgt.mtd是加权方式，取其索引
    
    nlambda_DeltaA = 10
    CDeltaA = 4; CMNO = 7
    # 如果稀疏化DeltaA，则norm1选择l1，不稀疏化DeltaA则选择max_norm
    # Norms <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
    
    timestamp <- format(Sys.time(), "%m%d_%H%M%S")
    output_file_name <- paste0('small-world_', CDeltaA,'_', CMNO,"_p=", p, "_nT=", n.vec[1], "_nS=", n.vec[2], "_", timestamp)
    output_dir <- file.path(getwd(), output_file_name)
    if (!dir.exists(output_dir)) {dir.create(output_dir)}
    setwd(output_dir)
    cat(output_file_name,'\n')
  }
  
  # 产生Targ+Oracle*K数据
  if(T){
    Data <- Data.Generation_0227(K=K, A.size=K, nx.vec=nx.vec, ny.vec=ny.vec, p=p)       
    X.list <- Data$X.list; Y.list <- Data$Y.list                                                             # 这里的X和Y都是Targ+AllOracle集
    Tdelta <- Data$delta.list[[1]]
    True_loss <- value_loss(Tdelta, Data$RX.list[[1]], Data$RY.list[[1]]) # 将真实RX和RY代入查看loss值
    cat('True_loss = ', True_loss,'\n')
    
    file_name <- paste0("True_loss=", True_loss, ".txt")
    save_path <- file.path(getwd(), file_name)
    writeLines(
      text = paste("Timestamp:", Sys.time(), "\nTrue Loss:", True_loss),
      con = save_path
    )
    # 产生Target和Auxi一共1+K个Δ矩阵，加权后作为DeltaA参与step2中的lasso
    Otc_Dtrace_Multi <- process_Dpmdtl_parallel(X.list, Y.list, nx.vec, ny.vec)
    delta_TargDTr_Ret <- Otc_Dtrace_Multi$Delta_Dtrace_ret   # 获取Targ数据集的Ret和Lambda
    lambda_TargDTr <- Otc_Dtrace_Multi$lambda_Dtrace
    
    Delta_Dtrace.list <- Otc_Dtrace_Multi$Delta.list   # 如果矩阵中存在零矩阵怎么做？undone 注意索引
    save_matrices_to_excel(Delta_Dtrace.list,'Parallel_Delta_Dtrace.list.xlsx',T)
    
    SigmaX.list <- Otc_Dtrace_Multi$SigmaX.list  # 其实是相关矩阵
    SigmaY.list <- Otc_Dtrace_Multi$SigmaY.list
    save_matrices_to_excel(SigmaX.list, 'From Dpmdtl_SigmaX.list.xlsx')
    save_matrices_to_excel(SigmaY.list, 'From Dpmdtl_SigmaY.list.xlsx')
  }
  Dtrace_TargOnly.gns <- Fitness.Est.lam2list(delta_TargDTr_Ret, Tdelta, lambda_TargDTr)
  
  ##### 串行 KAh_varies_parallel
  # 可用串行来检查问题
  if(F){
    for(KAh in 1:K){            
      cat('K = ',KAh,'\n')   # X和Y都是Targ+K*Oracle
      KAh_varies_parallel(X_Targ_AllOrac = X.list, Y_Targ_AllOrac= Y.list, Tdelta, K, KAh, Dtrace_TargOnly.gns, p, nx.vec, ny.vec, 
                          tuning, correlation, CDeltaA, CMNO, rho, wgt.mtd.idx, nlambda_DeltaA)
    }
  }
  
  #####并行 KAh_varies_parallel
  if(T){
    cl <- makeCluster(K)
    registerDoParallel(cl)
    clusterEvalQ(cl, {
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
      library(MVDN)
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Funcs_0227.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Data.Generation_0225.R')
      
    })
    registerDoParallel(cl)  
    DeltaTL_DiffKAh <- foreach(KAh = 1:K, .export = 'KAh_varies_parallel')%dopar%{
      KAh_varies_parallel(X_Targ_AllOrac = X.list, Y_Targ_AllOrac= Y.list, Tdelta, K, KAh, Dtrace_TargOnly.gns, p, nx.vec, ny.vec,
                          tuning, correlation, CDeltaA, CMNO, rho, wgt.mtd.idx, nlambda_DeltaA)
    }
    stopCluster(cl)
  }
  
}




StartTime <- Sys.time()
print(StartTime)


options(error = NULL)
K <- 5; A.size <- 2; tuning = 'aic'; p <-10
# n.vec <- c(300, rep(600, K));  
n.vec <- c(200, rep(400, K));

# run_parallel_simulation(K, A.size, p, n.vec, tuning)




############################ Circle_Runs #########################
n.vecs <- list(c(100, rep(200, K)), c(200, rep(400, K)))
p_values <- c(100,200,300)
for (p in p_values) {
  for (n.vec in n.vecs){
    run_parallel_simulation(K, A.size, p, n.vec, tuning)
  }
}


EndTime <- Sys.time()
Progress_Time <- EndTime - StartTime
print(Progress_Time)



rm(list = ls())
gc()

