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
KAh_varies_parallel <- function(X_Targ_AllOrac, Y_Targ_AllOrac, Tdelta, K, A.size, Dtrace_TargOnly.gns, p, nx.vec, ny.vec, ThetaRX, ThetaRY, tuning, correlation, 
                                CDeltaA, CMNO, rho, norm1, norm2, 
                                wgt.mtd.idx, nlambda_DeltaA, L0_r, rms_sigma){
  original_dir1 <- getwd()
  folder_name <- paste0("KAh = ",A.size)
  if (!dir.exists(folder_name)) {dir.create(folder_name)}  # 创建文件夹
  setwd(folder_name)
  
  ############### Auxi_Gen ###############
  Data <- KAhVaries_DG_0227(ThetaRX, ThetaRY, K=K, A.size=A.size, nx.Auxi=nx.vec[-1], ny.Auxi=ny.vec[-1], p=p)  
  # 前面是Target_第1个，中间是Oracle，第2至(A.size+1)个，后面是NonOracle，第(A.size+2)至length(nx.vec)个
  if(A.size == K){
    X <- X_Targ_AllOrac    # 是Targ+K*Oracle数据
    Y <- Y_Targ_AllOrac
  }else{                                # 包含Targ+A.size*Oracle       # nx.vec[-1]是Auxi_vec
    X <- rbind(X_Targ_AllOrac[1:sum(nx.vec[1:(A.size+1)]),], Data$X[(sum(nx.vec[-1][1:A.size])+1):nrow(Data$X),])    # undone
    Y <- rbind(Y_Targ_AllOrac[1:sum(ny.vec[1:(A.size+1)]),], Data$Y[(sum(ny.vec[-1][1:A.size])+1):nrow(Data$Y),])
  }
  
  ######### 将Target和Auxi一同放入Dtrace中获得K+1个Δ
  # 产生Target和Auxi一共1+K个Δ矩阵，加权后作为DeltaA参与step2中的lasso
  Otc_Dtrace_Multi <- process_Dpmdtl_parallel(X, Y, nx.vec, ny.vec)
  Delta_Dtrace.list <- Otc_Dtrace_Multi$Delta.list   # 如果矩阵中存在零矩阵怎么做？undone 
  save_matrices_to_excel(Delta_Dtrace.list,'Parallel_Delta_Dtrace.list.xlsx',T)
  
  # # SigmaX.list和SigmaY.list的获取
  SigmaX.list <- Otc_Dtrace_Multi$SigmaX.list
  SigmaY.list <- Otc_Dtrace_Multi$SigmaY.list
  
  # 之前是根据|ΣA-ΣT|F来获取距离Target的远近vec
  disSigX_vector <- sapply(SigmaX.list[-1],function(x) norm(x-SigmaX.list[[1]], 'F'))
  disSigY_vector <- sapply(SigmaY.list[-1],function(x) norm(x-SigmaY.list[[1]], 'F'))
  
  # 现在是根据Dtrace_Δk的稀疏度来排序,只用修改disX_vector和disY_vector，其他程序无需修改
  # rank——> Δk-Δ0的稀疏度    
  # Δ0-Δk 先相减，再求sparsity
  # MatDifference.list <- lapply(Delta_Dtrace.list[-1], function(x) Delta_Dtrace.list[[1]]-x)
  # disY_vector <- disX_vector <- sapply(MatDifference.list, Matrix::nnzero)
  
  # 将Δk和Δ0都化为0/1矩阵后相减，根据bias的稀疏度来rank                        # 逻辑矩阵转数值矩阵（TRUE=1, FALSE=0）
  # 先将Δk/Δ0化为0/1矩阵，然后相减，求sparsity
  MatBinary.list <- lapply(Delta_Dtrace.list, function(x) {(abs(x) > 1e-3) * 1L })   # 将非零元素强制转化为1
  MatBinary.list <- lapply(MatBinary.list[-1], function(x) MatBinary.list[[1]]-x)
  disY_vector <- disX_vector <- sapply(MatBinary.list, Matrix::nnzero)
                                                 # 这里的MatBinary.list已经是OnlyAuxi
  top_idx <- order(disX_vector + disY_vector)
  cat(disX_vector,'\n')
  write(c("disX_vector+disY_vector:", disX_vector+disY_vector), file = "dis.vec.txt")
  write(c("disSigX_vector:", disSigX_vector), file = "dis.vec.txt", append = TRUE)
  write(c("disSigY_vector:", disSigY_vector), file = "dis.vec.txt", append = TRUE)
  
  
  ########OracDet三折验证 ########
  # OracleDetect三折验证：2/3のTarg数据和1个Auxi集二者的Σ加权代入Dtrace获得ΔA
  # 将TargΣX、TargΣY和ΔA分别代入到修正后的Dtrace中，获取ret
  # 以获得的DiffNet.ret.list，算min_valueloss，三次取平均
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
    CV_Auxi_lossvec <- foreach(j = 2:(K+1), .combine=c)%dopar%{
      AuxiCV_Matloss_0304(X=X, Y=Y, nx.vec=nx.vec, ny.vec=ny.vec, K =K, deltaTarg =Delta_Dtrace.list[[1]], disX_vector=disX_vector, disY_vector = disY_vector, CDeltaA=CDeltaA, CMNO=CMNO, rho=rho, j=j, correlation=correlation, 
                          tuning = tuning, norm1 = norm1, norm2 = norm2,lam2 = NULL, lambda = NULL, 
                          nlambda = 10,lambda.min.ratio = NULL,shrink=NULL,prec=0.001)
    }
    stopCluster(cl)
    setwd(original_dir)
    loss_values <- aic_val_A.list <- aic_val_TL.list <-  vector('list', K)
    print('这是str(CV_Auxi_lossvec)')
    str(CV_Auxi_lossvec)
    for(i in 1:K){
      loss_values[[i]] <- CV_Auxi_lossvec[[i]]$loss_values_Mean
      aic_val_A.list[[i]] <- CV_Auxi_lossvec[[i]]$aic_val_A_Mean
      aic_val_TL.list[[i]] <- CV_Auxi_lossvec[[i]]$aic_val_TL_Mean
    }
    OracDet_7ValLoss_df <- data.frame(do.call(rbind, loss_values))
    colnames(OracDet_7ValLoss_df) <-  c('Index',"max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'ValMean','Acc_DTest','Acc_DTarg')
    # print(OracDet_7ValLoss_df)
    write_xlsx(OracDet_7ValLoss_df, "OracDet_7ValLoss.xlsx")
    
    aic_val_A_df <- data.frame(do.call(rbind, aic_val_A.list))
    colnames(aic_val_A_df) <-  c('Index',"max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
    # cat('Oracle_Detect_aic_val_A_df:\n')
    # print(aic_val_A_df)
    write_xlsx(aic_val_A_df, "OracDet_aic_val_A.xlsx")
    
    aic_val_TL_df <- data.frame(do.call(rbind, aic_val_TL.list))
    colnames(aic_val_TL_df) <-  c('Index',"max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
    # cat('Oracle_Detect_aic_val_TL_df:\n')
    # print(aic_val_TL_df)
    write_xlsx(aic_val_TL_df, "OracDet_aic_val_TL.xlsx")
    
    # cat('p = ',p,' nx.Targ = ', nx.vec[1], ' K = ',K, ' A.size = ',A.size, 'tuning = ',tuning, '\n')
  }
  
  ################# C0Clarify_Cluster_OracleDetetct  #############
  # 找出三折交叉验证中最小值的索引，如3或者4，注意这是采用了3或者4个辅助集，且辅助集的序号还在disX_vector中
  Orac.idx <- numeric(3)
  Orac.idx[1] <- which.min(OracDet_7ValLoss_df$ValMean)
  Orac.idx[2] <- which.max(OracDet_7ValLoss_df$Acc_DTest)
  Orac.idx[3] <- which.max(OracDet_7ValLoss_df$Acc_DTarg)
  min_CV_idx <- min(Orac.idx)
  A.orac.idx <- order(disX_vector + disY_vector)[1:min_CV_idx]  # 找出前3或者4个
  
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
    writeLines(paste("disX/Y_vec 的排序是：", paste(top_idx, collapse = ", ")), con)
    close(con)
  }
  
  
  
  ########### Idx_Differs ΔTLNearDeltaA_Est: All_Data & OracDetect_Data & TrueOrac_Data #############
  ##### !!!分OracIdx=NULL or Not 两种情况#######
  
  if(T){
    AllIdx <- c(1:(K+1));  TrueOrac_idx <- c(1:(A.size+1))
    index_list <- list(AllIdx, AllIdx, A.orac.idx, TrueOrac_idx, TrueOrac_idx)
    label_list <- c( "AllPooled_Dtrace", "AllData_NearA", "OracDetNearA", "OracNearA", "Orac+Targ_Dtrace")

    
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
    Otc_AllwithOrac <- foreach(j = 1:length(index_list), .combine =c)%dopar%{
      ###Step_1st 选择DeltaA_Est,需要更改λ的方位，max↓，min↓，nlambda↑，把选择不同ΔA_est而导致产生的ret都绘制一个ROC和PR_Curve
      
      if(j==1){        # j==1
        # Otc_SigmaWgt <- Delta_SigWgt(SigmaX.list=SigmaX.list[index_list[[j]]], SigmaY.list=SigmaY.list[index_list[[j]]], nx.vec=nx.vec[index_list[[j]]], ny.vec=ny.vec[index_list[[j]]],
        #                              tuning=tuning, wgt.mtd.idx=wgt.mtd.idx, rho,lambda = NULL, nlambda = 10, lambda.min.ratio = 0.04,shrink=1.5, prec=0.001, norm = norm1, CDeltaA = 2)
        
        # 将X/Y整体代入Dtrace，不加权SigmaX和SigmaY
        Otc_SigmaWgt <- Dpmdtl(X1= X, X0=Y, lambda=NULL, nlambda=10,lambda.min.ratio=NULL,
                               rho=rho,shrink=NULL,prec=0.001,
                               correlation=correlation, tuning= tuning) 
        Otc_SigmaWgt$lam2.list <- Otc_SigmaWgt$lambda
        Otc_SigmaWgt$DiffNet.ret.list <- Otc_SigmaWgt$Dpmdtl 
      }else if(j == 5){
        Otc_SigmaWgt <- Dpmdtl(X1= X_Targ_AllOrac, X0=Y_Targ_AllOrac, lambda=NULL, nlambda=10,lambda.min.ratio=NULL,
                               rho=rho,shrink=NULL,prec=0.001,
                               correlation=correlation, tuning= tuning) 
        Otc_SigmaWgt$lam2.list <- Otc_SigmaWgt$lambda
        Otc_SigmaWgt$DiffNet.ret.list <- Otc_SigmaWgt$Dpmdtl 
      }
      else{
        Otc_SigmaWgt <- Delta_SigWgt(SigmaX.list=SigmaX.list[index_list[[j]]], SigmaY.list=SigmaY.list[index_list[[j]]], nx.vec=nx.vec[index_list[[j]]], ny.vec=ny.vec[index_list[[j]]],
                                     tuning=tuning, wgt.mtd.idx=wgt.mtd.idx, rho,lambda = NULL, nlambda = nlambda_DeltaA, lambda.min.ratio = 0.04,shrink=1.5, prec=0.01, norm = norm1, CDeltaA = CDeltaA)
      }
      lam2_Sigwgt.list <- Otc_SigmaWgt$lam2.list
      DiffRet_Sigwgt <- Otc_SigmaWgt$DiffNet.ret.list
      
      Otc_DeltaNearA <- Dpmdtl_0304(SigmaX=SigmaX.list[[1]], SigmaY=SigmaY.list[[1]], nsum = nx.vec[1]+ny.vec[1],   # nsum = n1+n0
                                    lambda=NULL,nlambda=10,lambda.min.ratio=0.3,
                                    rho=rho,shrink=1.5,prec=0.005,
                                    tuning=tuning, Cmax=CMNO, DeltaA_Est=DeltaA_Est)
      
      DiffNet.ret.list <- Otc_DeltaNearA$Dpmdtl
      lam2_DiffNet <- Otc_DeltaNearA$lambda
      bias.list <- lapply(DiffNet.ret.list, function(x) x- DeltaA_Est)
      
      Norms <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
      Norm1_idx <- match(norm1, Norms)
      Norm2_idx <- match(norm2, Norms)
      DeltaTL <- DiffNet.ret.list[[Otc_DeltaNearA$opt[Norm2_idx]]]
      if(T){
        log_file <- file(paste0('正式验证阶段_norm1=',norm1 ,'_norm2=',norm2,"_logfile_", j, ".txt"), open = "a")
        writeLines(paste0('这是',label_list[j],'计算'), log_file)
        
        writeLines(paste('选取DeltaA_Est阶段,lambda='), log_file)
        writeLines(paste(as.vector(lam2_Sigwgt.list),collapse = "   "), log_file)
        
        writeLines(paste('获得的opt_Sigwgt'), log_file)
        writeLines(paste(Otc_SigmaWgt$opt,collapse = " "), log_file)
        writeLines(paste('从SigmaWeight_Dtrace中选取DeltaA_Est：', norm1, '范数'), log_file)      
        writeLines(paste('本次交叉验证计算选择的opt_Sigwgt[Norm1_idx],是', as.character(Otc_SigmaWgt$opt[Norm1_idx])), log_file)
        writeLines('--------------------', log_file)
        
        writeLines(paste('根据DeltaA_Est选取DeltaTL阶段,lambda='), log_file)
        writeLines(paste(as.vector(lam2_DiffNet),collapse = "   "), log_file)
        
        writeLines(paste('从λ|delta-deltaA_Est|运算中获得的opt_TL：'), log_file)
        writeLines(paste(Otc_DeltaNearA$opt, collapse = " "), log_file)
        writeLines(paste('从DletaA_Est中选取ΔTL：', norm2, '范数'), log_file)
        writeLines(paste('本次交叉验证计算选择的opt_TL[Norm2_idx],是', as.character(Otc_DeltaNearA$opt[Norm2_idx])), log_file)
        writeLines('------------------------------------------------------------', log_file)
        close(log_file)
      }  # 记录参数
      
      save_matrices_to_excel(list(DeltaTL, DeltaA_Est), paste0('正式验证阶段_','DeltaTL_DeltaA_Est_',j, ".xlsx"),T)
      save_matrices_to_excel(DiffNet.ret.list, paste0('正式验证阶段_','DiffNet.ret.list_',j, ".xlsx"),T)
      save_matrices_to_excel(bias.list, paste0('正式验证阶段_','bias.list_',j, ".xlsx"),T)
      return(list(list(DiffRet_Sigwgt = DiffRet_Sigwgt, lam2_Sigwgt.list = lam2_Sigwgt.list,
                  DiffNet.ret.list = DiffNet.ret.list, lam2_DiffNet = lam2_DiffNet,
                  DeltaA_Est = DeltaA_Est, DeltaTL = DiffNet.ret.list[[Otc_DeltaNearA$opt[Norm2_idx]]])))
    }
    stopCluster(cl)
    setwd(original_dir)
    
    Otc_AllDataNearA <- Otc_AllwithOrac[[1]]
    AllData_Dtrace <- Otc_AllwithOrac[[2]]   
    Otc_OracDetNearA <-  Otc_AllwithOrac[[3]]
    Otc_OracActualNearA <- Otc_AllwithOrac[[4]]
    Otc_OracActualDtrace <- Otc_AllwithOrac[[5]]
    
    AllData_Sigwgt.gns <- Fitness.Est.lam2list(AllData_Dtrace$DiffRet_Sigwgt, Tdelta, AllData_Dtrace$lam2_Sigwgt.list)
    AllData_NearA.gns <- Fitness.Est.lam2list(Otc_AllDataNearA$DiffNet.ret.list, Tdelta, Otc_AllDataNearA$lam2_DiffNet)
    Otc_OracDetΔA.gns <- Fitness.Est.lam2list(Otc_OracDetNearA$DiffRet_Sigwgt, Tdelta, Otc_OracDetNearA$lam2_Sigwgt.list)
    Otc_OracDetNearA.gns <- Fitness.Est.lam2list(Otc_OracDetNearA$DiffNet.ret.list, Tdelta, Otc_OracDetNearA$lam2_DiffNet)
    Otc_OracActualNearA.gns <- Fitness.Est.lam2list(Otc_OracActualNearA$DiffNet.ret.list, Tdelta, Otc_OracActualNearA$lam2_DiffNet)
    Otc_OracActualDtrace.gns <- Fitness.Est.lam2list(Otc_OracActualDtrace$DiffRet_Sigwgt, Tdelta, Otc_OracActualDtrace$lam2_Sigwgt.list)
    DeltaA_OracActual.gns <- Fitness.Est.lam2list(Otc_OracActualNearA$DiffRet_Sigwgt, Tdelta, Otc_OracActualNearA$lam2_Sigwgt.list)
    
    legend_DeltaAtoTL <- c("Dtrace_TargOnly", "AllPooled_Dtrace", "AllData_NearA", "OracDetNearA", "OracNearA", 'DeltaARet_OracAct', 'OracDetΔA',"Orac+Targ_Dtrace")
    DeltaAtoTL.Gns <-vector('list', length(legend_DeltaAtoTL))
    DeltaAtoTL.Gns[[1]] <- Dtrace_TargOnly.gns
    DeltaAtoTL.Gns[[2]] <- AllData_Sigwgt.gns        # AllData_Σ加权代入Dtrace获得Δ.SigWgt,也即第一步のDeltaA_Est
    DeltaAtoTL.Gns[[3]] <- AllData_NearA.gns         # AllData_Σ加权并迁移后的ΔTL_ret
    DeltaAtoTL.Gns[[4]] <- Otc_OracDetNearA.gns
    DeltaAtoTL.Gns[[5]] <- Otc_OracActualNearA.gns
    DeltaAtoTL.Gns[[6]] <- DeltaA_OracActual.gns
    DeltaAtoTL.Gns[[7]] <- Otc_OracDetΔA.gns
    DeltaAtoTL.Gns[[8]] <- Otc_OracActualDtrace.gns
    for(i in 1:length(DeltaAtoTL.Gns)){
      colnames(DeltaAtoTL.Gns[[i]])[-1] <- paste0("Avg_", colnames(DeltaAtoTL.Gns[[i]])[-1])
    }
    save_matrices_to_excel(DeltaAtoTL.Gns, file_name = paste('KAh = ', A.size ,'_DeltaAtoTL.Gns.xlsx'))
  }
  setwd(original_dir1)   # 使后面产生的ROC/PR位于主文件夹里
  save_matrices_to_excel(DeltaAtoTL.Gns, file_name = paste('KAh = ', A.size ,'_DeltaAtoTL.Gns.xlsx'))
  
  ##################### ###### ΔA_Differs_10ROC/PR_Cruve ######################################
  # 在第一步OracDet数据中DeltaA_Est_ret中选择一个DeltaA_Est，并行代入Step2，画出10/20条ROC/PR曲线(可能需要修改λ范围)
  if(T){
    DeltaA_Ret <- Otc_OracDetNearA$DiffRet_Sigwgt    # nlambda 个DeltaA
    cl <- makeCluster(length(DeltaA_Ret))
    registerDoParallel(cl)
    clusterEvalQ(cl, {
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Funcs_0227.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
      
    })
    
    DeltaTL_Gns_DiffA.list <- foreach(j = 1:length(DeltaA_Ret), .combine =c)%dopar%{
      DeltaA_Est <- DeltaA_Ret[[j]]
      Otc_DeltaNearA <- Dpmdtl_0304(SigmaX=SigmaX.list[[1]], SigmaY=SigmaY.list[[1]], nsum = nx.vec[1]+ny.vec[1],   # nsum = n1+n0
                                    lambda=NULL,nlambda=10,lambda.min.ratio=0.3,
                                    rho=rho,shrink=1.5,prec=0.005,
                                    tuning=tuning, Cmax=CMNO, DeltaA_Est=DeltaA_Est)
      
      DiffNet.ret.list <- Otc_DeltaNearA$Dpmdtl
      lam2_DiffNet <- Otc_DeltaNearA$lambda
      # 用aic准则从这个10个ΔTL.k中选出一个，作为ΔTL[[k]]
      DeltaTL_KthDeltaA <- DiffNet.ret.list [[Otc_DeltaNearA$opt[1]]]   # Dpmdtl_0304内部自动含有用aic选择Δ结果，即opt
      lambda_2nd <- lam2_DiffNet[Otc_DeltaNearA$opt[1]]
      # DeltaA.gns <- list(DeltaA.gns)     # 对于链接方式是c的parallel，必须将所有的返回变量都变为相同类型，如return (list(返回对象))
      return(list(list(deltaTL = DeltaTL_KthDeltaA, lambda_2nd = lambda_2nd)))
    }
    stopCluster(cl)
    print('DeltaTL_DiffA结束')      # 获得了10个ΔTL
    str(DeltaTL_Gns_DiffA.list)
    
    DeltaTL.list <- lambda_2nd.list <- vector('list',length(DeltaTL_Gns_DiffA.list))
    for(i in 1:length(DeltaTL_Gns_DiffA.list)){
      DeltaTL.list[[i]] <- DeltaTL_Gns_DiffA.list[[i]]$deltaTL
      lambda_2nd.list[i] <- DeltaTL_Gns_DiffA.list[[i]]$lambda_2nd
    }
    save_matrices_to_excel(DeltaTL.list, paste0('KAh = ', A.size, "ΔTL_Final.xlsx"))
    DeltaTLs.gns <- Fitness.Est.lam2list(DeltaTL.list, Tdelta, lambda_2nd.list)
    colnames(DeltaTLs.gns)[-1] <- paste0("Avg_", colnames(DeltaTLs.gns)[-1])
    DeltaAtoTL_PRAUC(DeltaAtoTL.Gns, legend_DeltaAtoTL, list(DeltaTLs.gns), paste0('KAh = ', A.size,'_A.orac.odx = ', paste(A.orac.idx[-1]-1, collapse = ""),'_withDeltaTLs'))
  }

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
    setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_0406')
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
  if(T){
    sparse_rate <- 0.4;  rho <- 1
    nx.vec <- ny.vec <- n.vec/2
    wgt.mtd <- 'num-diff'
    wgt.mtd.vec = c('num', 'num-diff') # 这是Δ加权方式
    wgt.mtd.idx <- match(wgt.mtd, wgt.mtd.vec)  # wgt.mtd是加权方式，取其索引
    correlation = T
    
    #  _最主要的还是将Mtd_MNO_Dts的λ最小值变小
    nlambda_DeltaA = 10
    
    # 如果稀疏化DeltaA，则norm1选择l1，不稀疏化DeltaA则选择max_norm
    norm1 <- 'max'; norm2 <- 'max'; CDeltaA = 4; CMNO = 7
    Norms <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
    Norm1_idx <- match(norm1, Norms); Norm2_idx <- match(norm2, Norms)
    
    timestamp <- format(Sys.time(), "%m%d_%H%M")
    output_file_name <- paste0('[[4]]num_Δ0-Δk_',tuning,'_',nlambda_DeltaA,'_', norm1,'_',CDeltaA,'_',norm2,'_',CMNO,"_p=", p, "_A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2], "_", timestamp)
    # output_file_name <- paste0(tuning,'_',nlambda_DeltaA,'_', norm1,'_',CDeltaA,'_',norm2,'_',CMNO,"_p=", p, "_A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2], "_", timestamp)
    output_dir <- file.path(getwd(), output_file_name)
    if (!dir.exists(output_dir)) {dir.create(output_dir)}
    setwd(output_dir)
    cat(output_file_name,'\n')
  }
  
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Data.Generation_0225.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Funcs_0227.R')
  
  # 产生Targe数据，Auxi数据也一并产生但是并没有用处(除了产生SigmaX.list和SigmaY.list)
  if(T){
    {# Data <- Data.Generation_0110(K, A.size, nx.vec, p, graph = "scale-free", m = 2)
      # Data <- Data.Generation_0218(K=K, A.size=A.size, nx.vec=nx.vec, ny.vec=ny.vec, p=p, type='Bdiag')
      # Data <- Data.Generation_0225(K=K, A.size=A.size, nx.vec=nx.vec, ny.vec=ny.vec, p=p)
    }  # DataGeneration_OldSchool
    
    Data <- Data.Generation_0227(K=K, A.size=K, nx.vec=nx.vec, ny.vec=ny.vec, p=p)       # 产生Targ+Oracle*K数据
    X <- Data$X; Y <- Data$Y                                                             # 这里的X和Y都是Targ+AllOracle集
    RX.list <- Data$RX.list; RY.list <- Data$RY.list  # 将真实RX和RY代入效果
    Tdelta <- Data$delta.list[[1]]
    True_loss <- value_loss(Tdelta, RX.list[[1]], RY.list[[1]])
    cat('True_loss = ', True_loss,'\n')
    
    file_name <- paste0("True_loss=", True_loss, ".txt")
    save_path <- file.path(getwd(), file_name)
    writeLines(
      text = paste("Timestamp:", Sys.time(), "\nTrue Loss:", True_loss),
      con = save_path
    )
    RandDens <- generate_dense_matrix(nrow = ncol(Tdelta), ncol = ncol(Tdelta), density = 0.8)
    
    # 产生Target和Auxi一共1+K个Δ矩阵，加权后作为DeltaA参与step2中的lasso
    Otc_Dtrace_Multi <- process_Dpmdtl_parallel(X, Y, nx.vec, ny.vec)
    Delta_Dtrace.list <- Otc_Dtrace_Multi$Delta.list   # 如果矩阵中存在零矩阵怎么做？undone 注意索引
    save_matrices_to_excel(Delta_Dtrace.list,'Parallel_Delta_Dtrace.list.xlsx',T)

    SigmaX.list <- Otc_Dtrace_Multi$SigmaX.list
    SigmaY.list <- Otc_Dtrace_Multi$SigmaY.list
    save_matrices_to_excel(SigmaX.list, 'From Dpmdtl_SigmaX.list.xlsx')
    save_matrices_to_excel(SigmaY.list, 'From Dpmdtl_SigmaY.list.xlsx')
  }
  
  # 对Target数据进行三折验证，获取mean(loss_1, loss_2, loss_3)
  # 用的是valueloss函数来计算loss而不是matloss
  # 计算单独使用Target数据所获得的loss值_以Σx和Σy作为传入参数(无需correlation)
  if(T){
    num_cores <- 4
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)     # 采用的是Dpmdtl原函数
    # loss_values.Targ <- CV_Dpmdtl.Targ_MatValueloss(X=X[1: nx.vec[1],], Y=Y[1:ny.vec[1],],tuning = tuning, correlation=correlation, 
    #                                                 norm =norm2, cl=cl,lambda=NULL, nlambda=10,lambda.min.ratio=NULL, rho=NULL,shrink=NULL,prec=0.001)
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Funcs_0227.R')
    loss_values.Targ <- TargCV_Dpmdtl_0227(X=X[1: nx.vec[1],], Y=Y[1:ny.vec[1],],tuning = tuning, correlation=correlation, 
                                           norm =norm2, cl=cl,lambda=NULL, nlambda=10,lambda.min.ratio=NULL, rho=NULL,shrink=NULL,prec=0.001)
    stopCluster(cl)
    ##################
    
    DtraceOrig_MatVal <-  loss_values.Targ[[1]]  # 是个len=8的num vec
    delta.0.hat <- loss_values.Targ$delta
    delta_Dtrace_ret <- loss_values.Targ$Dpmdtl 
    save_matrices_to_excel(delta_Dtrace_ret,  'Target_delta_Dtrace.xlsx')   # 这个是数据根据Dtrace获得的Δ.list
    lam2_Dts_list <- as.numeric(loss_values.Targ$lambda)
    
    CV_fold1 <- loss_values.Targ[[6]]  # 纯 numeric 向量
    CV_fold2 <- loss_values.Targ[[8]]
    CV_fold3 <- loss_values.Targ[[10]]
    CV_TargOnly_df <- data.frame(rbind(
      c("Original", DtraceOrig_MatVal),
      c("Fold1", CV_fold1),
      c("Fold2", CV_fold2),
      c("Fold3", CV_fold3)
    ))
    colnames(CV_TargOnly_df) <- c( 'Name',"max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'valueloss')
    
    DtraceOrig_aicval <-loss_values.Targ[[2]]  # 是个len=8的num vec
    CV_fold1_aicval <- loss_values.Targ[[7]]  # 纯 numeric 向量
    CV_fold2_aicval <- loss_values.Targ[[9]]
    CV_fold3_aicval <- loss_values.Targ[[11]]
    CV_TargOnly_aicval <- data.frame(rbind(
      c("Original", CV_fold1_aicval),
      c("Fold1", CV_fold1_aicval),
      c("Fold2", CV_fold2_aicval),
      c("Fold3", CV_fold3_aicval)
    ))
    colnames(CV_TargOnly_aicval) <- c('Name', "max", "l1", "l1_row", "spectral", "Frob", "Nuclear" )   # 
    
    print(CV_TargOnly_df)   # 这是MatVal_lossのdataframe
    print('-----------------------------')
    print(CV_TargOnly_aicval) # 这是AIC_lossのdataframe
    cat('p = ',p,' nx.Targ = ', nx.vec[1], ' K = ',K, ' norm =',norm1,' A.size = ',A.size, 'tuning = ',tuning, '\n')
    
    writexl::write_xlsx(CV_TargOnly_df, "CV_3Folds_TargOnly.xlsx")
    
    
    
    # 返回的loss_values.Targ是Targ3折后的平均值，即L0(0)
    loss_CV.Targ <- (CV_fold1+CV_fold2+CV_fold3)/3
    cat('Target 3折获得平均loss：',loss_CV.Targ,'\n')
    L0_r <- as.numeric(c(CV_fold1[length(CV_fold1)],CV_fold2[length(CV_fold2)],CV_fold3[length(CV_fold3)]))
    cat('三折验证后平均L0 = ', mean(L0_r),'\n');   cat('三折验证后平均L0 = ', mean(L0_r), '\n', file = "CV_3Folds_TargOnly.txt", append = TRUE)
    
    rms_sigma <- sqrt(sum((L0_r - loss_CV.Targ[[length(loss_CV.Targ)]])^2)/2)  # 是个vec
    print(paste("Target_CVの均方根 (RMS) 值:", rms_sigma)) ; cat("Target_CVの均方根 (RMS) 值:", rms_sigma, '\n', file = "CV_3Folds_TargOnly.txt", append = TRUE)
  }
  
  ##########  KAh_Varies ##########
  DeltaTL_DiffKAh <- vector("list", K)  
  Dtrace_TargOnly.gns <- Fitness.Est.lam2list(delta_Dtrace_ret, Tdelta, lam2_Dts_list)
  # 产生K个Oracle和NonOracle数据集
  
  ##### 串行 KAh_varies_parallel
  # 可用串行来检查问题
  if(F){
    DeltaTL_DiffKAh <- vector('list',K)
    for(KAh in 1:K){            
      cat('K = ',KAh,'\n')
      KAh_varies_parallel(X_Targ_AllOrac = X, Y_Targ_AllOrac= Y, Tdelta, K, KAh, Dtrace_TargOnly.gns, p, nx.vec, ny.vec, Data$ThetaRX.list[[1]], Data$ThetaRY.list[[1]], 
                          tuning, correlation, CDeltaA, CMNO, rho, norm1, norm2, 
                          wgt.mtd.idx, nlambda_DeltaA, L0_r, rms_sigma)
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
      KAh_varies_parallel(X_Targ_AllOrac = X, Y_Targ_AllOrac= Y, Tdelta, K, KAh, Dtrace_TargOnly.gns, p, nx.vec, ny.vec, Data$ThetaRX.list[[1]], Data$ThetaRY.list[[1]], 
                          tuning, correlation, CDeltaA, CMNO, rho, norm1, norm2, 
                          wgt.mtd.idx, nlambda_DeltaA, L0_r, rms_sigma)
    }
    stopCluster(cl)
  }
  
}

  


StartTime <- Sys.time()
print(StartTime)


options(error = NULL)
K <- 5; A.size <- 2; tuning = 'aic'; p <-100
n.vec <- c(200, rep(400, K));  

run_parallel_simulation(K, A.size, p, n.vec, tuning)




############################ Circle_Runs #########################
n.vecs <- list(c(100, rep(200, K)),c(500,1000))
p_values <- c(200,100)

for (p in p_values) {
  for (n.vec in n.vecs){    
    # run_parallel_simulation(K, A.size, p, n.vec, tuning)
  }
}

EndTime <- Sys.time()
Progress_Time <- EndTime - StartTime
print(Progress_Time)



rm(list = ls())
gc()

