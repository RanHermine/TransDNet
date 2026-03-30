KAh_varies_parallel <- function(X0_Orac, Y0_Orac, Tdelta, K, A.size, Dtrace_TargOnly.gns, p, graph, nx.vec, ny.vec, tuning, correlation, 
                                CDeltaA, CMNO, rho, wgt.mtd.idx, nlambda_DeltaA, seed1, seed2){
  
  original_dir1 <- getwd()      
  
  
  # 实时记录随机种子，用于复现
  cat("seed1=", seed1, "\nseed2=", seed2, "\n", file = "seed_record.txt", sep = "")
  
  Data_KAh <- KAhVaries_DG_0410(K=K, A.size=A.size, graph = graph, nx.Auxi=nx.vec[-1], ny.Auxi=ny.vec[-1], p=p)  
  # 前面是Target_第1个，中间是Oracle，第2至(A.size+1)个，后面是NonOracle，第(A.size+2)至length(nx.vec)个
  if(A.size == K){
    X.list <- X0_Orac    # 是Targ+K*Oracle数据，是个list
    Y.list <- Y0_Orac
  }else{                                # 包含Targ+A.size*Oracle       # nx.vec[-1]是Auxi_vec
    # 取出1个Targ和A.size个Oracle集，        # 取出K-A.size个NonOracle集
    X.list <- c(X0_Orac[c(1:(A.size+1))], Data_KAh$X.list)   
    Y.list <- c(Y0_Orac[c(1:(A.size+1))], Data_KAh$Y.list)
    if(length(X.list)!=(K+1)){stop(length(X.list))}
  }
  
  
  ##############实验ONDSA方法################
  ThetaX_Est <- FastGGM_Parallel(X.list[[1]])$precision 
  ThetaY_Est <- FastGGM_Parallel(Y.list[[1]])$precision 
  DiffEdges_ONDSA <- ONDSA(Omega = list(ThetaX_Est, ThetaY_Est), p=p, K=2, N = c(nx.vec[1], ny.vec[1]), alpha = 0.05, varname=paste0("Var", 1:p))
  DiffNet_ONDSA <- matrix(0,p,p)
  idx <- as.matrix(DiffEdges_ONDSA$differential_structures[1:2])       # 提取 node1index, node2index 两列
  DiffNet_ONDSA[idx] <- 1
  DiffNet_ONDSA[idx[, c(2,1), drop=FALSE]] <- 1
  print(DiffNet_ONDSA)
  save_matrices_to_excel(list(DiffNet_ONDSA),'DiffNet_ONDSA.xlsx')
  # return()
  
  ######### 将Target和Auxi一同放入Dtrace中获得K+1个Δ 
  # 产生Target和Auxi一共1+K个Δ矩阵，加权后作为DeltaA参与step2中的lasso
  Otc_Dtrace_Multi <- process_Dpmdtl_parallel(X.list, Y.list, nx.vec, ny.vec, tuning)
  Delta_Dtrace.list <- Otc_Dtrace_Multi$Delta.list
  save_matrices_to_excel(Delta_Dtrace.list,'Parallel_Delta_Dtrace.list.xlsx',T)
  SigmaX.list <- Otc_Dtrace_Multi$SigmaX.list   #   # # SigmaX.list和SigmaY.list的获取
  SigmaY.list <- Otc_Dtrace_Multi$SigmaY.list
  
  SigmaX.list <- round_list_mat(SigmaX.list)  # 默认保留4位小数
  SigmaY.list <- round_list_mat(SigmaY.list)
  Delta_Dtrace.list <- round_list_mat(Delta_Dtrace.list)
  
  # 将Δk和Δ0都化为0/1矩阵后相减，根据bias的稀疏度来rank                        # 逻辑矩阵转数值矩阵（TRUE=1, FALSE=0）
  # 先将Δk/Δ0化为0/1矩阵，然后相减，求sparsity
  MatBinary.list <- lapply(Delta_Dtrace.list, function(x) {(abs(x) > 1e-3) * 1L })   # 将非零元素强制转化为1
  MatBinary.list <- lapply(MatBinary.list[-1], function(x) MatBinary.list[[1]]-x)
  Sparsity_Diff <- sapply(MatBinary.list, Matrix::nnzero)   # 非零元素个数vec
  
  cat(order(Sparsity_Diff), Sparsity_Diff)
  
  # 这里的MatBinary.list是OnlyAuxi
  file_name <- paste0('KAh = ', A.size,  "_Sparsity_Seed.txt")
  con <- file(file_name, "w")
  writeLines(paste("Sparsity_Diff 的排序是：", paste(order(Sparsity_Diff), collapse = ", ")), con)
  writeLines(paste("Sparsity_Diff:", paste(Sparsity_Diff, collapse = "  ")), con)
  writeLines(paste("Seed1:",seed1,'  ',"Seed2:",seed2), con)
  close(con)
  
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
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
    })
    registerDoParallel(cl)        # 只看部分Oracle和NonOracle
    
    # 串行debug
    registerDoSEQ()           # 注册串行后端，确保foreach按顺序执行
    
    CV_Auxi_lossvec <- foreach(j = 1:K, .combine=c)%dopar%{
      set.seed(seed2)
      AuxiCV_Matloss_0522(X.list=X.list, Y.list=Y.list, nx.vec=nx.vec, ny.vec=ny.vec, K =K, deltaTarg =Delta_Dtrace.list[[1]], 
                          Sparsity_Diff=Sparsity_Diff, CDeltaA=CDeltaA, CMNO=CMNO, rho=rho, j=j, correlation=correlation, 
                          tuning = tuning, lam2 = NULL, lambda = NULL, nlambda = 10,lambda.min.ratio = NULL,shrink=NULL,prec=0.001)
    }
    stopCluster(cl)
    setwd(original_dir)
    loss_values <- vector('list', K)
    # for(i in 1:K){
    #   # loss_values[[i]] <- CV_Auxi_lossvec[[i]]$loss_values_Mean
    #   loss_values[[i]] <- CV_Auxi_lossvec[[i]]
    # }
    loss_values[1:K] <- CV_Auxi_lossvec[1:K]
    OracDet_7ValLoss_df <- data.frame(do.call(rbind, loss_values))
    colnames(OracDet_7ValLoss_df) <-  c('Index',"max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'ValMean', 'std_err')
    
    setwd(original_dir1)   # 使后面产生的ROC/PR位于主文件夹里
    # cat('p = ',p,' nx.Targ = ', nx.vec[1], ' K = ',K, ' A.size = ',A.size, 'tuning = ',tuning, '\n')
  }
  
  ################# C0Clarify_Cluster_OracleDetetct  #############
  # 找出三折交叉验证中最小值的索引，注意这是采用了前j个辅助集，且辅助集的序号还在Sparsity_Diff中
  ValMean <- OracDet_7ValLoss_df$ValMean
  min_idx <- which.min(ValMean)
  std_err <- OracDet_7ValLoss_df$std_err[min_idx]
  sigma_num <- 1
  val_range_single_std <- c(ValMean[min_idx] - sigma_num*std_err, ValMean[min_idx] + sigma_num*std_err)
  within_range_idx <- which(ValMean >= val_range_single_std[1] & ValMean <= val_range_single_std[2])
  max_within_range_idx <- ifelse(length(within_range_idx) > 0, max(within_range_idx), min_idx)
  cat('valmean_vec是', paste(ValMean, collapse = ' '), '\n')
  cat('valloss_range是', paste(val_range_single_std, collapse = ' '), '\n')
  cat('有', paste(within_range_idx, collapse = ''), '处于范围内', '\n')
  cat('前', max_within_range_idx, '个辅助样本可迁移', '\n')
  # return()
  
  
  
  # 将其改成最小valmean下一个标准误下最大的辅助idx，前idx个辅助集作为检测到的orac集
  A.orac.idx <- order(Sparsity_Diff)[1:max_within_range_idx]  # order只返回索引
  
  if(is.null(A.orac.idx) | length(A.orac.idx) == 0){
    A.orac.idx <- c(1)
  }else{
    cat('第', paste(A.orac.idx),'个辅助样本可迁移！','\n') 
    A.orac.idx <- as.integer(c(1, 1+A.orac.idx))    # 此处将A.orac.idx加上了Targ集合
  }
  
  # 主文件夹里
  setwd(original_dir1)
  max_loss <- which.max(ValMean)
  loss_mean <- mean(ValMean[order(ValMean)[1:(K-1)]])    # 偏小的4个值的平均
  if(abs(max_loss)/abs(loss_mean) > 1e3){
    vars <- ls()
    save(list = vars, file = paste0("KAh=", A.size, "_vars.RData"))
  }
  write_xlsx(OracDet_7ValLoss_df, paste("KAh=", A.size,'_A.orac.idx = ', paste(A.orac.idx[-1]-1, collapse = ""), "_OracDet_7ValLoss.xlsx"))
  file_name <- paste0('KAh = ', A.size, '_OracDet = ', paste(A.orac.idx[-1]-1, collapse = ''), ".txt")
  con <- file(file_name, "w")
  writeLines(paste("可迁移的辅助集是：", paste(A.orac.idx[-1]-1, collapse = ", ")), con)
  writeLines(paste("Sparsity_Diff 的排序是：", paste(order(Sparsity_Diff), collapse = ", ")), con)
  writeLines(paste("Sparsity_Diff:", paste(Sparsity_Diff, collapse = "  ")), con)
  writeLines(paste("Seed1:",seed1,'  ',"Seed2:",seed2), con)
  close(con)
  # return()
  
  
  
  ########### Idx_Differs ΔTLNearDeltaA_Est: All_Data & OracDetect_Data & TrueOrac_Data #############
  ##### !!!分OracIdx=NULL or Not 两种情况#######
  setwd(original_dir)
  if(T){
    AllIdx <- c(1:(K+1));  TrueOrac_idx <- c(1:(A.size+1))
    index_list <- list(AllIdx, A.orac.idx)
    label_list <- c( "AllPooled_Dtrace", "OracDet_ΔTL")
    
    original_dir <- getwd()
    folder_name <- paste0("Valid_Period_")
    if (!dir.exists(folder_name)) {dir.create(folder_name)}  # 创建文件夹
    setwd(folder_name)
    
    cl <- length(index_list)
    cl <- makeCluster(cl)
    clusterEvalQ(cl, {
      library(openxlsx)
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Funcs_0227.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
    })
    registerDoParallel(cl)
    AllwithOrac <- foreach(j = 1:length(index_list), .combine =c)%dopar%{
      # 所有数据pool后代入Dtrace
      if(j==1){
        X_AllPooled <- do.call(rbind, X.list); Y_AllPooled <- do.call(rbind, Y.list)
        Otc_AllPooled <- Dpmdtl(X1= X_AllPooled, X0=Y_AllPooled, lambda=NULL, nlambda=10,lambda.min.ratio=NULL,
                                rho=rho,shrink=NULL,prec=0.001, correlation=correlation, tuning= tuning) 
        save_matrices_to_excel(Otc_AllPooled$Dpmdtl,paste0(label_list[j],'.xlsx'),T)
        return(list(list(lambda_AllPooled = Otc_AllPooled$lambda, DeltaRet_AllPooled = Otc_AllPooled$Dpmdtl, opt = Otc_AllPooled$opt)))
      }
      else{
        wgt_otc <- Sig_Weight(SigmaX.list=SigmaX.list[index_list[[j]]], SigmaY.list=SigmaY.list[index_list[[j]]], nx.vec=nx.vec[index_list[[j]]], 
                              ny.vec=ny.vec[index_list[[j]]], wgt.mtd.idx=wgt.mtd.idx)
        SigmaX.A.wgt <- wgt_otc$SigmaX.A.wgt            # 没有和TargetΣ进行最后一步的数量加权
        SigmaY.A.wgt <- wgt_otc$SigmaY.A.wgt
        nsum <- nx.vec[index_list[[j]]]+ny.vec[index_list[[j]]]
        Otc_SigmaWgt <- Dpmdtl.revised(SigmaX=SigmaX.A.wgt, SigmaY=SigmaY.A.wgt, nsum = nsum, lambda=NULL,nlambda=10,
                                       lambda.min.ratio=0.04, rho=rho, shrink=1.5, prec=0.01, tuning=tuning, Cmax=CDeltaA) 
        DeltaA_Ret <- Otc_SigmaWgt$Dpmdtl
        lambdaA_Ret <- Otc_SigmaWgt$lambda
        
        if(T){
          log_file <- file(paste0('Valid_Period_logfile_', j, ".txt"), open = "a")
          writeLines('Delta_SigWgt已结束，DeltaA_Ret已结束', log_file)
          writeLines('--------------------', log_file)
          close(log_file)
        } # 记录参数
        
        DeltaTL.list <- lambdaTL.list <- vector('list',length(DeltaA_Ret))
        # 这里能不能再开10个线程，加快速度
        for(i in 1:length(DeltaA_Ret)){
          DeltaA_Est <- DeltaA_Ret[[i]]
          Otc_DeltaΔTL <- Dpmdtl_0304(SigmaX=SigmaX.list[[1]], SigmaY=SigmaY.list[[1]], nsum = nx.vec[1]+ny.vec[1],   # nsum = n1+n0
                                      lambda=lambdaA_Ret, nlambda=5,lambda.min.ratio=0.3, rho=rho,shrink=1.5,prec=0.005,     # 继续沿用ΔA产生的λ
                                      tuning=tuning, Cmax=CMNO, DeltaA_Est=DeltaA_Est, retname = paste(label_list[j],'_', i))
          DeltaTL.list[[i]] <- Otc_DeltaΔTL$Dpmdtl[[Otc_DeltaΔTL$opt[5]]]   #以max范数选一个ΔA附近的Δ,不固定选取的idx
          lambdaTL.list[[i]] <- Otc_DeltaΔTL$lambda[Otc_DeltaΔTL$opt[5]]
        }
        bias.list <- Map(function(x, y) x - y, DeltaTL.list, DeltaA_Ret)
        
        ValueLoss_A <- sapply(DeltaA_Ret, function(x) value_loss(x, SigmaX = SigmaX.list[[1]], SigmaY = SigmaY.list[[1]]))
        ValueLoss_TL <- sapply(DeltaTL.list, function(x) value_loss(x, SigmaX = SigmaX.list[[1]], SigmaY = SigmaY.list[[1]]))
        NormFA = sapply(DeltaA_Ret, function(x) norm(x-Tdelta, type = 'F'))
        NormFTL = sapply(DeltaTL.list, function(x) norm(x-Tdelta, type = 'F'))
        
        sign_Tdelta <- sign(Tdelta)
        sign_A <- lapply(DeltaA_Ret, function(mat) {
          mat[abs(mat) <= 1e-3] <- 0
          mat[abs(mat) > 1e-3] <- sign(mat[abs(mat) > 1e-3])
          return(mat)
        })
        
        sign_TL <- lapply(DeltaTL.list, function(mat) {
          mat[abs(mat) <= 1e-3] <- 0
          mat[abs(mat) > 1e-3] <- sign(mat[abs(mat) > 1e-3])
          return(mat)
        })
        
        
        HD_A <- sapply(sign_A, function(mat) sum(mat - sign_Tdelta == 0))
        HD_TL <- sapply(sign_TL, function(mat) sum(mat - sign_Tdelta == 0))
        if(T){
          log_file <- file(paste0('Valid_Period_logfile_', j, ".txt"), open = "a")
          writeLines(paste0('这是',label_list[j],'计算'), log_file)
          
          writeLines(paste('选取DeltaA_Est阶段,lambda='), log_file)
          writeLines(paste(as.vector(lambdaA_Ret),collapse = "   "), log_file)
          writeLines('--------------------', log_file)
          writeLines(paste('根据DeltaA_Est选取DeltaTL阶段,lambda='), log_file)
          writeLines(paste(as.vector(lambdaTL.list),collapse = "   "), log_file)
          writeLines('------------------------------------------------------------', log_file)
          writeLines(paste('获取10个ΔA,对TargΣ的ValueLoss_Norm='), log_file)     # 10个ΔA，每个ΔA周围获取5个ΔTL
          writeLines(paste(as.vector(ValueLoss_A),collapse = "   "), log_file)
          writeLines(paste('获取10个ΔTL,对TargΣ的ValueLoss_Norm='), log_file)     # 10个ΔA，每个ΔA周围获取5个ΔTL
          writeLines(paste(as.vector(ValueLoss_TL),collapse = "   "), log_file)
          writeLines('------------------------------------------------------------', log_file)
          writeLines(paste('|ΔA-True|_Fnorm_10个ΔA'), log_file)
          writeLines(paste(as.vector(NormFA),collapse = "   "), log_file)
          writeLines('------------------------------------------------------------', log_file)
          writeLines(paste('|ΔTL-True|_Fnorm_10个ΔTL，每个ΔA获取5个Δ，用aic选取其中一个'), log_file)
          writeLines(paste(as.vector(NormFTL),collapse = "   "), log_file)
          writeLines('------------------------------------------------------------', log_file)
          writeLines(paste('sum(sign(ΔA)-sign(ΔT) == 0)'), log_file)
          writeLines(paste(as.vector(HD_A),collapse = "   "), log_file)
          writeLines('------------------------------------------------------------', log_file)
          writeLines(paste('sum(sign(ΔTL)-sign(ΔT) == 0)'), log_file)
          writeLines(paste(as.vector(HD_TL),collapse = "   "), log_file)
          close(log_file)
        }  # 记录参数
        
        save_matrices_to_excel(DeltaA_Ret, paste0('验证_','DeltaA_Ret_',label_list[j], ".xlsx"),T)
        save_matrices_to_excel(DeltaTL.list, paste0('验证_','DeltaTL.list_',label_list[j], ".xlsx"),T)
        save_matrices_to_excel(bias.list, paste0('验证_','bias.list_',label_list[j], ".xlsx"),T)
        return(list(list(DeltaA_Ret = DeltaA_Ret, lambdaA_Ret = lambdaA_Ret,
                         DeltaTL.list=DeltaTL.list, lambdaTL.list=lambdaTL.list)))
      }
      
    }
    
    stopCluster(cl)
    setwd(original_dir)
    
    AllData_Dtrace <- AllwithOrac[[1]]
    OracDet_ΔTL <- AllwithOrac[[2]]
    
    AllPooled_Dtrace.gns <- Fitness.Est.lam2list(AllData_Dtrace$DeltaRet_AllPooled, Tdelta, AllData_Dtrace$lambda_AllPooled)
    OracDet_ΔTL.gns <- Fitness.Est.lam2list(OracDet_ΔTL$DeltaTL.list, Tdelta, OracDet_ΔTL$lambdaTL.list)
    # DiffNet_ONDSA
    DiffNet_ONDSA.gns <- Fitness.Est.lam2list(list(DiffNet_ONDSA), Tdelta, list(1)) # 无λ数据，单一DiffNet
    
    
    legend_DeltaAtoTL <- c("Dtrace", "Pooled", "TDN", "ONDSA")    # 这个ONDSA方法中间产生几个Δ？
    DeltaAtoTL.Gns <-vector('list', length(legend_DeltaAtoTL))
    DeltaAtoTL.Gns[[1]] <- Dtrace_TargOnly.gns   # 这个Dtrace_TargOnly.gns外层已有，能不能挪到外面
    DeltaAtoTL.Gns[[2]] <- AllPooled_Dtrace.gns       
    DeltaAtoTL.Gns[[3]] <- OracDet_ΔTL.gns
    DeltaAtoTL.Gns[[4]] <- DiffNet_ONDSA.gns      # ONDSA可以放在外层主循环中进行运算，单次循环可以加入循环序列号，并保存单次迁移的PR/ROC图片
    
    save_matrices_to_excel(DeltaAtoTL.Gns, file_name = paste('KAh = ', A.size ,'_DeltaAtoTL.Gns.xlsx'))
  }
  
  
  setwd(original_dir1)   # 使后面产生的ROC/PR位于主文件夹里
  # 需要加入重复次数
  save_matrices_to_excel(DeltaAtoTL.Gns, file_name = paste('KAh = ', A.size ,'_DeltaAtoTL.Gns.xlsx'))
  DeltaAtoTL_PRAUC(DeltaAtoTL.Gns, legend_DeltaAtoTL, list(), KAh = A.size, paste0('KAh = ', A.size,'_A.orac.idx = ', paste(A.orac.idx[-1]-1, collapse = "")))
  # DeltaAtoTL_PRAUC_multi(DeltaAtoTL.Gns, legend_DeltaAtoTL, list(), KAh = A.size, paste0('KAh = ', A.size,'_A.orac.idx = ', paste(A.orac.idx[-1]-1, collapse = "")))
  
  # Delta_Selected 应当包含被选中的PooledΔ，TDNΔ，ONDSA
  # bic：PooledΔ       # Dtrace没说用哪个范数
  # aic：TDNΔ
  Delta_Selected <- vector('list', length(legend_DeltaAtoTL))
  Delta_Selected[[1]] <- AllData_Dtrace$DeltaRet_AllPooled[[AllData_Dtrace$opt[[5]]]] # Dtrace用tuning(当前是aic)的F范数
  
  ###################
  ###################
  
  # 选取ΔTL，用aic的loss
  ntarg <- nx.vec[1]+ny.vec[1]
  opt <- switch(tuning[1], ## default is "none"
                none=NA,
                aic=dpmdtl.ic(SigmaX.list[[1]], SigmaY.list[[1]], OracDet_ΔTL$DeltaTL.list, ntarg,2),    # 弄明白这里的nsun是什么？是targ的x+y还是targ+auxi总和的x+y
                bic=dpmdtl.ic(SigmaX.list[[1]], SigmaY.list[[1]], OracDet_ΔTL$DeltaTL.list, ntarg,log(ntarg)),
                nbic=dpmdtl.ic(SigmaX.list[[1]], SigmaY.list[[1]], OracDet_ΔTL$DeltaTL.list, ntarg,2*log(ntarg)/(ntarg)))
  Delta_Selected[[2]] <- OracDet_ΔTL$DeltaTL.list[[opt[[5]]]]   # 采用tuning的aic范数
  Delta_Selected[[3]] <- DiffNet_ONDSA
  
  Delta_Norm <- lapply(Delta_Selected, function(x) norm(x-Tdelta, 'F'))
  return(list(DeltaAtoTL.Gns = DeltaAtoTL.Gns, Delta_Norm = Delta_Norm))
  
}
