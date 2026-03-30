# 改动基于GradTL_260203.R

# 重要改动：

# 在GradTL_260203.R基础上:
# 1. 将绝对路径改为相对路径，便于多终端迁移
# 2. 增加ONDSA的α选取次数，每次生成10个Δ
# 3. 修改示意图，变成3×3，一个图例放图片下方
# 4. 修改nS，由nS=2nT变为nS=nT
# 5. 辅助集总数设置为4，只获取KAh∈{1, 2, 3}的情况
# 6. 使用TransCLIME分别获取ΩX和ΩY，相减获取Δ，作为对比方法加入到PR曲线中
# 7. 所有的差异网络，对角线都后期设为0
# 7. 产生aic准则下ΔTL，查看L2 Norm


# ......



KAh_varies_parallel <- function(X0_Orac, Y0_Orac, Tdelta, K, A.size, Dtrace_TargOnly.gns, p, graph, nx.vec, ny.vec, tuning, correlation, 
                                CDeltaA, CMNO, rho, wgt.mtd.idx, nlambda_DeltaA, seed1, seed2){
  library(this.path)
  Encoding_Code_path <- dirname(this.path())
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
  
  
  # X_TransCLIME_Omega <- TransCLIME_Omega(X.list,const)
  # Y_TransCLIME_Omega <- TransCLIME_Omega(Y.list,const)
  # DiffNet_TransCLIME <- Y_TransCLIME_Omega - X_TransCLIME_Omega
  # diag(DiffNet_TransCLIME) <- 0
  
  # 并行获取TransCLIME变换const的10个Δ_TransCLIME
  const_seq <- seq(0.2, 2.1, by = 0.2)

  plan(multisession, workers = availableCores() - 1)
  options(future.globals.maxSize = 2 * 1024^3)  # 若对象较大，提高内存限制
  TCLIME_DiffNet_list <- future_lapply(const_seq, function(const) {
    source(file.path(Encoding_Code_path, 'TransCLIME_DiffNet.R'))
    Omega_X <- TransCLIME_Omega(X.list, const)  # p,n0,nA,const共同影响λ
    Omega_Y <- TransCLIME_Omega(Y.list, const)
    Diff <- Omega_Y - Omega_X
    diag(Diff) <- 0
    Diff
  }, future.seed = TRUE)   # 保证随机数可重现
  
  plan(sequential)
  # 一行代码直接覆盖
  # str(TCLIME_DiffNet_list)
  
  
  ##############实验ONDSA方法################
  # ThetaX_Est <- FastGGM_Parallel(X.list[[1]])$precision 
  # ThetaY_Est <- FastGGM_Parallel(Y.list[[1]])$precision 
  # DiffEdges_ONDSA <- ONDSA(Omega = list(ThetaX_Est, ThetaY_Est), p=p, K=2, N = c(nx.vec[1], ny.vec[1]), alpha = 0.05, varname=paste0("Var", 1:p))
  # DiffNet_ONDSA <- matrix(0,p,p)
  # idx <- as.matrix(DiffEdges_ONDSA$differential_structures[1:2])       # 提取 node1index, node2index 两列
  # DiffNet_ONDSA[idx] <- 1
  # DiffNet_ONDSA[idx[, c(2,1), drop=FALSE]] <- 1
  # print(DiffNet_ONDSA)
  # save_matrices_to_excel(list(DiffNet_ONDSA),'DiffNet_ONDSA.xlsx')
  # 
  # alpha <- c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50)
  
  
  alpha_vals <- c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50)
  
  multirun_ondsa <- function(alpha) {
    ThetaX_Est <- FastGGM_Parallel(X.list[[1]])$precision 
    ThetaY_Est <- FastGGM_Parallel(Y.list[[1]])$precision 
    DiffEdges_ONDSA <- ONDSA(Omega = list(ThetaX_Est, ThetaY_Est), p=p, K=2, 
                             N = c(nx.vec[1], ny.vec[1]), alpha = alpha, 
                             varname=paste0("Var", 1:p))
    DiffNet_ONDSA <- matrix(0,p,p)
    idx <- as.matrix(DiffEdges_ONDSA$differential_structures[1:2])
    DiffNet_ONDSA[idx] <- 1
    DiffNet_ONDSA[idx[, c(2,1), drop=FALSE]] <- 1
    diag(DiffNet_ONDSA) <- 0
    return(DiffNet_ONDSA)
  }
  
  
  cl <- makeCluster(length(alpha_vals))
  clusterExport(cl, varlist = c("FastGGM_Parallel", "ONDSA"))
  
  ONDSA_DiffNets <- parLapply(cl, alpha_vals, function(alpha) {
    multirun_ondsa(alpha)
  })
  stopCluster(cl)
  # str(ONDSA_DiffNets)
  
  
  # results 是list(matrix) 含有length(alpha)个Δ
  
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
      library(this.path())
      Encoding_Code_path <- dirname(this.path())
      source(file.path(Encoding_Code_path, 'Funcs_0227.R'))
      source(file.path(Encoding_Code_path, 'Orig_loss_Func','Dtrace_Functions_revised.R'))
      source(file.path(Encoding_Code_path, 'Orig_loss_Func','Validation_DiffNet_TL.R'))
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
      library(this.path)
      Encoding_Code_path <- dirname(this.path())
      source(file.path(Encoding_Code_path, 'Funcs_0227.R'))
      source(file.path(Encoding_Code_path, 'Orig_loss_Func', 'Dtrace_Functions_revised.R'))
      source(file.path(Encoding_Code_path, 'Orig_loss_Func', 'Validation_DiffNet_TL.R'))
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
    
    # 矩阵对角线直接赋0
    AllPooled_Dtrace.gns <- Fitness.Est.lam2list(AllData_Dtrace$DeltaRet_AllPooled, Tdelta, AllData_Dtrace$lambda_AllPooled)
    OracDet_ΔTL.gns <- Fitness.Est.lam2list(OracDet_ΔTL$DeltaTL.list, Tdelta, OracDet_ΔTL$lambdaTL.list)
    # DiffNet_ONDSA
    DiffNet_ONDSA.gns <- Fitness.Est.lam2list(ONDSA_DiffNets, Tdelta, list(length(ONDSA_DiffNets))) # 无λ数据，单一DiffNet
    TCLIME_DiffNet.gns <- Fitness.Est.lam2list(TCLIME_DiffNet_list, Tdelta, list(length(ONDSA_DiffNets))) # 无λ数据，单一DiffNet
    
    legend_DeltaAtoTL <- c("Dtrace", "Pooled", "TDN", "ONDSA","TransCLIME—Δ")    # 这个ONDSA方法中间产生几个Δ？
    DeltaAtoTL.Gns <-vector('list', length(legend_DeltaAtoTL))
    DeltaAtoTL.Gns[[1]] <- Dtrace_TargOnly.gns   # 这个Dtrace_TargOnly.gns外层已有，能不能挪到外面
    DeltaAtoTL.Gns[[2]] <- AllPooled_Dtrace.gns       
    DeltaAtoTL.Gns[[3]] <- OracDet_ΔTL.gns
    DeltaAtoTL.Gns[[4]] <- DiffNet_ONDSA.gns      # ONDSA可以放在外层主循环中进行运算，单次循环可以加入循环序列号，并保存单次迁移的PR/ROC图片
    DeltaAtoTL.Gns[[5]] <- TCLIME_DiffNet.gns      
    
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
  Delta_Selected <- vector('list', length(legend_DeltaAtoTL)-1) # Targ_Dtrace不用计算F范数
  Delta_Selected[[1]] <- AllData_Dtrace$DeltaRet_AllPooled[[AllData_Dtrace$opt[[5]]]] # Dtrace用tuning(当前是aic)的F范数
  
  ###################  ###################
  
  # ①通过aic的FNorm选取最终ΔTL
  ntarg <- nx.vec[1]+ny.vec[1]
  opt <- switch(tuning[1], ## default is "none"
                none=NA,
                aic=dpmdtl.ic(SigmaX.list[[1]], SigmaY.list[[1]], OracDet_ΔTL$DeltaTL.list, ntarg,2),    # 弄明白这里的nsun是什么？是targ的x+y还是targ+auxi总和的x+y
                bic=dpmdtl.ic(SigmaX.list[[1]], SigmaY.list[[1]], OracDet_ΔTL$DeltaTL.list, ntarg,log(ntarg)),
                nbic=dpmdtl.ic(SigmaX.list[[1]], SigmaY.list[[1]], OracDet_ΔTL$DeltaTL.list, ntarg,2*log(ntarg)/(ntarg)))
  Delta_Selected[[2]] <- OracDet_ΔTL$DeltaTL.list[[opt[[5]]]]   # 采用tuning的aic范数
  
  # ②通过LD loss选取最终ΔTL
  # Trans_LDLoss <- lapply(OracDet_ΔTL$DeltaTL.list, function(delta){
  #   value_loss(delta, SigmaX.list[[1]], SigmaY.list[[1]])
  # })
  
  # Delta_Selected[[2]] <- OracDet_ΔTL$DeltaTL.list[[which.min(Trans_LDLoss)]]
  
  
  # ONDSA方法 10中选1
  opt_ONDSA <- switch(tuning[1], ## default is "none"
                none=NA,
                aic=dpmdtl.ic(SigmaX.list[[1]], SigmaY.list[[1]], ONDSA_DiffNets, ntarg,2),    # 弄明白这里的nsun是什么？是targ的x+y还是targ+auxi总和的x+y
                bic=dpmdtl.ic(SigmaX.list[[1]], SigmaY.list[[1]], ONDSA_DiffNets, ntarg,log(ntarg)),
                nbic=dpmdtl.ic(SigmaX.list[[1]], SigmaY.list[[1]], ONDSA_DiffNets, ntarg,2*log(ntarg)/(ntarg)))
  Delta_Selected[[3]] <- ONDSA_DiffNets[[opt_ONDSA[[5]]]]
  
  opt_TCLIME <- switch(tuning[1], ## default is "none"
                      none=NA,
                      aic=dpmdtl.ic(SigmaX.list[[1]], SigmaY.list[[1]], TCLIME_DiffNet_list, ntarg,2),    # 弄明白这里的nsun是什么？是targ的x+y还是targ+auxi总和的x+y
                      bic=dpmdtl.ic(SigmaX.list[[1]], SigmaY.list[[1]], TCLIME_DiffNet_list, ntarg,log(ntarg)),
                      nbic=dpmdtl.ic(SigmaX.list[[1]], SigmaY.list[[1]], TCLIME_DiffNet_list, ntarg,2*log(ntarg)/(ntarg)))
  Delta_Selected[[4]] <- TCLIME_DiffNet_list[[opt_TCLIME[[5]]]]
  
  
  save_matrices_to_excel(Delta_Selected, "Delta_Selected.xlsx", label_vec = legend_DeltaAtoTL[-1])
  
  Delta_Norm <- lapply(Delta_Selected, function(x) norm(x-Tdelta, 'F'))
  
  return(list(DeltaAtoTL.Gns = DeltaAtoTL.Gns, Delta_Norm = Delta_Norm))
}




################################ Main #########################
run_parallel_simulation  <- function(K, p, graph, n.vec, block_n, tuning, iter_num){
  
  if(TRUE){
    seed1 <- sample(1:1e6,1)
    set.seed(seed1)
    library(this.path)
    Encoding_Code_path <- dirname(this.path())
    Files_Gen_Path <- file.path(dirname(Encoding_Code_path),"Files_Generated","Files_Gen_260205" )
    setwd(Files_Gen_Path)
    
    source(file.path(Encoding_Code_path, 'source_file01.R'))
    rho <- 1; correlation = T
    nx.vec <- ny.vec <- n.vec/2
    wgt.mtd <- 'num-diff'
    wgt.mtd.vec = c('num', 'num-diff') # 这是Δ加权方式
    wgt.mtd.idx <- match(wgt.mtd, wgt.mtd.vec)  # wgt.mtd是加权方式，取其索引
    
    nlambda_DeltaA = 10
    CDeltaA = 4
    CMNO = max(2*CDeltaA*p/n.vec[1], 2*CDeltaA)         # 尽量适用于p>n的高维情形
    # 如果稀疏化DeltaA，则norm1选择l1，不稀疏化DeltaA则选择max_norm
    # Norms <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
    
    timestamp <- format(Sys.time(), "%m%d_%H%M%S")
    outer_layer_dir <- paste0(graph,"_", block_n,"_","p=", p,'_',  "nT=", n.vec[1], "_nS=", n.vec[2],'_', CDeltaA,'_', CMNO, "_", timestamp)
    setwd_subdir(outer_layer_dir)
  }
  
  # 产生Targ+Oracle*K数据
  if(T){
    Data <- Data.Generation_0227(K=K, A.size=K, graph = graph, nx.vec=nx.vec, ny.vec=ny.vec, p=p, block_n = block_n)       
    X.list <- Data$X.list; Y.list <- Data$Y.list    
    Tdelta <- round(Data$delta.list[[1]])
    True_loss <- value_loss(Tdelta, Data$RX.list[[1]], Data$RY.list[[1]]) # 将真实RX和RY代入查看loss值
    cat('True_loss = ', True_loss,'\n')
    
    file_name <- paste0("True_loss=", True_loss, ".txt")
    save_path <- file.path(getwd(), file_name)
    writeLines(
      text = paste("Timestamp:", Sys.time(), "\nTrue Loss:", round(True_loss,6)),
      con = save_path
    )
    # 产生Target和Auxi一共1+K个Δ矩阵，加权后作为DeltaA参与step2中的lasso
    Otc_Dtrace_Multi <- process_Dpmdtl_parallel(X.list, Y.list, nx.vec, ny.vec,tuning)
    delta_TargDTr_Ret <- Otc_Dtrace_Multi$Delta_Dtrace_ret   # 获取Targ数据集的Ret和Lambda
    delta_TargDTr_Ret <- lapply(delta_TargDTr_Ret, function(x) { diag(x) <- 0; x })
    
    lambda_TargDTr <- Otc_Dtrace_Multi$lambda_Dtrace
    opt_Targ <- Otc_Dtrace_Multi$opt_Targ
    Dtrace_DiffNet <- delta_TargDTr_Ret[[opt_Targ[[5]]]]  # 用tuning的aic进行选择
    Dtrace_DiffNet_FNorm<- norm(Dtrace_DiffNet-Tdelta, "F")
    
  }
  Dtrace_TargOnly.gns <- Fitness.Est.lam2list(delta_TargDTr_Ret, Tdelta, lambda_TargDTr)
  
  ##### 串行 KAh_varies_parallel
  # 可用串行来检查问题
  if(F){
    DeltaTL_DiffKAh <- vector('list', K)
    
    for(KAh in 1:min(K,3)){            
      cat('KAh = ',KAh,'\n')   # X和Y都是Targ+K*Oracle
      
      Repeat_DeltaTL.Gns <- DeltaNorm_Repeat.list <- vector('list', iter_num)
      
      for(i in 1:iter_num){
        setwd_subdir(sprintf("KAh%d/iter%d", KAh, i))   # 提前切到专用目录
        seed2 <- sample(1:1e6,1)
        
        source(file.path(Encoding_Code_path, 'source_file02.R'))
        
        Transfer_Repeat <- KAh_varies_parallel(X0_Orac = X.list, Y0_Orac= Y.list, Tdelta, K, KAh, Dtrace_TargOnly.gns, p, graph = graph, nx.vec, ny.vec, 
                                               tuning, correlation, CDeltaA, CMNO, rho, wgt.mtd.idx, nlambda_DeltaA, seed1=seed1, seed2=seed2)
        
        Repeat_DeltaTL.Gns[[i]] <- Transfer_Repeat$DeltaAtoTL.Gns
        DeltaNorm_Repeat.list[[i]] <- c(Dtrace_DiffNet_FNorm, Transfer_Repeat$Delta_Norm)
        
        setwd("../..")
      }
      
      # 绘制A.size = KAh的PR曲线
      Average.Gns <- average_performance_tables(Repeat_DeltaTL.Gns)
      save_matrices_to_excel(Average.Gns, "Dtrace_Pooled_TDN_ONDSA_TransCLIME-Δ.xlsx")
      legend_DiffNet <- c("Dtrace", "Pooled", "TDN", "ONDSA", "TransCLIME-Δ")    
      DeltaAtoTL_PRAUC(Average.Gns, legend_DiffNet, list(), KAh, paste0('KAh = ', KAh,"重复",iter_num, "次平均"))
      
      # 存储该KAh的结果到总列表
      DeltaTL_DiffKAh[[KAh]] <- list(KAh = KAh, DeltaNorm_Repeat.list = DeltaNorm_Repeat.list, iter_num = iter_num)
    }
    
    legend_DiffNet <- c("Dtrace", "Pooled", "TDN", "ONDSA", "TransCLIME-Δ")    
    str(DeltaTL_DiffKAh)
    plot_data <- draw_l2_error_boxplot(DeltaTL_DiffKAh, legend_DiffNet, title = graph, iter_num)
  }
  
  #####并行 KAh_varies_parallel   
  
  if(T){
    cl <- makeCluster(K)
    registerDoParallel(cl)
    clusterEvalQ(cl, {
      library(this.path())
      Encoding_Code_path <- dirname(this.path())
      source(file.path(Encoding_Code_path, 'source_file02.R'))
    })
    registerDoParallel(cl)  
    DeltaTL_DiffKAh <- foreach(KAh = 1:min(3,K), .export = 'KAh_varies_parallel')%dopar%{
      Repeat_DeltaTL.Gns <- DeltaNorm_Repeat.list <- vector('list', iter_num)
      for(i in 1:iter_num){
        setwd_subdir(sprintf("KAh%d/iter%d", KAh, i))   # 提前切到专用目录
        seed2 <- sample(1:1e6,1)
        Transfer_Repeat <- KAh_varies_parallel(X0_Orac = X.list, Y0_Orac= Y.list, Tdelta, K, KAh, Dtrace_TargOnly.gns, p, graph = graph, nx.vec, ny.vec, 
                                               tuning, correlation, CDeltaA, CMNO, rho, wgt.mtd.idx, nlambda_DeltaA, seed1=seed1, seed2=seed2)
        
        Repeat_DeltaTL.Gns[[i]] <- Transfer_Repeat$DeltaAtoTL.Gns
        DeltaNorm_Repeat.list[[i]] <- c(Dtrace_DiffNet_FNorm, Transfer_Repeat$Delta_Norm)
        
        setwd("../..")
      }
      
      # 绘制A.size = KAh的PR曲线
      Average.Gns <- average_performance_tables(Repeat_DeltaTL.Gns)
      save_matrices_to_excel(Average.Gns, "Dtrace_Pooled_TDN_ONDSA_TransCLIME.xlsx")
      legend_DiffNet <- c("Dtrace", "Pooled", "TDN", "ONDSA", "TransCLIME-Δ") 
      DeltaAtoTL_PRAUC(Average.Gns, legend_DiffNet, list(), KAh, paste0('KAh = ', KAh,"重复",iter_num, "次平均"))
      
      
      return(list(KAh = KAh, DeltaNorm_Repeat.list = DeltaNorm_Repeat.list, iter_num = iter_num))
    }
    
    stopCluster(cl)
  }
  legend_DiffNet <- c("Dtrace", "Pooled", "TDN", "ONDSA","TransCLIME—Δ")    # 这个ONDSA方法中间产生几个Δ？
  str(DeltaTL_DiffKAh)
  str(legend_DiffNet)
  
  plot_data <- draw_l2_error_boxplot(DeltaTL_DiffKAh, legend_DiffNet, title = graph, iter_num)
  
}


# 控制台日志输出
log_file <- paste0("run_log_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt")
cat("日志将保存到:", normalizePath(log_file, mustWork = FALSE), "\n")
sink(log_file, append = TRUE, split = TRUE)  # split=TRUE 表示同时输出到控制台和文件
cat("=== 程序开始运行: ", Sys.time(), " ===\n")

library(this.path)
Encoding_Code_path <- dirname(this.path())  # 或你的路径
Sys.setenv(Encoding_Code_path = Encoding_Code_path)
Sys.getenv("Encoding_Code_path")

StartTime <- Sys.time()
options(error = NULL)
tuning = 'aic'; iter_num <- 2; p <-10
K <- 5; block <- 2; graph <- 'scale-free'    # scale-free/small-world/random
n.vec <- c(40, rep(80, K));
# run_parallel_simulation(K, p, graph, n.vec, block, tuning, iter_num)
# stop("运行完成，耗时：", round(as.numeric(Sys.time() - StartTime), 3), " 秒")


# ####################### 对p = 50 进行模拟 #######################
n.vecs <- list(c(60, rep(60, K)), c(80, rep(80, K)), c(100, rep(100, K)))
p_values <- c(50)
Graph_Stru <- c('scale-free', 'small-world', 'random')
iter_num <- 20
Block_Num <- c(3)
for( i in 1:1){
  for (p in p_values){
    for (n.vec in n.vecs){
      for ( block in Block_Num){
        for ( graph in Graph_Stru){
          run_parallel_simulation(K, p, graph, n.vec, block, tuning, iter_num)
        }
      }
    }
  }
}

##########################对p = 100 进行模拟 #######################
n.vecs <- list( c(100, rep(100, K)), c(150, rep(150, K)), c(200, rep(200, K)))
p_values <- c(100)
Graph_Stru <- c('scale-free', 'small-world', 'random')
iter_num <- 20
Block_Num <- c(3)
for( i in 1:1){
  for (p in p_values){
    for (n.vec in n.vecs){
      for ( block in Block_Num){
        for ( graph in Graph_Stru){
          run_parallel_simulation(K, p, graph, n.vec, block, tuning, iter_num)
        }
      }
    }
  }
}

##########################对p = 150 进行模拟 #######################
n.vecs <- list(c(120, rep(120, K)), c(200, rep(200, K)), c(300, rep(300, K)))
p_values <- c(150)
Graph_Stru <- c('scale-free', 'small-world', 'random')
iter_num <- 20
Block_Num <- c(3)
for( i in 1:1){
  for (p in p_values){
    for (n.vec in n.vecs){
      for ( block in Block_Num){
        for ( graph in Graph_Stru){
          # run_parallel_simulation(K, p, graph, n.vec, block, tuning, iter_num)
        }
      }
    }
  }
}

##########################对p = 200 进行模拟 #######################
n.vecs <- list(c(200, rep(200, K)), c(300, rep(300, K)), c(400, rep(400, K)))
p_values <- c(200)
Graph_Stru <- c('scale-free', 'small-world', 'random')
iter_num <- 20
Block_Num <- c(3)
for( i in 1:1){
  for (p in p_values){
    for (n.vec in n.vecs){
      for ( block in Block_Num){
        for ( graph in Graph_Stru){
          # run_parallel_simulation(K, p, graph, n.vec, block, tuning, iter_num)
        }
      }
    }
  }
}




EndTime <- Sys.time()
Progress_Time <- EndTime - StartTime
print(Progress_Time)

rm(list = ls())
gc()

# 重定向
cat("=== 程序运行结束: ", Sys.time(), " ===\n")
sink()  # 结束重定向
# seed1s <- c(832282, 574058)
