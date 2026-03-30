# 取消OracleDetect的聚类，而是采用直接的Hard_Thres裁切定论；
#  如果要修改loss函数，应当如何修改？
# 当下用的DataGen方式经过修改，没有Δ部分行列取为0的情况

# 修改Oracle检测方式    --20250110
## 将原来的 DeltaA.MNO.Dts 函数改成在ΔA周围找ΔT的 Mtd_3rd_MNO 函数
## Follow Feng.Y老师的做法
## 将2/3Targ数据和一个辅助集数据的Σ加权后代入到Dtrace获得ΔA1，
### 再将2/3Targ数据的Σ和ΔA1带入到经过修改后的Dtrace，用剩余1/3的数据代入loss函数
### 重复三次，取平均值作为loss.k

# 本文在Oracle_Detect过程中采用的是matloss函数，0111文件选的是valueloss函数
# valueloss中ΔA_Est总是被选为零函数
# Let's wait and see which lucky matrix matloss would choose


###Step_1st 选择DeltaA_Est,需要更改λ的方位，max↓，min↓，nlambda↑，把选择不同ΔA_est而导致产生的ret都绘制一个ROC和PR_Curve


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
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_0212')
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
run_parallel_simulation <- function(K,A.size,p,n.vec,tuning) {
  if(T){
    sparse_rate <- 0.4
    rho <- 1; Cents <- 1; ratio.min <- 0.9; ratio.max <- 1
    stf.all.Gns <- admm.all.Gns <- Method_3rd_4th.all.Gns <- BDiff.STF.all.Gns <- BDiff.ADMM.all.Gns <- Ora_DifNet <- data.frame()
    nx.vec <- ny.vec <- n.vec/2
    wgt.mtd <- 'num-diff'
    wgt.mtd.vec = c('num', 'num-diff') # 这是Δ加权方式
    wgt.mtd.idx <- match(wgt.mtd, wgt.mtd.vec)  # wgt.mtd是加权方式，取其索引
    alpha.num <- n.vec[-1]/sum(n.vec[-1])
    correlation = T
    

    
    # 统一确定采用loss_matrix时所采用的范数
    Norm_Selected = 'max'
    Norms <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
    Norm_idx <- match(Norm_Selected, Norms)
  
    #  同意确定Dpmdtl的nlambda，即所产生的λ个数
    #  _最主要的还是将Mtd_MNO_Dts的λ最小值变小
    nlambda_DeltaA = 10
    norm1 <- 'l1'; norm2 <- 'l1'; CDeltaA = 0.5; CMNO = 4
    
    timestamp <- format(Sys.time(), "%m%d_%H%M")
    output_file_name <- paste0(tuning,'_',nlambda_DeltaA,'_', norm1,'_',CDeltaA,'_',norm2,'_',CMNO,"_p=", p, "_A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2], "_", timestamp)
    output_dir <- file.path(getwd(), output_file_name)
    if (!dir.exists(output_dir)) {dir.create(output_dir)}
    setwd(output_dir)
  }
  
  if(T){
    Data <- Data.Generation_0110(K, A.size, nx.vec, p, graph = "scale-free", m = 2)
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
  
  # 对Target数据进行三折验证，获取mean(loss_1, loss_2, loss_3)
  # 用的是valueloss函数来计算loss而不是matloss
  # 计算单独使用Target数据所获得的loss值_以Σx和Σy作为传入参数(无需correlation)
  if(T){
    num_cores <- 4
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)     # 采用的是Dpmdtl原函数
    loss_values.Targ <- CV_Dpmdtl.Targ_MatValueloss(X=X[1: nx.vec[1],], Y=Y[1:ny.vec[1],],tuning = tuning, correlation=correlation, 
                                                    norm =norm1, cl=cl,lambda=NULL, nlambda=10,lambda.min.ratio=NULL, rho=NULL,shrink=NULL,prec=0.001)
    stopCluster(cl)
    DtraceOrig_MatVal <-  loss_values.Targ[[1]]  # 是个len=8的num vec
    delta.0.hat <- loss_values.Targ$delta
    delta_Dtrace_ret <- loss_values.Targ$Dpmdtl 
    save_matrices_to_excel(delta_Dtrace_ret,  'delta_Dtrace_ret.xlsx')   # 这个是数据根据Dtrace获得的Δ.list
    lam2_Dts_list <- loss_values.Targ$lambda
    
    
    CV_fold1 <- as.numeric(unlist(loss_values.Targ[c(5:12)]))  # 纯 numeric 向量
    CV_fold2 <- as.numeric(unlist(loss_values.Targ[c(13:20)]))
    CV_fold3 <- as.numeric(unlist(loss_values.Targ[c(21:28)]))
    
    CV_TargOnly <- rbind(DtraceOrig_MatVal, CV_fold1, CV_fold2, CV_fold3)
    CV_TargOnly_df <- as.data.frame(CV_TargOnly)
    colnames(CV_TargOnly_df) <-  c('Index',"max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'valueloss')
    print(CV_TargOnly_df)
    cat('p = ',p,' nx.Targ = ', nx.vec[1], ' K = ',K, ' norm =',norm1,' A.size = ',A.size, 'tuning = ',tuning, '\n')
    
    writexl::write_xlsx(CV_TargOnly_df, "CV_3Folds_TargOnly.xlsx")
    
    # 返回的loss_values.Targ是Targ3折后的平均值，即L0(0)
    loss_CV.Targ <- (CV_fold1+CV_fold2+CV_fold3)/3
    cat('Target 3折获得平均loss：',loss_CV.Targ,'\n')
    L0_r <- as.numeric(c(CV_fold1[length(CV_fold1)],CV_fold2[length(CV_fold2)],CV_fold3[length(CV_fold3)]))
    cat('三折验证后平均L0 = ', mean(L0_r),'\n');   cat('三折验证后平均L0 = ', mean(L0_r), '\n', file = "CV_3Folds_TargOnly.txt", append = TRUE)
    
    rms_sigma <- sqrt(mean((L0_r - loss_CV.Targ[[length(loss_CV.Targ)]])^2))  # 是个vec
    print(paste("Target_CVの均方根 (RMS) 值:", rms_sigma)) ; cat("Target_CVの均方根 (RMS) 值:", rms_sigma, '\n', file = "CV_3Folds_TargOnly.txt", append = TRUE)
  }
  
  
  ####
  # OracleDetect三折验证：2/3のTarg数据和1个Auxi集二者的Σ加权代入Dtrace获得ΔA
  # 将TargΣX、TargΣY和ΔA分别代入到修正后的Dtrace中，获取ret
  # 以获得的DiffNet.ret.list，算min_valueloss，三次取平均
  if(F){
    num_cores <- detectCores()
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)        # 只看部分Oracle和NonOracle
    CV_Auxi_lossvec <- foreach(j = 2:(K+1), .combine=c)%dopar%{
      library(openxlsx)
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
      source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
      AuxiCV_Matloss(X=X, Y=Y, nx.vec=nx.vec, ny.vec=ny.vec, CDeltaA=CDeltaA, CMNO=CMNO, rho=rho, j=j, correlation=correlation, 
                     tuning = tuning, norm1 = norm1, norm2 = norm2,lam2 = NULL, lambda = NULL, 
                     nlambda = 10,lambda.min.ratio = NULL,shrink=NULL,prec=0.001)
    }
    stopCluster(cl)
    # CV_Auxi_lossvec_df = data.frame(CV_Auxi_lossvec_valueloss = CV_Auxi_lossvec)
    
    # str(CV_Auxi_lossvec)  #  num [1:80] 即c('Index',"max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'valuelossMean')
    
    #  .combine=c 返回的是长度为8*K的长vec，将之split为K个长度为7的norm_vec；# 最后一个数是第K个辅助集在CV过程中计算的valueloss平均值
    CV_Auxi_lossvec <- split(CV_Auxi_lossvec, ceiling(seq_along(CV_Auxi_lossvec) / 8))
    
    OracDet_6norm_df <- data.frame(do.call(rbind, CV_Auxi_lossvec))
    colnames(OracDet_6norm_df) <-  c('Index',"max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'valuelossMean')
    print(OracDet_6norm_df)
    write_xlsx(OracDet_6norm_df, "OracDet_6norm.xlsx")
    cat('p = ',p,' nx.Targ = ', nx.vec[1], ' K = ',K, ' A.size = ',A.size, 'tuning = ',tuning, '\n')
}
  # return(list(has_oracle = FALSE,u = 11))
  #####################################################################
  #####################################################################
  
        #######  Probs Beneath  #######
     ####   直接聚类可能更好一些，就是这个L0_r很小很小，C0不好确定  ####
  ################# C0_Oracle Detect_Revised ##################
  if(F){
  # 考虑直接对OracDet_loss进行聚类判别Oracle集  
  #  Targloss_SixNorm长度为，第一位是索引     # 选择的Δ中，不允许有零矩阵
  #  先用l1_row试试水，到时候loss.norms[,4]需要修改
  ####③④ loss.norms[,3] 如果变范数，列数也需要变, Targloss_SixNorm[3]也需要变
  
       # Cluster_OracleDetetct  
  value_OracDet <- OracDet_6norm_df$valuelossMean
  A.orac.idx <- KMeans_OracDet(2, TargVal, OracDet_loss, norm = 'l1')

       # HardEdge_OracleDetetct 
  
  # A.orac.idx <- HardLine_OracDet(10, rms_sigma, value_OracDet, norm = 'valuelossMean' )
  # cat('第', paste(A.orac.idx),'个辅助样本可迁移！','\n')
  
  if(is.null(A.orac.idx) | length(A.orac.idx) == 0){   return(list(has_oracle = FALSE,u = 11))
  }else{cat('第', paste(A.orac.idx),'个辅助样本可迁移！','\n')  
  }
  }
  
  
  
  ########## ΔTLNearDeltaA_Est: All_Data & OracDetect_Data & TrueOrac_Data #############
    #### 这个A.orac.idx需要改动  attention!
  AllIdx <- c(1:(K+1));  TrueOrac_idx <- c(1:A.size) ; A.orac.idx <- c(2:7)  #  上方已经得出
  index_list <- list(AllIdx, A.orac.idx, TrueOrac_idx)
  
  cl <- length(index_list)  # 自动检测核心数
  cl <- makeCluster(cl)
  registerDoParallel(cl)  
  Otc_AllwithOrac <- foreach(j = 1:length(index_list), .combine =c)%dopar%{
    library(openxlsx)
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
    if(F){
      cat(paste('这是第',j,'次计算'), file="logfile.txt", append=TRUE)
      close(log_file)
    }  # 判断代码是否有问题
    #######
    ###Step_1st 选择DeltaA_Est,需要更改λ的方位，max↓，min↓，nlambda↑，把选择不同ΔA_est而导致产生的ret都绘制一个ROC和PR_Curve
    Otc_SigmaWgt <- Delta_SigWgt(SigmaX.list=SigmaX.list[index_list[[j]]], SigmaY.list=SigmaY.list[index_list[[j]]], nx.vec=nx.vec[index_list[[j]]], ny.vec=ny.vec[index_list[[j]]],
                                         tuning=tuning, wgt.mtd.idx=wgt.mtd.idx, rho,lambda = NULL, nlambda = nlambda_DeltaA, lambda.min.ratio = 0.04,shrink=1.5, prec=0.01, norm = norm1, CDeltaA = 0.7)
    lam2_Sigwgt.list <- Otc_SigmaWgt$lam2.list
    DiffRet_Sigwgt <- Otc_SigmaWgt$DiffNet.ret.list
    # save_matrices_to_excel(DiffRet_Sigwgt, paste('DiffRet_Sigwgt_',j,'.xlsx'))
    
    DeltaA_Est <- Otc_SigmaWgt$DeltaA_Est
    Otc_DeltaNearA <- Mtd_3rd_MNO(TSigmaX=SigmaX.list[[1]], TSigmaY=SigmaY.list[[1]], DeltaA_Est=DeltaA_Est, 
                                  nx=nx.vec[1],ny=ny.vec[1], norm2 = norm2,tuning=tuning,lambda=NULL,nlambda=10,
                                  lambda.min.ratio=0.04, rho=rho,shrink=1.5,prec=0.001, CMNO=CMNO)
    DiffNet.ret.list <- Otc_DeltaNearA$DiffNet.ret.list
    lam2_DiffNet <- Otc_DeltaNearA$lam2.list
    
    Norms <-  c("max", "l1", "l1_row", "spectral", "Frob", "Nuclear")
    Norm1_idx <- match(norm1, Norms)
    Norm2_idx <- match(norm2, Norms)
    if(T){
      log_file <- file(paste0('正式验证阶段_norm1=',norm1 ,'_norm2=',norm2,"_logfile_", j, ".txt"), open = "a")
      label_list <- list('AllIdx', 'A.orac.idx', 'TrueOrac_idx')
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
    }  # 判断代码是否有问题
    return(list(DiffRet_Sigwgt = DiffRet_Sigwgt, lam2_Sigwgt.list = lam2_Sigwgt.list,
                DiffNet.ret.list = DiffNet.ret.list, lam2_DiffNet = lam2_DiffNet,
                DeltaA_Est = DeltaA_Est, DeltaTL = DiffNet.ret.list[[Otc_DeltaNearA$opt[Norm2_idx]]]))
  }
  stopCluster(cl)
  # str(Otc_AllwithOrac)  # 12 = 3*4
  
  Otc_AllDataNearA <- Otc_AllwithOrac[c(1:6)]
  Otc_OracDetNearA <- Otc_AllwithOrac[c(7:12)]
  Otc_OracActualNearA <- Otc_AllwithOrac[c(13:18)]
  {
    wb <- createWorkbook()
    addWorksheet(wb,'AllIdx_DeltaTL')
    writeData(wb, 'AllIdx_DeltaTL',Otc_AllDataNearA$DeltaTL)
    addWorksheet(wb,'AllIdx_DeltaA')
    writeData(wb, 'AllIdx_DeltaA',Otc_AllDataNearA$DeltaA_Est)
    
    addWorksheet(wb,'OracDet_DeltaTL')
    writeData(wb, 'OracDet_DeltaTL',Otc_OracDetNearA$DeltaTL)
    addWorksheet(wb,'OracDet_DeltaA')
    writeData(wb, 'OracDet_DeltaA',Otc_OracDetNearA$DeltaA_Est)
    
    addWorksheet(wb,'TrueOrac_DeltaTL')
    writeData(wb, 'TrueOrac_DeltaTL',Otc_OracActualNearA$DeltaTL)
    addWorksheet(wb,'TrueOrac_DeltaA')
    writeData(wb, 'TrueOrac_DeltaA',Otc_OracActualNearA$DeltaA_Est)
    
    saveWorkbook(wb, '正式验证_DeltaTL_DeltaA.xlsx')
    
  }  # 三种Idx下的DeltaTL和DeltaA_Est写进xlsx中,Δ[abs(Δ)<0.01]<-0
  
  
  Dtrace_TargOnly.gns <- Fitness.Est.lam2list(delta_Dtrace_ret, Tdelta, lam2_Dts_list)
  AllData_Sigwgt.gns <- Fitness.Est.lam2list(Otc_AllDataNearA$DiffRet_Sigwgt, Tdelta, Otc_AllDataNearA$lam2_Sigwgt.list)
  AllData_NearA.gns <- Fitness.Est.lam2list(Otc_AllDataNearA$DiffNet.ret.list, Tdelta, Otc_AllDataNearA$lam2_DiffNet)
  Otc_OracDetNearA.gns <- Fitness.Est.lam2list(Otc_OracDetNearA$DiffNet.ret.list, Tdelta, Otc_OracDetNearA$lam2_DiffNet)
  Otc_OracActualNearA.gns <- Fitness.Est.lam2list(Otc_OracActualNearA$DiffNet.ret.list, Tdelta, Otc_OracActualNearA$lam2_DiffNet)
  # DeltaTL_Mtds.list <- list(delta_Dtrace_ret[[1]], Otc_AllDataNearA$DeltaA_Est, Otc_AllDataNearA$DeltaTL, Otc_OracDetNearA$DeltaTL, Otc_OracActualNearA$DeltaTL )
  
  DeltaAtoTL.Gns <-vector('list', 5)
  legend_DeltaAtoTL <- c("Dtrace_TargOnly.gns", "AllData_Sigwgt.gns", "AllData_NearA.gns", "Otc_OracDetNearA.gns", "Otc_OracActualNearA.gns")
  DeltaAtoTL.Gns[[1]] <- Dtrace_TargOnly.gns
  DeltaAtoTL.Gns[[2]] <- AllData_Sigwgt.gns        # AllData_Σ加权代入Dtrace获得Δ.SigWgt,也即第一步のDeltaA_Est
  DeltaAtoTL.Gns[[3]] <- AllData_NearA.gns         # AllData_Σ加权并迁移后的ΔTL_ret
  DeltaAtoTL.Gns[[4]] <- Otc_OracDetNearA.gns
  DeltaAtoTL.Gns[[5]] <- Otc_OracActualNearA.gns
  
  for(i in 1:length(DeltaAtoTL.Gns)){
    colnames(DeltaAtoTL.Gns[[i]])[-1] <- paste0("Avg_", colnames(DeltaAtoTL.Gns[[i]])[-1])
  }
  PaintOtc <- paste0("p=", p, "_A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2],'.png')
  # DeltaAtoTL_PRAUC(DeltaAtoTL.Gns, ,PaintOtc )
  
  # 在第一步OracDet数据中DeltaA_Est_ret中选择一个DeltaA_Est，并行代入Step2，画出10/20条ROC/PR曲线(可能需要修改λ范围)
  DeltaA_Ret <- Otc_OracDetNearA$DiffRet_Sigwgt    # nlambda 个DeltaA
  # DeltaA_Ret <- Otc_OracActualNearA$DiffNet.ret.list    # nlambda 个DeltaA
  
  cl <- makeCluster(length(DeltaA_Ret))
  registerDoParallel(cl)
  DeltaTL_DiffA <- foreach(j = 1:length(DeltaA_Ret), .combine =c)%dopar%{
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
    DeltaA_Est <- DeltaA_Ret[[j]]
    Otc_DeltaNearA <- Mtd_3rd_MNO(TSigmaX=SigmaX.list[[1]], TSigmaY=SigmaY.list[[1]], DeltaA_Est=DeltaA_Est, 
                                  nx=nx.vec[1],ny=ny.vec[1], norm2 = norm2,tuning,lambda=NULL,nlambda=10,
                                  lambda.min.ratio=0.04, rho=rho,shrink=1.5,prec=0.001, CMNO=CMNO)
    DiffNet.ret.list <- Otc_DeltaNearA$DiffNet.ret.list
    lam2_DiffNet <- Otc_DeltaNearA$lam2.list
    return(list(DiffNet.ret.list = DiffNet.ret.list, lam2_DiffNet = lam2_DiffNet, DeltaTL = Otc_DeltaNearA$DeltaTL))
  }
  
  # DeltaTL_DiffA.Gns是在验证比较阶段，由nlambda不同的DeltaA获得的DeltaTL_ret,经过Fitness计算后得到的dataframe
  # DeltaTLs_nlambda.Gns是在验证比较阶段，由nlambda不同的DeltaA获得的DeltaTL,经过Fitness计算后得到的dataframe     # 二者区别：用ret/DeltaA获得Dataframe
  DeltaTL_DiffA.Gns <-  DeltaTLs_nlambda.Gns <-  vector('list',length(DeltaA_Ret))   # 是一个含有nlambda个Gns_df的list
  DeltaTL_Mtds.Gns <- vector('list',length(legend_DeltaAtoTL))   # DeltaTL_Mtds.Gns只含有forehead mtds DeltaTL
  { 
    original_dir <- getwd()
    folder_name <- paste0("DeltaTL_Ret of DiffA")
    if (!dir.exists(folder_name)) {dir.create(folder_name)}  # 创建文件夹
    setwd(folder_name)
  
    for( i in 1:length(DeltaA_Ret)){               # DeltaTL_DiffA是一个list，含有10个ret和10个λ_list
      DeltaTL_DiffA.Gns[[i]] <- Fitness.Est.lam2list(DeltaTL_DiffA[[3*i-2]], Tdelta, DeltaTL_DiffA[[3*i-1]])
      save_matrices_to_excel(DeltaTL_DiffA[[3*i-2]], paste0('DeltaTL_Ret of DiffA_',i,'.xlsx'))  # 要求要有后缀
      colnames(DeltaTL_DiffA.Gns[[i]])[-1] <- paste0("Avg_", colnames(DeltaTL_DiffA.Gns[[i]])[-1])
      
      DeltaTLs_nlambda.Gns[[i]] <- fitness.te(DeltaTL_DiffA[[3*i]] , Tdelta)
      colnames(DeltaTLs_nlambda.Gns[[i]]) <- colnames(DeltaTL_DiffA.Gns[[i]][-1])
  }
  # str( DeltaTL_DiffA.Gns)  # length = nlambda
  setwd(original_dir)
  writexl::write_xlsx(c(DeltaAtoTL.Gns, DeltaTL_DiffA.Gns), "Deltas_Mtd_Gns.xlsx")
  } # 创建文件夹放置这10个ret，并将10个ret变为Gns_df
  
  
  # DeltaAtoTL.Gns 和 DeltaTL_DiffA.Gns 一起画ROC&PR曲线
  DeltaAtoTL_PRAUC(DeltaAtoTL.Gns, legend_DeltaAtoTL, DeltaTL_DiffA.Gns,'DiffNet Near DeltaA')
  
  
  
  
  
  # 将分别选出来的DeltaTL.Gns都画在一张图上
  DeltaTL_Mtds.list <- list(delta_Dtrace_ret[[1]],Otc_AllDataNearA$DeltaTL, Otc_AllDataNearA$DeltaA_Est,Otc_OracDetNearA$DeltaTL, Otc_OracActualNearA$DeltaTL )
  for( i in 1:length(DeltaTL_Mtds.list)){
    DeltaTL_Mtds.Gns[[i]] <- fitness.te(DeltaTL_Mtds.list[[i]] , Tdelta)
    colnames(DeltaTL_Mtds.Gns[[i]]) <- colnames(DeltaTL_DiffA.Gns[[i]][-1])
  }
  save_matrices_to_excel(DeltaTL_Mtds.Gns, 'ForeHead_DeltaTL_Mtds_Gns.xlsx')
  DeltaAtoTL_PRAUC(DeltaTL_Mtds.Gns, legend_DeltaAtoTL, DeltaTLs_nlambda.Gns,'DeltaTLs')   # 自带.png后缀
  return(list(has_oracle = FALSE,u = 11))
  ##########################################################################
  ###############################上面两个并行可以合并成一个函数!###########################
  ##########################################################################
  
  
  
  
  
  
  
  
  ############################ 以下都需要修改 ############################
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







Parallel_Otc_Combined <- function(K, A.size, p, n.vec, tuning){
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
    setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_0212')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.DiffNet.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_STF_ADMM.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Big_Loop.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet.GGM.trans_rewrite.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/graph.generate.R')
  }
  valid_results  <- run_parallel_simulation(K,A.size,p,n.vec,tuning)
  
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
K <- 10; A.size <- 5; tuning = 'aic'; p <-100
n.vec <- c(200, rep(400, K));  

Parallel_Otc_Combined(K, A.size, p, n.vec, tuning)




############################ Circle_Runs #########################
tuning_vec <- c('aic')
p_values <- c(100, 200, 300)
for (tuning in tuning_vec){
  for (p in p_values) {
    # Parallel_Otc_Combined(K, A.size, p, n.vec, tuning)
  }
}

EndTime <- Sys.time()
Progress_Time <- EndTime - StartTime
print(Progress_Time)


rm(list = ls())
gc()


