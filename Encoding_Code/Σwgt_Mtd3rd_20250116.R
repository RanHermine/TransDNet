# 将①所有的Σ加权；②Oracle_DetectedのΣ加权；代入到Dtrace，获得DeltaA_Est代入Mtd_3rd_MNO
#  要求这二者并行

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
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_0118')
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

K <- 10; A.size <- 5; p <- 20
n.vec <- c(100, rep(200, K));    # nx <- ny <- 60


###---------------------------- Funcs_Test -----------------------------###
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


K = 10; A.orac.idx <- c(2:7); TrueOracl_idx <- c(1:5)
index_list <- list(c(1:(K+1)), A.orac.idx, TrueOracl_idx)

cl <- length(index_list)
registerDoParallel(cl) 
Otc_AllwithOrac <- foreach(j = 1:length(index_list), .combine =c)%dopar%{
  library(openxlsx)
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')
  Otc_SigmaWgt <- delta.dtl.re.sig.wgt(SigmaX.list[index_list[[j]]], SigmaY.list[index_list[[j]]], n.vec[index_list[[j]]], 
                                       wgt.mtd.idx, rho, lam2 = NULL,nlambda = NULL, opt_needed = FALSE)
  lam2_Sigwgt.list <- Otc_SigmaWgt$lam2.list
  DiffRet_Sigwgt <- Otc_SigmaWgt$DiffNet.ret.list
  save_matrices_to_excel(DiffRet_Sigwgt, paste('DiffRet_Sigwgt_',j,'.xlsx'))
  
  DeltaA_Est <- Otc_SigmaWgt$DeltaA_Est
  Otc_DeltaNearA <- Mtd_3rd_MNO(SigmaX.list[[1]], SigmaY.list[[1]], DeltaA_Est, n.vec[1], wgt.mtd.idx )
  DiffNet.ret.list <- Otc_DeltaNearA$DiffNet.ret.list
  lam2_DiffNet <- Otc_DeltaNearA$lam2.list
  return(list(DiffRet_Sigwgt = DiffRet_Sigwgt, lam2_Sigwgt.list = lam2_Sigwgt.list,
              DiffNet.ret.list = DiffNet.ret.list, lam2_DiffNet = lam2_DiffNet))
}
Otc_AllDataDtrace <- Otc_AllwithOrac[c(1:4)]
Otc_OracDetNearA <- Otc_AllwithOrac[c(5:8)]
Otc_OracActualNearA <- Otc_AllwithOrac[c(9:12)]

str(Otc_AllDataDtrace)
cat('-------------------------\n')
str(Otc_OracDetNearA)
cat('-------------------------\n')
str(Otc_OracActualNearA)