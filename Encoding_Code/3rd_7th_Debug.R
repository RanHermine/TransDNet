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
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1111')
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

Mtd_3rd_MNO <- function(SigmaX.list, SigmaY.list, n.vec, wgt.mtd.idx)  
{
  K <- length(n.vec)-1
  nx.vec<- ny.vec <- n.vec/2
  wgt_otc <- Sig_Weight(SigmaX.list, SigmaY.list, K, nx.vec, ny.vec, wgt.mtd.idx)
  SigmaX.A.wgt <- wgt_otc$SigmaX.A.wgt
  SigmaY.A.wgt <- wgt_otc$SigmaY.A.wgt
  tuning = 'aic'
  Otc <- Dpmdtl.revised(SigmaX.A.wgt, SigmaY.A.wgt,nsum = sum(n.vec),   
                        lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                        rho=NULL,shrink=NULL,prec=0.001,
                        tuning=tuning, C = 1)
  ret <- Otc$Dpmdtl
  cat(paste(Otc$lambda),'\n')
  ############ Undone ##########
  # 将ret写进xlsx
  wb <- createWorkbook()
  addWorksheet(wb, 'SigmaX.A.wgt')
  writeData(wb, 'SigmaX.A.wgt', SigmaX.A.wgt)
  addWorksheet(wb, 'SigmaY.A.wgt')             # SigmaX.A.wgt和SigmaY.A.wgt一切正常
  writeData(wb, 'SigmaY.A.wgt', SigmaY.A.wgt)
  for (i in seq_along(ret)) {
    sheet_name <- paste0("Matrix_", i)
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet_name, ret[[i]])}
  saveWorkbook(wb, "Mtd3rd_Ret.xlsx", overwrite = TRUE)
  
  Targ_opt <- switch(tuning, ## default is "none"
                     none=NA,
                     aic=dpmdtl.ic(SigmaX.list[[1]],SigmaY.list[[1]],ret,n.vec[1],2),
                     bic=dpmdtl.ic(SigmaX.list[[1]],SigmaY.list[[1]],ret,n.vec[1],log(n.vec[1])),
                     nbic=dpmdtl.ic(SigmaX.list[[1]],SigmaY.list[[1]],ret,n.vec[1],2*log(n.vec[1])/(n.vec[1])))
  
  DeltaA_Est <- ret[[Targ_opt[1]]]   # 获得了最优的Δ
  cat('DeltaA_Est is\n')
  print(DeltaA_Est)
  
  DeltaTL_oTC <- Dpmdtl.MNO(SigmaX.list[[1]], SigmaY.list[[1]],nsum = n.vec[1],   # nsum = n1+n0
                            lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                            rho=NULL,shrink=NULL,prec=0.001,
                            tuning=tuning, DeltaA_Est, C = 1)
  DiffNet.ret.list <- DeltaTL_oTC$Dpmdtl
  lam2.list <- DeltaTL_oTC$lambda
  return(list(DiffNet.ret.list = DiffNet.ret.list, lam2.list = as.numeric(lam2.list), DeltaA_Est = DeltaA_Est))   
}


K <- 10; A.size <- 5; p= 20
n.vec <- c(200, rep(400, K))   # nx <- ny <- 60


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
  save_matrices_to_excel(ThetaX.list,'ThtaX.list.xlsx')
  save_matrices_to_excel(ThetaY.list,'ThtaY.list.xlsx')
} # 1015のdata_Gen_Method


Otc <- Dpmdtl(X, Y, lambda=NULL, nlambda=10, lambda.min.ratio=NULL,
              rho=NULL, shrink=NULL, prec=0.001, correlation=FALSE, tuning="aic")
cat(paste(Otc$lambda),'\n')
ret <- Otc$Dpmdtl
wb <- createWorkbook()
for (i in seq_along(ret)) {
  sheet_name <- paste0("Matrix_", i)
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, ret[[i]])}
saveWorkbook(wb, "X_Y_Ret.xlsx", overwrite = TRUE)


TADelta_Otc <- process_Dpmdtl_parallel(X, Y, nx.vec, ny.vec)
Delta.list <- TADelta_Otc$Delta.list
SigmaX.list <- TADelta_Otc$SigmaX.list
SigmaY.list <- TADelta_Otc$SigmaY.list


A.orac.idx <- c(1:5)
Mtd_3rd_Otc <-  Mtd_3rd_MNO(SigmaX.list[c(1, A.orac.idx + 1)], SigmaY.list[c(1, A.orac.idx + 1)], n.vec[c(1, A.orac.idx + 1)], wgt.mtd.idx )






