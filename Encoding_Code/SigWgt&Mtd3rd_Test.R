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
    output_file_name <- paste0("SigWgt&Mtd3rd_Test_p=", p, "_A.size=", A.size, "_nT=", n.vec[1], "_nS=", n.vec[2], "_", timestamp)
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
  
  TADelta_Otc <- process_Dpmdtl_parallel(X, Y, nx.vec, ny.vec)
  Delta.list <- TADelta_Otc$Delta.list
  SigmaX.list <- TADelta_Otc$SigmaX.list
  SigmaY.list <- TADelta_Otc$SigmaY.list
  {save_matrices_to_excel(Delta.list,'Delta.list.xlsx')
    save_matrices_to_excel(SigmaX.list,'SigmaX.list.xlsx')
    save_matrices_to_excel(SigmaY.list,'SigmaY.list.xlsx')}
  
  A.orac.idx <- c(1:5)
  Sig_wgt <- delta.dtl.re.sig.wgt(SigmaX.list[c(1, A.orac.idx + 1)], SigmaY.list[c(1, A.orac.idx + 1)], n.vec[c(1, A.orac.idx + 1)], 
                                                      wgt.mtd.idx, rho, lam2 = NULL,nlambda = NULL, opt_needed = FALSE)
  DeltaA_Est_Sigwgt <- Sig_wgt$DeltaA_Est
  
  Mtd_3rd <- Mtd_3rd_MNO(SigmaX.list[[1]], SigmaY.list[[1]], DeltaA_Est_Sigwgt, n.vec[1], wgt.mtd.idx )
  list(Sig_wgt = Sig_wgt, Mtd_3rd = Mtd_3rd )
}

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
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1211')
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
K <- 10; A.size <- 5;n.vec <- c(100, rep(200, K));    # nx <- ny <- 60
Otc <- run_parallel_simulation(K, A.size, p=80, n.vec) 


