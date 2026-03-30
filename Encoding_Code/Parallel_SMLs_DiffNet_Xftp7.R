

if(TRUE){
  packages <- c("parallel", "foreach", "doParallel","withr","ggplot2", "openxlsx", "dplyr", "igraph", 
                "abind", "MASS", "Matrix", "mvtnorm", "pROC", "writexl")
  
  # 指定一个自定义的库路径
  lib_path <- "/home/chenran/library"
  
  # install.packages("devtools", lib = lib_path)
  # library(devtools, lib = lib_path)
  # devtools::install_github("jjjiadong/MVDN")
  # library(MVDN, lib.loc = lib_path)
  
  # install.packages("https://cran.r-project.org/src/contrib/Archive/MASS/MASS_7.3-60.tar.gz", repos = NULL, type = "source", lib = "/home/chenran/library")
  # library(MASS, "/home/chenran/library")
  
  for (pkg in packages) {
    if (!require(pkg, character.only = TRUE, lib.loc = lib_path)) {
      install.packages(pkg, lib = lib_path)
      library(pkg, character.only = TRUE, lib.loc = lib_path)
    } else {
      library(pkg, character.only = TRUE, lib.loc = lib_path)
    }
  }
}
run_parallel_simulation <- function(i) {
  if(TRUE){
    library(parallel)
    library(foreach)
    library(doParallel)
    library(ggplot2)
    library(openxlsx)
    library(dplyr)
    library(MVDN)
    library(igraph)
    library(abind)
    library(MASS)
    library(Matrix)
    library(mvtnorm)
    library(pROC)
    library(writexl)
    setwd('/home/chenran/Outcome_Output')
    source('/home/chenran/Source_Code/Dtrace_Functions_revised.R')
    source('/home/chenran/Source_Code/Initial.DiffNet.R')
    source('/home/chenran/Source_Code/DiffNet_STF_ADMM.R')
    source('/home/chenran/Source_Code/DiffNet_Solu_3rd_4th_DTL.R')
    source('/home/chenran/Source_Code/DiffNet_Gen_4mtds_Big_Loop.R')
    source('/home/chenran/Source_Code/DiffNet.GGM.trans_rewrite.R')
    source('/home/chenran/Source_Code/Validation_DiffNet_TL.R')
    source('/home/chenran/Source_Code/graph.generate.R')
}
  if(TRUE){
    set.seed(123)  # 保证每次产生的seed.list不变
    seed.list <- sample(1:1000000, 1000, replace = FALSE)
    rto <- 1
    p <- 100; K <- 10 ; A.size <- 3; rho <- 1; NonOracle_Times <- 0;
    # delta.Dtrace.Orig.list <- delta.Dtrace.Auxi <- Tdelta.list <- TdeltaA.list<- list()
    delta.Dtrace.Orig.list <- list()
    lam2.inuse <- 0.0012; Cents <- 10; ratio.min <- 0.1; ratio.max <- 9.9
    stf.all.Gns <- admm.all.Gns <- Method_3rd_4th.all.Gns <- Dtrace.Orig.all.Gns <- BDiff.STF.all.Gns <- BDiff.ADMM.all.Gns <- DisRate.df <- data.frame()
    
    delta.Dtrace.Auxi <- TdeltaA.list <- list()
    nx.vec <- ny.vec <- c(500, rep(500, K))
    n.vec <- nx.vec + ny.vec
    
    seed1.X <- seed.list[[19]]
    seed1.Y <- seed.list[[06]]
    seed2.X <- seed.list[[4*i+1]]
    seed2.Y <- seed.list[[4*i+2]]
    seed3.X <- seed.list[[4*i+3]]
    seed3.Y <- seed.list[[4*i]]
  }
  Data.X <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.X, seed2.X, seed3.X, ntest = 100)
  X <- Data.X$X
  TThetaX <- Data.X$Theta0
  ThetaAX.list <- Data.X$ThetaA.list
  
  Data.Y <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.Y, seed2.Y, seed3.Y, ntest = 100)
  Y <- Data.Y$X
  TThetaY <- Data.Y$Theta0
  ThetaAY.list <- Data.X$ThetaA.list
  
  Tdelta <- TThetaY - TThetaX
  TdeltaA.list <- mapply(function(A, B) A - B, ThetaAY.list, ThetaAX.list, SIMPLIFY = FALSE)
  # cat(paste("这是第", i, "次实验\n"), file = "parallel_log.txt", append = TRUE)
  
  SigmaX.list <- SigmaY.list <- Delta.list <- list()
  for (j in 1:(K + 1)) {
    result <- process_Dpmdtl(X, Y, nx.vec, ny.vec, j)
    SigmaX.list[[j]] <- result$SigmaX
    SigmaY.list[[j]] <- result$SigmaY
    Delta.list[[j]] <- result$Delta
  }
  delta.Dtrace.Auxi[[i]]<- Delta.list[-1]
  Dtrace.Orig.Gns <- Fitness.Est(Delta.list[[1]], Tdelta, c('Dtrace.Orig'))
  ############################   此处有问题      ########################
  Dis_Once <- sapply(1:K, function(k) Mat.Norms(delta.Dtrace.Auxi[[i]][[k]], Delta.list[[1]])$L1_Infi_Mat_Minus_Tmat)
  
  Norms_Dts.delta <- Mat.Norms(Delta.list[[1]])$L1_Infi_Mat
  DisRate <- Dis_Once/Norms_Dts.delta
  A.orac.idx <- which(DisRate <= rto)
  
  A.orac.idx_str <- paste(A.orac.idx, collapse = ",")
  DisRate.df <- rbind(DisRate.df, c(i, DisRate, A.orac.idx_str))  # 将 DisRate 和 A.orac.idx_str 作为新行绑定到 DisRate.df 中
  DisLen <- ncol(DisRate.df)
  cat(paste("第",i,"次","DisRate.df的列数是", DisLen, "\n"), file = "parallel_log.txt", append = TRUE)
  colnames(DisRate.df) <- c("Times", paste0("DisRate_Auxi_Targ_", 1:K), 'Orac_Index')
  
  
  if (length(A.orac.idx) == 0) {
    return(list(has_oracle = FALSE,
                DisRate.df = DisRate.df))  # 返回一个标志，表示没有Oracle集
  } else {
    TdeltaA.list <- TdeltaA.list[A.orac.idx]
    A.orac.idx <- c(1, A.orac.idx + 1)
    Delta.list <- Delta.list[A.orac.idx]
    SigmaX.list <- SigmaX.list[A.orac.idx]
    SigmaY.list <- SigmaY.list[A.orac.idx]
    n.vec <- n.vec[A.orac.idx]
    nx.vec <- nx.vec[A.orac.idx]
    ny.vec <- ny.vec[A.orac.idx]
  }
  # cat(paste("这是第", i, "次实验\n"), file = "parallel_log.txt", append = TRUE)
  wgt.mtd <- 'num-diff'
  deltaTL_BDiffest.Otc <- delta.GGM.trans(Delta.list, SigmaX.list, SigmaY.list, n.vec, nx.vec,
                                          A.lambda = NULL, A.orac = NULL, wgt.mtd, 
                                          method = NULL, rho = 1, lam1 = NULL, lam2 = NULL,
                                          lam2.inuse, Cents, ratio.min, ratio.max)
  deltaTL.outcome.mtd <- deltaTL_BDiffest.Otc$delta.outcome.list 
  
  alpha.vec <- if (wgt.mtd == 'num') n.vec[-1]/sum(n.vec[-1]) else dis1_infi.wgt(TdeltaA.list, Tdelta, length(nx.vec[-1]), nx.vec[-1])
  
  BDiff.STF.Gns <- fitness.te(deltaTL_BDiffest.Otc$BDiff.est.stf, Tdelta - Reduce('+', mapply(function(A, B) A * B, TdeltaA.list, alpha.vec, SIMPLIFY = FALSE)))
  BDiff.ADMM.Gns <- fitness.te(deltaTL_BDiffest.Otc$BDiff.est.admm, Tdelta - Reduce('+', mapply(function(A, B) A * B, TdeltaA.list, alpha.vec, SIMPLIFY = FALSE)))
  
  lam2.list <- delta.TL.admm <- delta.TL.stf <- list()
  for (j in 1:(ratio.max*Cents+1)) {
    lam2.list[[j]] <- deltaTL.outcome.mtd[[1]][[j]]$lam2
    delta.TL.stf[[j]] <- deltaTL.outcome.mtd[[1]][[j]]$delta
    delta.TL.admm[[j]] <- deltaTL.outcome.mtd[[2]][[j]]$delta
  }
  # cat(paste("这是第",i, "次实验\n"), file = "parallel_log.txt", append = TRUE)
  stf.TL.Gns = Fitness.Est.lam2list(delta.TL.stf, Tdelta, lam2.list)
  # cat(paste("这是第",i, "次实验\n"), file = "parallel_log.txt", append = TRUE)
  
  admm.TL.Gns = Fitness.Est.lam2list(delta.TL.admm, Tdelta, lam2.list)
  Method_3rd_4th.Gns = Fitness.Est(deltaTL_BDiffest.Otc$delta.outcome.list[c(3, 4)], Tdelta, c('Dtl.re', 'Dtl.sigma.wgt'))
  
  list(
    has_oracle = TRUE,  # 标志是否有Oracle集
    BDiff.STF.Gns = BDiff.STF.Gns,
    BDiff.ADMM.Gns = BDiff.ADMM.Gns,
    stf.TL.Gns = stf.TL.Gns, 
    admm.TL.Gns = admm.TL.Gns, 
    Method_3rd_4th.Gns = Method_3rd_4th.Gns,
    Dtrace.Orig.Gns = Dtrace.Orig.Gns,
    DisRate.df = DisRate.df
  )
}




numCores <- detectCores() - 1
cl <- makeCluster(numCores)
registerDoParallel(cl)

Times <- 50
K <- 10   # 修改K时，主空间和分空间都需要变更


StartTime <- Sys.time(); 
result_list <- foreach(i = 1:Times,
                       # .combine = 'append',
                       .packages = c("parallel", "foreach", "doParallel", "ggplot2", "openxlsx", "dplyr", 
                                     "MVDN", "igraph", "abind", "MASS", "Matrix", "mvtnorm", "pROC", "writexl")) %dopar% {
                                       result <- run_parallel_simulation(i)
                                     }
EndTime <- Sys.time()
Progress_Time <- EndTime - StartTime
print(Progress_Time)

print(length(result_list))  #3,即Times
stopCluster(cl)



# cat(paste("这是第", "次实验\n"), file = "parallel_log.txt", append = TRUE)
# cat(paste("这里没有问题\n"), file = "parallel_log.txt", append = TRUE)

# 统计没有Oracle集的循环次数
# NonOracle_Times <- sum(result_list, function(x) !x$has_oracle)
# filtered_results <- Filter(function(x) x$has_oracle == TRUE, result_list)
cat(paste("这是第", "次实验\n"), file = "parallel_log.txt", append = TRUE)
valid_results <- Filter(function(x) x$has_oracle, result_list)  # 提取有效的结果并保存

Dtrace.Orig.all.Gns <- do.call(rbind, lapply(valid_results, function(x) x$Dtrace.Orig.Gns))

BDiff.STF.all.Gns <- do.call(rbind, lapply(valid_results, function(x) x$BDiff.STF.Gns))
BDiff.ADMM.all.Gns <- do.call(rbind, lapply(valid_results, function(x) x$BDiff.ADMM.Gns))
cat(paste("这是第", "次实验\n"), file = "parallel_log.txt", append = TRUE)

stf.TL.Gns <- do.call(rbind, lapply(valid_results, function(x) x$stf.TL.Gns))
admm.TL.Gns <- do.call(rbind, lapply(valid_results, function(x) x$admm.TL.Gns))

Method_3rd_4th.all.Gns <- do.call(rbind, lapply(valid_results, function(x) x$Method_3rd_4th.Gns))

Dtl_re.Gns <- Method_3rd_4th.all.Gns[Method_3rd_4th.all.Gns$Method == "Dtl.re", ]
Dtl_sigma_wgt.Gns <- Method_3rd_4th.all.Gns[Method_3rd_4th.all.Gns$Method == "Dtl.sigma.wgt", ]
DisRate.df <- do.call(rbind, lapply(result_list, function(x) x$DisRate.df))
print(ncol(DisRate.df))
print(length(c("Times", paste0("DisRate_Auxi_Targ_", 1:K), 'Orac_Index')))
# colnames(DisRate.df) <- c("Times", paste0("DisRate_Auxi_Targ_", 1:K), 'Orac_Index')

Combine_All_Results(BDiff.STF.all.Gns, BDiff.ADMM.all.Gns, stf.TL.Gns, admm.TL.Gns, Dtl_re.Gns, Dtl_sigma_wgt.Gns, Dtrace.Orig.all.Gns, DisRate.df, output_file = "Combined_Results.xlsx")

# if(NonOracle_Times == Times){
#   stop('These Auxiliary studies cannot be Transfered!')
# }


  
  
  
  
  
  
  
  
  
  
  
  
  
