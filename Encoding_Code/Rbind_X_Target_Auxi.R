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
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Outcome_Output')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_Functions_revised.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.diffnetΔ.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Δ&BDiff_stf&ADMM.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Δ_Solu_3rd_4th_DTL.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Δの4 Gen_mtds_Big_Loop.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/delta.GGM.trans_rewrite.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_Δ_TL.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/MVDN_Code/graph.generate.R')
}


DiffNet_Data_Combined <- data.frame()
Dtrace.Orig.all.Gns <- data.frame()

Dts.Target.Gns <- function(i){
  if(TRUE){
    setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Outcome_Output')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_Functions_revised.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.diffnetΔ.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Δ&BDiff_stf&ADMM.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Δ_Solu_3rd_4th_DTL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Δの4 Gen_mtds_Big_Loop.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/delta.GGM.trans_rewrite.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_Δ_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/MVDN_Code/graph.generate.R')
  }

  if(TRUE){
    set.seed(213)  # 保证每次产生的seed.list不变
    seed.list <- sample(1:1000000, 1000, replace = FALSE)
    p <- 100; K <- 10; A.size <- 3; NonOracle_Times <- 0;
    # delta.Dtrace.Orig.list <- list()
    #  lam2.inuse的范围需要扩大；
    lam2.inuse <- 0.0012; Cents <- 10; ratio.min <- 0.1; ratio.max <- 9.9
    Dtrace.Orig.all.Gns  <- data.frame()
    nx.vec <- ny.vec <- c(250, rep(500, K))
    n.vec <- nx.vec + ny.vec
  }
  seed1.X <- seed.list[[19]];   seed1.Y <- seed.list[[06]];
  seed2.X <- seed.list[[4*i+1]];   seed2.Y <- seed.list[[4*i+2]];
  seed3.X <- seed.list[[4*i+3]];   seed3.Y <- seed.list[[4*i]];
  
  Data.X <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.X, seed2.X, seed3.X, ntest = 100)
  X <- Data.X$X
  TThetaX <- Data.X$Theta0; ThetaAX.list <- Data.X$ThetaA.list   
  # X.test <- Data.X$X.test
  
  Data.Y <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.Y, seed2.Y, seed3.Y, ntest = 100)
  Y <- Data.Y$X
  TThetaY <- Data.Y$Theta0
  Y.test <- Data.Y$X.test; ThetaAY.list <- Data.Y$ThetaA.list
  Tdelta <- TThetaY - TThetaX
  TdeltaA.list <- mapply(function(A, B) A - B, ThetaAY.list, ThetaAX.list, SIMPLIFY = FALSE)
  
  SigmaX.list <- SigmaY.list <- Delta.list <- list()  # ; Delta.list.Orac <-<- list()
  for (j in 1:(K + 1)) {      # 当p很大时，Dtrace本身就要算好久
    result <- process_Dpmdtl(X, Y, nx.vec, ny.vec, j)
    SigmaX.list[[j]] <- result$SigmaX
    SigmaY.list[[j]] <- result$SigmaY
    Delta.list[[j]] <- result$Delta
  }
  # delta.Dtrace.Orig.list[[i]] <- Delta.list[[1]]   
  # print(length(delta.Dtrace.Orig.list))        #####此处打印长度
  # cat(paste("这是第",i,"次Dts.Target.Gns循环\n"), file = "parallel_log.txt", append = TRUE)
  
  Dtrace.Orig.Gns <- Fitness.Est(Delta.list[1], Tdelta, c('Dtrace.Orig'));  Dtrace.Orig.Gns <- Dtrace.Orig.Gns[!is.na(Dtrace.Orig.Gns$TDR), ]
  return(Dtrace.Orig.Gns)
}


Dts_Data_Bind.Gns <- function(i){
  if(TRUE){
    setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Outcome_Output')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_Functions_revised.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.diffnetΔ.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Δ&BDiff_stf&ADMM.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Δ_Solu_3rd_4th_DTL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Δの4 Gen_mtds_Big_Loop.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/delta.GGM.trans_rewrite.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_Δ_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/MVDN_Code/graph.generate.R')
  }
  Dtrace.Orig.all.Gns <- data.frame()
  if(TRUE){
    set.seed(213)  # 保证每次产生的seed.list不变
    seed.list <- sample(1:1000000, 1000, replace = FALSE)
    p <- 100; K <- 10; A.size <- 3; rho <- 1; rto <- 1; NonOracle_Times <- 0;
    delta.Dtrace.Auxi <- list()
    nx.vec <- ny.vec <- c(250, rep(500, K))
    n.vec <- nx.vec + ny.vec
  }
  seed1.X <- seed.list[[19]];   seed1.Y <- seed.list[[06]];
  seed2.X <- seed.list[[4*i+1]];   seed2.Y <- seed.list[[4*i+2]];
  seed3.X <- seed.list[[4*i+3]];   seed3.Y <- seed.list[[4*i]];
  
  Data.X <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.X, seed2.X, seed3.X, ntest = 100)
  X <- Data.X$X
  TThetaX <- Data.X$Theta0;
  
  Data.Y <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.Y, seed2.Y, seed3.Y, ntest = 100)
  Y <- Data.Y$X
  TThetaY <- Data.Y$Theta0
  Tdelta <- TThetaY - TThetaX
  
  SigmaX.list <- SigmaY.list <- Delta.list <- list()
  for (j in 1:(K + 1)) {
    result <- process_Dpmdtl(X, Y, nx.vec, ny.vec, j)
    SigmaX.list[[j]] <- result$SigmaX
    SigmaY.list[[j]] <- result$SigmaY
    Delta.list[[j]] <- result$Delta
  }
  delta.Dtrace.Auxi[[i]]<- Delta.list[-1]
  Dtrace.Orig.Gns <- Fitness.Est(Delta.list[1], Tdelta, c('Dtrace.Orig'))
  
  Dtrace.Orig.Gns <- Dtrace.Orig.Gns[complete.cases(Dtrace.Orig.Gns), ]
  # cat(paste("第", i, "次实验没有问题\n"), file = "parallel_log.txt", append = TRUE)
  Dis_Once <- sapply(1:K, function(k) Mat.Norms(delta.Dtrace.Auxi[[i]][[k]], Delta.list[[1]])$L1_Infi_Mat_Minus_Tmat)
  
  Norms_Dts.delta <- Mat.Norms(Delta.list[[1]])$L1_Infi_Mat
  DisRate <- Dis_Once/Norms_Dts.delta
  A.orac.idx <- which(DisRate <= rto)
  
  
##########只将Oracle的数据rbind起来
  A.orac.idx <- c(1, A.orac.idx + 1)
  A.orac.idx <- A.orac.idx[1:4]
  # nx.vec <- nx.vec[A.orac.idx]
  # ny.vec <- ny.vec[A.orac.idx]
  # n.vec <- n.vec[A.orac.idx]

  ################# 可能是下面有问题##############
  # X_combined <- Y_combined <- NULL  ########
  X_combined <- matrix(ncol = ncol(X), nrow = 0)
  Y_combined <- matrix(ncol = ncol(Y), nrow = 0)
  for( t in A.orac.idx){
    startX <- if (t == 1) 1 else sum(nx.vec[1:(t-1)]) + 1
    endX <- sum(nx.vec[1:t])
    startY <- if (t == 1) 1 else sum(ny.vec[1:(t-1)]) + 1
    endY <- sum(ny.vec[1:t])
    X_segment <- X[startX:endX, , drop = FALSE]
    Y_segment <- Y[startY:endY, , drop = FALSE]
    

    
    # 将截取的片段rbind组合
    X_combined <- rbind(X_combined, X_segment)
    Y_combined <- rbind(Y_combined, Y_segment)
  }
  if(all(X_combined == 0)){
    cat(paste("第", i, "次X_combined是零矩阵\n"), file = "parallel_log.txt", append = TRUE, fileEncoding = "UTF-8")
  }
  if(all(Y_combined == 0)){
    cat(paste("第", i, "次Y_combined是零矩阵\n"), file = "parallel_log.txt", append = TRUE, fileEncoding = "UTF-8")
  }
  ###########都不是零矩阵################
  
  # 将矩阵转换为数据框，输出在本地一个xlsx文件里
  {
    X_df <- as.data.frame(X_combined)
    Y_df <- as.data.frame(Y_combined)
    
    wb <- createWorkbook()
    addWorksheet(wb, "X_df")
    writeData(wb, sheet = "X_df", X_df)
    addWorksheet(wb, "Y_df")
    writeData(wb, sheet = "Y_df", Y_df)
    # saveWorkbook(wb, file = "X_Y_combined_df.xlsx", overwrite = TRUE)  
  }
  
  
  Dtl.re <- Dpmdtl(X_combined, Y_combined, correlation=TRUE, tuning="bic")
  SigmaX_combined <- Dtl.re$SigmaX
  SigmaY_combined <- Dtl.re$SigmaY
  ret_combined.list <- Dtl.re$Dpmdtl
  n.vec <- n.vec[A.orac.idx]
  n <- sum(n.vec)
  penalty <- log(n)
  DeltaBest.idx <- dpmdtl.ic(SigmaX_combined, SigmaY_combined,  ret_combined.list, n, penalty)[[6]]

  Delta_Data_Bind <- ret_combined.list[DeltaBest.idx]
  if(all(Delta_Data_Bind[[1]] == 0)){
    cat(paste("第", i, "次Delta_Data_Bind是零矩阵\n"), file = "parallel_log.txt", append = TRUE, fileEncoding = "UTF-8")
  }  
  
  # 假设 Delta_Data_Bind[[1]] 是一个矩阵或数据框
  addWorksheet(wb,"DiffNet_Data_Bind")
  writeData(wb,sheet = "DiffNet_Data_Bind", Delta_Data_Bind[[1]] )
  saveWorkbook(wb, file = "X_Y_combined_df.xlsx", overwrite = TRUE)  
  
  DiffNet_Data_Combined.Gns <- Fitness.Est(Delta_Data_Bind, Tdelta, c('Delta_Data_Combinded'))

  # DiffNet_Data_Combined.Gns <- DiffNet_Data_Combined.Gns[complete.cases(DiffNet_Data_Combined.Gns), ]
  cat(paste("第", i, "次实验没有问题\n"), file = "parallel_log.txt", append = TRUE)
  # cat(paste("第", i, "次实验DiffNet_Data_Combined.Gns的行数是:",nrow(DiffNet_Data_Combined.Gns),"\n"), file = "parallel_log.txt", append = TRUE)
  
  return(DiffNet_Data_Combined.Gns)
}





#########主函数#########
numCores <- detectCores() - 1
cl <- makeCluster(numCores)
registerDoParallel(cl)

Times <- 200
K <- 10   # 修改K时，主空间和分空间都需要变更


StartTime <- Sys.time();
Dts.Target.Gns.list <- foreach(i = 101:Times,
                               # .combine = 'append',
                               .packages = c("parallel", "foreach", "doParallel", "ggplot2", "openxlsx", "dplyr",
                                             "MVDN", "igraph", "abind", "MASS", "Matrix", "mvtnorm", "pROC", "writexl")) %dopar% {
                                               result <- Dts.Target.Gns(i)
                                             }


Dts_Data_Bind.Gns.list <- foreach(i = 1:Times,
                                  # .combine = 'append',
                                  .packages = c("parallel", "foreach", "doParallel", "ggplot2", "openxlsx", "dplyr", 
                                                "MVDN", "igraph", "abind", "MASS", "Matrix", "mvtnorm", "pROC", "writexl")) %dopar% {
                                                  Dts_Data_Bind.Gns(i)
                                                }

EndTime <- Sys.time()
Progress_Time <- EndTime - StartTime
print(Progress_Time)

on.exit(stopCluster(cl))
# 筛去最终结果中的NULL元素，Negate即对元素取反
Dts_Data_Bind.Gns.list <- Filter(Negate(is.null), Dts_Data_Bind.Gns.list)
Dts.Target.Gns <- do.call(rbind, lapply(Dts.Target.Gns.list, function(x)  x))
Dts_Data_Bind.Gns <- do.call(rbind, lapply(Dts_Data_Bind.Gns.list, function(x) x))

cat(paste("最终合并后Dts_Data_Bind.Gns的行数是:",nrow(Dts_Data_Bind.Gns),"\n"), file = "parallel_log.txt", append = TRUE)

wb <- createWorkbook()
addWorksheet(wb, "Dts.Target.Gns")
writeData(wb, sheet = "Dts.Target.Gns", Dts.Target.Gns)

addWorksheet(wb, "Dts_Data_Bind.Gns")
writeData(wb, sheet = "Dts_Data_Bind.Gns", Dts_Data_Bind.Gns)

saveWorkbook(wb, file = "Combined_or_Not_Otc.xlsx", overwrite = TRUE)





















# if (is.null(X_combined)) {
#   X_combined <- X_segment
# } else {
#   X_combined <- rbind(X_combined, X_segment)
# }
# 
# if (is.null(Y_combined)) {
#   Y_combined <- Y_segment
# } else {
#   Y_combined <- rbind(Y_combined, Y_segment)
# }


# cat(paste("第", i, "次实验X的行数是:",dim(X)[[1]],"\n"), file = "parallel_log.txt", append = TRUE)
# cat(paste("第", i, "次实验Y的行数是:",dim(Y)[[1]],"\n"), file = "parallel_log.txt", append = TRUE)
# 
# 
# cat(paste("第", i, "次实验X_combined的行数是:",dim(X_combined)[[1]],"\n"), file = "parallel_log.txt", append = TRUE)
# cat(paste("第", i, "次实验Y_combined的行数是:",dim(Y_combined)[[1]],"\n"), file = "parallel_log.txt", append = TRUE)



