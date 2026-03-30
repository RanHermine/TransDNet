# 2024-08-25-周日
# 吴尘染_金融研究院_应用统计

# Circle_To be improved
# 1. 如何确定多个Δ.auix中与Δ0.hat相近的标准？__Done
# 2. 对于近的，即设置为A.orac集，怎么处理？__或许处理好了Oracle，能提高TDR
# 3. 生成横跨整个坐标轴的ROC曲线，不同λ2.inuse的取值，多次循环的结果全部rbind一起，最后STF和ADMM合并画一个ROC
# 4. 制成和Dtrace_paper一样的图表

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

# if(FALSE){
#   set.seed(123)  # 保证每次产生的seed.list不变
#   seed.list <- sample(1:1000000, 1000, replace = FALSE)
#   # Times <- 20 ;
#   p <- 20; K <- 5; A.size <- 3; rho <-1; NonOracle_Times <- 0;
#   # delta.Dtrace.Orig.list <- delta.Dtrace.Auxi <- Tdelta.list <- TdeltaA.list<- list()
#   delta.Dtrace.Orig.list <- list()
#   lam2.inuse <- 0.0012; Cents <- 10; ratio.min <- 0.1; ratio.max <- 9.9
#   stf.all.Gns <- admm.all.Gns <- Method_3rd_4th.all.Gns <- Dtrace.Orig.all.Gns <- BDiff.STF.all.Gns <- BDiff.ADMM.all.Gns <- DisRate.df <- data.frame()
# }


run_parallel_simulation <- function(i) {
  # cat("这是第", i, "次实验\n")
  # cat(paste("这是第", i, "次实验\n"), file = "parallel_log.txt", append = TRUE)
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
    set.seed(1203)  # 保证每次产生的seed.list不变
    seed.list <- sample(1:1000000, 1000, replace = FALSE)
    rto <- 1
    p <- 200; K <- 10 ; A.size <- 3; rho <- 1; NonOracle_Times <- 0;
    # delta.Dtrace.Orig.list <- delta.Dtrace.Auxi <- Tdelta.list <- TdeltaA.list<- list()
    delta.Dtrace.Orig.list <- list()
    lam2.inuse <- 0.0012; Cents <- 10; ratio.min <- 0.1; ratio.max <- 9.9
    stf.all.Gns <- admm.all.Gns <- Method_3rd_4th.all.Gns <- BDiff.STF.all.Gns <- BDiff.ADMM.all.Gns <- DisRate.df <- data.frame()
    
    delta.Dtrace.Auxi <- TdeltaA.list <- list()
    nx.vec <- ny.vec <- c(250, rep(500, K))
    n.vec <- nx.vec + ny.vec
    
    seed1.X <- seed.list[[19]]
    seed1.Y <- seed.list[[06]]
    seed2.X <- seed.list[[8*i+1]]  # Oracle sets' seed
    seed2.Y <- seed.list[[8*i+2]]
    seed3.X <- seed.list[[8*i+3]]  # NonOracle sets' seed
    seed3.Y <- seed.list[[8*i]]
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
  Dtrace.Orig.Gns <- Fitness.Est(Delta.list[1], Tdelta, c('Dtrace.Orig'))
  Dtrace.Orig.Gns <- Dtrace.Orig.Gns[complete.cases(Dtrace.Orig.Gns), ]
  list(Dtrace.Orig.Gns = Dtrace.Orig.Gns,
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

Dtrace.Orig.all.Gns <- do.call(rbind, lapply(result_list, function(x) x$Dtrace.Orig.Gns))
cat(paste("最终的nrow(Dtrace.Orig.all.Gns)是", nrow(Dtrace.Orig.all.Gns), "\n"), file = "parallel_log.txt", append = TRUE)
write.xlsx(Dtrace.Orig.all.Gns, file = "Dtrace_Orig_Gns.xlsx", rowNames = FALSE)
























