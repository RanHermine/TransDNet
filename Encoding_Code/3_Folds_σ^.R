# 2024-08-23周五
# 吴尘染_金融研究院_应用统计


# 若要放入Xftp7中，需要修改Dtrace_Functions_revised.R和DiffNet_Gen_4mtds_Big_Loop.R中的dll后缀为so

# Circle_To be improved
# 1. 如何确定多个Δ.auix中与Δ0.hat相近的标准？__Done
# 2. 对于近的，即设置为A.orac集，怎么处理？__或许处理好了Oracle，能提高TDR
# 3. 生成横跨整个坐标轴的ROC曲线，不同λ2.inuse的取值，多次循环的结果全部rbind一起，最后STF和ADMM合并画一个ROC
# 4. 制成和Dtrace_paper一样的图表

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
  # setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_4_Test')
  # setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Outcome_Output_Demo')
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_1009')
  # setwd('/home/chenran/Outcome_Output')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.DiffNet.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_Functions_revised.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_STF_ADMM.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/dtl_TL_Solus.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_Gen_4mtds_Big_Loop.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet.GGM.trans_rewrite.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/MVDN_Code/graph.generate.R')
}

# list('STF','ADMM','Dtl.re','Dtl.Sig_wgt','Dts.Oracle','DeltaA.MNO.Dts')

p=100
i=7
K <- 6
A.size <-3
n.vec <- c(200, rep(400, K))     # nx <- ny <- 50
###---------------------------- Funcs_Test -----------------------------###
# run_parallel_simulation <- function(i,K,A.size,p,n.vec) {
# cat("这是第", i, "次实验\n")
# cat(paste("这是第", i, "次实验\n"), file = "parallel_log.txt", append = TRUE)
if(TRUE){
  set.seed(0619)  # 保证每次产生的seed.list不变
  seed.list <- sample(1:100, 100, replace = FALSE)
  rto <- 1.5; rho <- 1
  delta.Dtrace.Orig.list <- list()
  Cents <- 1; ratio.min <- 0.9; ratio.max <- 1
  stf.all.Gns <- admm.all.Gns <- Method_3rd_4th.all.Gns <- BDiff.STF.all.Gns <- BDiff.ADMM.all.Gns <- DisRate.df <- data.frame()
  
  delta.Dtrace.Auxi <- TdeltaA.list <- list()
  nx.vec <- ny.vec <- n.vec/2
  
  seed1.X <- seed.list[[91]]
  seed1.Y <- seed.list[[73]]
  seed2.X <- seed.list[[5*i+1]]
  seed2.Y <- seed.list[[5*i+2]]
  seed3.X <- seed.list[[5*i+3]]
  seed3.Y <- seed.list[[5*i]]
}
# Data.X <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.X, seed2.X, seed3.X, ntest = 100)
Data.X <- Data.Generation.IG(K, A.size, nx.vec, p, graph = "small-world", m = 2, seed1.X, seed2.X, seed3.X, ntest = 100)
X <- Data.X$X
TThetaX <- Data.X$Theta0
ThetaAX.list <- Data.X$ThetaA.list

# Data.Y <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed1.Y, seed2.Y, seed3.Y, ntest = 100)
Data.Y <- Data.Generation.HG(TThetaX,K, A.size, nx.vec, p, graph = "small-world", m = 2, seed1.Y, seed2.Y, seed3.Y, ntest = 100)
Y <- Data.Y$X
TThetaY <- Data.Y$Theta0
ThetaAY.list <- Data.X$ThetaA.list

Tdelta <- TThetaY - TThetaX
TdeltaA.list <- mapply(function(A, B) A - B, ThetaAY.list, ThetaAX.list, SIMPLIFY = FALSE)
# cat(paste("这是第", i, "次实验\n"), file = "parallel_log.txt", append = TRUE)

# ### ------------对X和Y直接做Dtrace _包括Target & Auxi-------------###

# Dts.Data_Pooled <- Dpmdtl(Y[1:sum(ny.vec[1:A.size]), ],X[1:sum(ny.vec[1:A.size]), ], correlation=TRUE, tuning='bic')
# DiffNet_Data_Pooled.Gns <- Fitness.Est.lam2list(Dts.Data_Pooled$Dpmdtl, Tdelta, Dts.Data_Pooled$lambda)
# 
SigmaX.list <- SigmaY.list <- Delta.list <- list()
for (j in 1:(K + 1)) {
  result <- process_Dpmdtl(Y=Y, X=X, nx.vec, ny.vec, j)
  SigmaX.list[[j]] <- result$SigmaX
  SigmaY.list[[j]] <- result$SigmaY
  Delta.list[[j]] <- result$Delta
  if(j == 1){
    print('开始进行Dtrace初始运算')
    #  计算Target数据集的Gns
    DiffNet_Dts.list <- result$ret.Dts.list
    lam2_Dts_list <- result$lam2.Dts.list
  }
}  
sorted_indices <- order(lam2_Dts_list)    # 首先获取 lam2_Dts_list 的排序索引
lam2_Dts_list <- lam2_Dts_list[sorted_indices]    # 使用排序索引对 lam2_Dts_list 进行排序
DiffNet_Dts.list <- DiffNet_Dts.list[sorted_indices]     # 使用相同的排序索引对 DiffNet_Dts.list 进行排序

# 获得Dtrace对Target数据集的λ2.list和DiffNet.list,将其与Tdelta做比较
DiffNet_Dts.Gns <- Fitness.Est.lam2list(DiffNet_Dts.list, Tdelta, lam2_Dts_list)
# DiffNet_Dts.Gns <- DiffNet_Dts.Gns[complete.cases(DiffNet_Dts.Gns), ]

delta.Dtrace.Auxi[[i]]<- Delta.list[-1]
Dis_Once <- sapply(1:K, function(k) Mat.Norms(delta.Dtrace.Auxi[[i]][[k]], Delta.list[[1]])$L1_Infi_Mat_Minus_Tmat)

Norms_Dts.delta <- Mat.Norms(Delta.list[[1]])$L1_Infi_Mat
print(paste('Norms_Dts.delta is',Norms_Dts.delta,', sqrt(log(n)/p) is', sqrt(log(n.vec[1])/p) ))

DisRate <- Dis_Once/Norms_Dts.delta
DisRate <- c(Norms_Dts.delta,DisRate)
A.orac.idx <- which(DisRate <= rto)
A.orac.idx <- A.orac.idx[order(DisRate[A.orac.idx])]

A.orac.idx_str <- paste(A.orac.idx, collapse = ",")
DisRate.df <- rbind(DisRate.df, c(i, DisRate, A.orac.idx_str))  # 将 DisRate 和 A.orac.idx_str 作为新行绑定到 DisRate.df 中
colnames(DisRate.df) <- c("Times", 'Norms_Dts.delta',paste0("DisRate_Auxi_Targ_", 1:K), 'Orac_Index')

A.orac.idx <- A.orac.idx[-1]
if(F){
  if (length(A.orac.idx) < 3 ) {
    return(list(has_oracle = FALSE,
                Norms_Dts.delta = Norms_Dts.delta,
                DisRate.df = DisRate.df))  # 返回一个标志，表示没有Oracle集
  } else {
    A.orac.idx <- A.orac.idx[1:3]   ####只取前三个Auxi_Studies
    TdeltaA.list <- TdeltaA.list[A.orac.idx]
    A.orac.idx <- c(1, A.orac.idx + 1)
    
    Delta.list <- Delta.list[A.orac.idx]
    SigmaX.list <- SigmaX.list[A.orac.idx]
    SigmaY.list <- SigmaY.list[A.orac.idx]
    n.vec <- n.vec[A.orac.idx]
    nx.vec <- nx.vec[A.orac.idx]
    ny.vec <- ny.vec[A.orac.idx]
  }
}
if(T){
  # A.orac.idx <- c(1:A.size)
  A.orac.idx <- c(1:A.size)
  A.orac.idx <- c(1, A.orac.idx + 1)
  TdeltaA.list <- TdeltaA.list[A.orac.idx[-1]]
  Delta.list <- Delta.list[A.orac.idx]
  SigmaX.list <- SigmaX.list[A.orac.idx]
  SigmaY.list <- SigmaY.list[A.orac.idx]
  n.vec <- n.vec[A.orac.idx]
  nx.vec <- nx.vec[A.orac.idx]
  ny.vec <- ny.vec[A.orac.idx]
}
# print(sum(ny.vec[1:A.size]))
# Dts.Data_Pooled <- Dpmdtl(Y[1:sum(ny.vec[1:(A.size+1)]), ],X[1:sum(ny.vec[1:(A.size+1)]), ], correlation=TRUE, tuning='bic')
Dts.Data_Pooled <- Dpmdtl(Y,X, correlation=TRUE, tuning='bic')
DiffNet_Data_Pooled.Gns <- Fitness.Est.lam2list(Dts.Data_Pooled$Dpmdtl, Tdelta, Dts.Data_Pooled$lambda)

print("已经完成TL准备工作")
# ### ------------对X.Target和Y.Target做三折法，获得一个Oracle半径核心值σ^,by Dtrace_DiffNet -------------## #

wb <- createWorkbook()
for(u in seq_along(Delta.list)){
  sheet_name <- paste0('sheet',u)
  addWorksheet(wb,sheet_name)
  writeData(wb,sheet_name,Delta.list[[u]])
}
saveWorkbook(wb,file = 'Delta_list_matrixes.xlsx',overwrite = T)



# install.packages('glmtrans')

  
    ### ————————————————— 利用Σx、Σy来确定Oracle集 --------------- ###
  


  
  
  
  
  
  
  
  
  
  
  

###---------------------------- Crunch_Area -----------------------------###
options(error = NULL)

K <- 10
A.size <- 7
# n.vec <- c(40, rep(60, K))     # nx <- ny <- 50
# n.vec <- c(100, rep(200, K))   # nx <- ny <- 100
# n.vec <- c(200, rep(400, K))   # nx <- ny <- 100
n.vec <- c(300, rep(600, K))   # nx <- ny <- 100
# n.vec <- c(400, rep(800, K))   # nx <- ny <- 200
# n.vec <- c(600, rep(1200, K))    # nx <- ny <- 200
# n.vec <- c(1000, rep(2000, K)) # nx <- ny <- 500

StartTime <- Sys.time(); 
print(StartTime)
###----------------------------Once_Crunch p Differs -----------------------------###
# Parallel_Otc_Combined(K,A.size,p=20,n.vec)   # p = 20
# Parallel_Otc_Combined(K,A.size,p=50,n.vec)   # p = 20
# Parallel_Otc_Combined(K,A.size,p=100,n.vec)   # p = 100
# Parallel_Otc_Combined(K,A.size,p=120,n.vec)   # p = 120
# Parallel_Otc_Combined(K,A.size,p=150,n.vec)   # p = 150
# Parallel_Otc_Combined(K,A.size,p=180,n.vec)   # p = 180
# Parallel_Otc_Combined(K,A.size,p=200,n.vec)   # p = 200
# Parallel_Otc_Combined(K,A.size,p=300,n.vec)   # p = 300
# Parallel_Otc_Combined(K,A.size,p=500,n.vec)   # p = 500
# Parallel_Otc_Combined(K,A.size,p=1000,n.vec)   # p = 1000


# 
# for(A.size in c(3,5,7,9)){
#   n.vec <- c(100, rep(200, K))   # nx <- ny <- 100
#   Parallel_Otc_Combined(K,A.size,p=150,n.vec)   # p = 150
# }


EndTime <- Sys.time()
Progress_Time <- EndTime - StartTime
print(Progress_Time)


rm(list = ls())
gc()

getwd()
###---------------------------- 在ROC和PR上注明λ2.bm的大小 -----------------------------###

