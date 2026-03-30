# Simulation_Δ_script


{setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated')
source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Δ&BDiff_stf&ADMM.R')
source('C:/Users/13597/Desktop/Fruit-Gen/Trans-CLIME模拟/CLIME-opt.R')
source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/delta.GGM.trans_rewrite.R')
source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Dtrace_Functions_revised.R')  # Dtrace原函数_经过修改
# source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Func_Test_Spec.R')
dyn.load("C:/Users/13597/Desktop/各种安装包和文件/dtl.c相关文件/dtl.dll")
source('C:/Users/13597/Desktop/Fruit-Gen/MVDN_Code/graph.generate.R')
source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Validation_Δ_TL.R')


library(abind)
library(MASS)
library(Matrix)
library(mvtnorm)
library(MVDN)
library(ggplot2)
library(pROC)  

}



Data.Generation <- function(K, A.size, n.vec, p, graph = "scale-free", m = 2, seed = 1212, ntest = 100) {
  set.seed(seed)
  # 生成初始的 Theta 矩阵
  Theta <- graph.generate(p, graph = graph, m = m)
  Theta <- diag(max(0.1 - min(eigen(Theta)$values), 0), p) + Theta  # 调整最小特征值
  Sig <- solve(Theta)
  X <- rmvnorm(n.vec[1], rep(0, p), sigma = Sig)

  Theta.out <- diag(1, p)
  Omega.vec <- numeric(K)  # 初始化 Omega.vec
  for (k in 1:K) {
    if (k <= A.size) {
      Delta.k <- matrix(rbinom(p^2, size = 1, prob = 0.1) * runif(p^2, -1/p, 1/p), ncol = p)
      Sig.k <- (diag(1, p) + Delta.k) %*% Sig 
      Sig.k <- (Sig.k + t(Sig.k)) / 2
      if (min(eigen(Sig.k)$values) < 0.05) {
        Sig.k <- Sig.k + diag(0.1 - min(eigen(Sig.k)$values), p)
      }
      X <- rbind(X, rmvnorm(n.vec[k + 1], rep(0, p), sigma = Sig.k))
    } else {
      # 生成 Delta.out 并计算 Sig.k
      Delta.out <- diag(1, p) + matrix(rbinom(p^2, size = 1, prob = 0.1) * 0.4, ncol = p)
      Sig.k <- (diag(1, p) + Delta.out) %*% Sig
      Sig.k <- (Sig.k + t(Sig.k)) / 2
      if (min(eigen(Sig.k)$values) < 0.05) {
        Sig.k <- Sig.k + diag(0.1 - min(eigen(Sig.k)$values), p)
      }
      X <- rbind(X, rmvnorm(n.vec[k + 1], rep(0, p), sigma = Sig.k))
    }
    Omega.vec[k] <- max(colSums(abs(diag(1, p) - Sig.k %*% Theta)))
  }
  cat(Omega.vec, '\n')
  list( X = X, Theta0 = Theta, X.test = rmvnorm(ntest, rep(0, p), sigma = Sig), Omega.l1 = max(Omega.vec))
}


p <- 100; K <- 5; A.size <- 3
nx.vec <- c(120,rep(300,K)); ny.vec <- c(120,rep(300,K)); n.vec <- nx.vec + ny.vec 

Data.X <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed = 9759, ntest = 100)
X <- Data.X$X
TThetaX <- Data.X$Theta0  #TThetaX即True Θ.X
X.test <- Data.X$X.test

Data.Y<- Data.Generation(K, A.size, ny.vec, p, graph = "scale-free", m = 2, seed = 0634, ntest = 100)  # 有几个参数需要和X_DataGen相同
Y <- Data.Y$X
TThetaY <- Data.Y$Theta0  #TThetaY即True Θ.Y，表示Σy的逆矩阵
Y.test <- Data.Y$X.test 

Tdelta <- TThetaY-TThetaX  # 真实Δ
sum(Tdelta!=0)

source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Validation_Δ_TL.R')
source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Dtrace_Functions_revised.R')  # Dtrace原函数_经过修改
StartTime <- Sys.time()
# SigmaX.list和SigmaY.list直接通过Dpmdtl求得Cor矩阵，再内部调用L1_dts函数生成Δ
SigmaX.list <- SigmaY.list<- Delta.list <- list()
StartTime <- Sys.time()    ##记录并计算此次计算的时长
for (i in 1:(K+1)){
  result <- process_Dpmdtl(X, Y, nx.vec, ny.vec, i)
  SigmaX.list[[i]] <- result$SigmaX
  SigmaY.list[[i]] <- result$SigmaY
  Delta.list[[i]]  <- result$Delta
}
EndTime <- Sys.time()
ElapsedTime <- EndTime - StartTime
ElapsedTime


DeltaOld.list <- Delta.list
#########测试是否生成成功###############
# sum(Tdelta!=0)  # 非零个数，直接关系到TPR和FDR
# sum(Tdelta.auxi!=0)
# 找到矩阵中零矩阵的索引
zero_matrix_indices <- find_zero_matrices_idx(Delta.list)
zero_matrix_indices

############SigmaX.list、SigmaY.list和Delta.list生成成功################################################################################################
{source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Initial.diffnetΔ.R')
source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/delta.GGM.trans_rewrite.R')
source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Validation_Δ_TL.R')
source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Δ_Solu_3rd_4th_DTL.R')
source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Δの4 Gen_mtds_Big_Loop.R')
}
Delta.list <- DeltaOld.list
lam2.inuse <-  0.0015   # 修改stf和admm中λ2的取值
deltaTL.outcome.mtd <- delta.GGM.trans(Delta.list, SigmaX.list, SigmaY.list, n.vec, nx.vec,  #Y是健康组，X是患病组
                                       A.lambda = NULL, A.orac = NULL,wgt.mtd = 'num', method = NULL, rho = 1,lam1 = NULL, lam2 = NULL,
                                       lam2.inuse)  # 这个lam2需要值代入
# deltaTL.outcome.mtd[[1]]   # Soft_Threshold_Func
# deltaTL.outcome.mtd[[2]]   # ADMM
# deltaTL.outcome.mtd[[3]]   # Σα·Δk.TL
# deltaTL.outcome.mtd[[4]]   # SigmaX.list和SigmaY.list加权后Dtrace加工
# # 

# deltaTL.outcome.mtd是个列表，第一和第二个元素都是列表，列表各自包含20个子列表，第一个元素是个Δ矩阵，第二个元素是个numeric数值
# dim(deltaTL.outcome.mtd[[3]])     # 10×10

# 将STF和ADMM所有的Δ全部汇聚在一起；
lam2.list <- delta.TL.admm <- delta.TL.stf <- list()
for(i in 1:20){
  lam2.list[[i]] <- deltaTL.outcome.mtd[[1]][[i]]$lam2
  delta.TL.stf[[i]] <- deltaTL.outcome.mtd[[1]][[i]]$delta
  delta.TL.admm[[i]] <- deltaTL.outcome.mtd[[2]][[i]]$delta
}

zero_matrix_indices_stf <- find_zero_matrices_idx(delta.TL.stf)
print(paste('delta.TL.stfの零矩阵', zero_matrix_indices_stf))
zero_matrix_indices_admm <- find_zero_matrices_idx(delta.TL.admm)
print(paste('delta.TL.admm の零矩阵', zero_matrix_indices_admm))
###############################估计优度检验 Goodness of fitness test ######################################
delta.TL.stf_minus_Tdelta <- lapply(delta.TL.stf, function(mat_list,mat2) mat_list- mat2, Tdelta )
delta.TL.admm_minus_Tdelta <- lapply(delta.TL.admm, function(mat_list,mat2) mat_list- mat2, Tdelta )
# delta.TL.stf_minus_Tdelta
# delta.TL.admm_minus_Tdelta

#  判断delta.TL.admm_minus_Tdelta矩阵中绝对值小于等于1e-3的元素个数
# for ( i in 1:20){
#   cat(sum(abs(delta.TL.stf_minus_Tdelta[[i]] )<1e-3))
#   if(i<20)(cat(','))
# }
# 
# for ( i in 1:20){
#   cat(sum(abs(delta.TL.admm_minus_Tdelta[[i]] )<1e-3))
#   if(i<20)(cat(','))
# }

# U.list <- lapply(seq_along(delta.TL.stf), function(i) delta.TL.stf[[i]] - delta.TL.admm[[i]])
# zero_matrix_indices <- find_zero_matrices_idx(U.list)
# zero_matrix_indices

# 获得Δ.TL后，与Δ.True作比较，二者都转化为0-1矩阵，算出TPR/TNR/TDR/FDR/F1
# 比较这四种方法的估计优度，内部将Δ转化为0-1矩阵后算TPR,TNR,TDR,FDR（假阳性率）和F1,FDR和F1 
stf.TL.Gns <- Fitness.Est.lam2list(delta.TL.stf, Tdelta, lam2.list)
admm.TL.Gns <- Fitness.Est.lam2list(delta.TL.admm, Tdelta, lam2.list)
Method_3rd_4th.Gns <- Fitness.Est(deltaTL.outcome.mtd[c(3,4)], Tdelta, c('Dtl.re','Dtl.sigma.wgt'))

# 比Pure_Dtrace的效果好太多
stf.TL.Gns 
admm.TL.Gns
Method_3rd_4th.Gns$fitness.otc
sum(abs(Tdelta)>1e-3)   # 所有非零元素的绝对值都大于1e-3





delta.Dtrace <- list(); delta.Dtrace[[1]] <- DeltaOld.list[[1]]
######直接检验Δ.Dtrace与Tdelta的估计优度
delta.Dtrace.Gns <- Fitness.Est(delta.Dtrace, Tdelta, 'Dtrace')
delta.Dtrace.Gns    




#  绘制AUC曲线
# 对stf.TL.Gns和admm.TL.Gns逐一绘制
plot_roc_curve(stf.TL.Gns , title = "My ROC Curve", color = "red")
plot_roc_curve(admm.TL.Gns , title = "My ROC Curve", color = "red")



source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Validation_Δ_TL.R')
# 二者比较绘制
plot_dual_roc_curve(stf.TL.Gns, admm.TL.Gns, label1 = "STF", label2 = "ADMM", title = "ROC Curve: STF vs ADMM", color1 = "blue", color2 = "red")





# stf.TL.Gns, admm.TL.Gns






######输出多个测量指标值"Max Abs Error", "L1 Norm Element-wise", "Matrix L1 Norm", "Spectral Norm", "Frobenius Norm", "Nuclear Norm"#######################
# method.vec <- c('Soft Threshold','ADMM','Dtl.re','Dtl.sigma.wgt') 

# dim(Tdelta);  dim(delta.TL.admm[[1]])   # 从左往右运行代码
# STF_norm_diff <- Calc_err_mtc(delta.TL.stf, Tdelta, lam2.list)
# ADMM_norm_diff <- Calc_err_mtc(delta.TL.admm, Tdelta, lam2.list)
# STF_norm_diff
# ADMM_norm_diff

# Mtd.all.norm_diff_3rd <- calc_err_Singlam(deltaTL.outcome.mtd[[3]], Tdelta, lam2 = 'NULL')
# Mtd.all.norm_diff_4th <- calc_err_Singlam(deltaTL.outcome.mtd[[4]], Tdelta, lam2 = 'NULL')
# Mtd.all.norm_diff_3rd
# Mtd.all.norm_diff_4th2


#########################以下是示例################################




