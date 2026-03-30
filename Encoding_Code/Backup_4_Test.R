{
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
  # setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Outcome_Output')
  # source('C:/Users/13597/Desktop/Fruit-Gen/Difdtl_code/R/Functionsnew.R')
  setwd('C:/Users/13597/Desktop/DiffNetΔ.Simuls_Otc/4_Test')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Dtrace_Functions_revised.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Initial.diffnetΔ.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Δ&BDiff_stf&ADMM.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Δ_Solu_3rd_4th_DTL.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Δの4 Gen_mtds_Big_Loop.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/delta.GGM.trans_rewrite.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Validation_Δ_TL.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/MVDN_Code/graph.generate.R')
  
}
{
  seed.list <- c(48261, 83947, 16783, 46201, 29340, 74829, 51432, 95037, 31824, 68091, 
                 23517, 74960, 40183, 58620, 91234, 71504, 12378, 43729, 89267, 60415, 
                 29047, 53091, 78135, 65403, 14982, 98361, 47215, 31702, 60831, 25194, 
                 79438, 14367, 92581, 56012, 34690, 17829, 60184, 83729, 26493, 71056, 
                 10983, 95420, 63572, 28743, 59281, 17263, 49503, 37148, 80491, 24350, 
                 57832, 13579, 63948, 92831, 46720, 32184, 70316, 91847, 15723, 48561, 
                 62093, 24971, 89320, 37482, 14507, 50983, 63194, 28704, 76329, 91472, 
                 52031, 18094, 64527, 93820, 39476, 10752, 58392, 72619, 34108, 48935, 
                 25983, 67140, 82453, 93710, 56402, 31749, 78206, 60413, 94027, 38192, 
                 51260, 17934, 67051, 81946, 26417, 50328, 95763, 31480, 60291, 74913)
  
  
  Times <- 2; p <- 20; K <- 5; A.size <- 3; delta.Dtrace.Orig.list <- delta.Dtrace.Auxi <- Tdelta.list <- TdeltaA.list<- list()
  nx.vec <- ny.vec <- c(100, rep(300, K)); n.vec <- nx.vec + ny.vec
  lam2.inuse <- 0.012; Cents <- 5
  stf.all.Gns <- admm.all.Gns <- Method_3rd_4th.all.Gns <- Dtrace.Orig.all.Gns <- BDiff.STF.all.Gns <- BDiff.ADMM.all.Gns <-  data.frame()
}


StartTime <- Sys.time()
for (i in 1:Times) {
  seed <- seed.list[i+30]
  
  Data.X <- Data.Generation(K, A.size, nx.vec, p, graph = "scale-free", m = 2, seed, ntest = 100)
  X <- Data.X$X
  TThetaX <- Data.X$Theta0
  X.test <- Data.X$X.test
  
  Data.Y <- Data.Generation(K, A.size, ny.vec, p, graph = "scale-free", m = 2, seed + 3, ntest = 100)
  Y <- Data.Y$X
  TThetaY <- Data.Y$Theta0
  Y.test <- Data.Y$X.test
  Tdelta <- TThetaY - TThetaX
  Tdelta.list[[i]] <- Tdelta
  
  SigmaX.list <- SigmaY.list <- Delta.list <- list()
  for (j in 1:(K + 1)) {      # 当p很大时，Dtrace本身就要算好久
    result <- process_Dpmdtl(X, Y, nx.vec, ny.vec, j)
    SigmaX.list[[j]] <- result$SigmaX
    SigmaY.list[[j]] <- result$SigmaY
    Delta.list[[j]] <- result$Delta
  }
  delta.Dtrace.Orig.list[[i]] <- Delta.list[[1]]   
  print(length(delta.Dtrace.Orig.list))        #####此处打印长度
  delta.Dtrace.Auxi[[i]]<- Delta.list[-1]
  deltaTL_BDiffest.Otc <- delta.GGM.trans(Delta.list, SigmaX.list, SigmaY.list, n.vec, nx.vec,
                                          A.lambda = NULL, A.orac = NULL, wgt.mtd, 
                                          method = NULL, rho = 1, lam1 = NULL, lam2 = NULL,
                                          lam2.inuse, Cents)
  
  deltaTL.outcome.mtd <- deltaTL_BDiffest.Otc$delta.outcome.list 
  lam2.list <- delta.TL.admm <- delta.TL.stf <- list()
  for (j in 1:(1.5*Cents)) {
    lam2.list[[j]] <- deltaTL.outcome.mtd[[1]][[j]]$lam2
    delta.TL.stf[[j]] <- deltaTL.outcome.mtd[[1]][[j]]$delta
    delta.TL.admm[[j]] <- deltaTL.outcome.mtd[[2]][[j]]$delta
  }
  # print(i)
  # print(length(delta.Dtrace.Orig.list))
  # str(delta.Dtrace.Orig.list)
  # str(Tdelta)
  # delta.Dtrace.Orig.list会记录Times次实验的Δ.Dtrace，Tdelta是第i次的TΔ，需要一一对应起来_之后会rbind
  Dtrace.Orig.Gns <- Fitness.Est(delta.Dtrace.Orig.list[i], Tdelta, c('Dtrace.Orig'));  Dtrace.Orig.Gns <- Dtrace.Orig.Gns[!is.na(Dtrace.Orig.Gns$TDR), ]
  stf.TL.Gns <- Fitness.Est.lam2list(delta.TL.stf, Tdelta, lam2.list)
  admm.TL.Gns <- Fitness.Est.lam2list(delta.TL.admm, Tdelta, lam2.list)
  Method_3rd_4th.Gns <- Fitness.Est(deltaTL.outcome.mtd[c(3, 4)], Tdelta, c('Dtl.re', 'Dtl.sigma.wgt'))
  
  Dtrace.Orig.all.Gns <- rbind(Dtrace.Orig.all.Gns, Dtrace.Orig.Gns)
  stf.all.Gns <- rbind(stf.all.Gns, stf.TL.Gns)
  admm.all.Gns <- rbind(admm.all.Gns, admm.TL.Gns)
  Method_3rd_4th.all.Gns <- rbind(Method_3rd_4th.all.Gns, Method_3rd_4th.Gns)
}
EndTime <- Sys.time()
Progress_Time <- EndTime - StartTime
print(Progress_Time)
#### Dtrace的Goodnessの计算存在问题

{
  # 定义需要处理的数据框和输出文件名的列表
  Contents_list <- list(
    stf.all.Gns = stf.TL.Gns,
    admm.all.Gns = admm.TL.Gns
  )
  STF_ADMM.Otc.xlsx(Contents_list, "STF_ADMM.Otc.xlsx")
  
  # 提取 Dtl_re.Gns 和 Dtl_sigma_wgt.Gns 数据框并写入各指标均值
  Dtl_re.Gns <- Method_3rd_4th.all.Gns[Method_3rd_4th.all.Gns$Method == "Dtl.re", ]
  Dtl_sigma_wgt.Gns <- Method_3rd_4th.all.Gns[Method_3rd_4th.all.Gns$Method == "Dtl.sigma.wgt", ]
  Dtl.re_sigma.wgt.Otc.xlsx(Dtl_re.Gns, Dtl_sigma_wgt.Gns, "Dtl.3rd_4th_Otc.xlsx")
}
Save.Gns_no_lam2.xlsx(Dtrace.Orig.all.Gns, "Dtrace_Orig_all_Gns.xlsx")




# length(Tdelta.list)  # 5
# length(Delta.list)   # 6
# str(delta.Dtrace.Orig.list)
# str(delta.Dtrace.Auxi)
# delta.Dtrace.Orig.list
# delta.Dtrace.Auxi
# 计算每一次循环中Delta.list中auxiΔ对应TargΔ之间的距离



###############################################################3
Dis.Targ_Auxi.Times <- DisRate.Times <- A.orac.Times <-list(); Norms_Dts.delta <-  numeric(K)
# Norms_Dts.delta[i]是第i次重复实验中，Dtrace估计のΔ.targ.hat自身范数
# Dis.Targ_Auxi.Times将会是含有Times个长度为K的数值向量
##  其中の数值向量[i]是Dtrace估计出来的Δ.auxi.hat与Δ.targ.hat之间的距离

# 检查矩阵列表本身是否存在问题
# for(j in 1:Times){
#   for( i in 1:K){
#     print('delta.Dtrace.Auxi[[j]][[i]]')
#     str(delta.Dtrace.Auxi[[j]][[i]])
#     print(class(delta.Dtrace.Auxi[[j]][[i]]))
#     print('delta.Dtrace.Orig.list[[j]]')
#     str(delta.Dtrace.Orig.list[[j]])
#     print(class(delta.Dtrace.Orig.list[[j]]))
#   }
#   }


# source('/home/chenran/SourceのCode/Validation_Δ_TL.R')

rto <- 0.7; NonZeroSum_TDeltaDts <- numeric(Times)
for(j in 1:Times){
  Dis_Once <- numeric(K)  
  for( k in 1:K){
    # 计算第j次重复实验中，Δ.diff.k = Δ.auxi.k-Δ.targ，计算Δ.diff的范数，即计算二者之间的距离
    Dis_Once[k] <- Mat.Norms(delta.Dtrace.Auxi[[j]][[k]], delta.Dtrace.Orig.list[[j]])$L1_Infi_Mat_Minus_Tmat
  }
  # print(Dis_Once)
  Dis.Targ_Auxi.Times[[j]] <- Dis_Once
  # 计算第j次重复实验中，Δ.targ自身的大小，最为比对的基准
  Norms_Dts.delta[j] <- Mat.Norms(delta.Dtrace.Orig.list[[j]])$L1_Infi_Mat
  # 计算 delta.Dtrace.Orig.list[[j]] 中非零元素的个数
  NonZeroSum_TDeltaDts[j] <- sum(delta.Dtrace.Orig.list[[j]] != 0)
  # 通过获取Δ.diff.k占Δ.targ自身的比率，即通过比率排序和阈值划定，来确定A.orac
  DisRate <- Dis_Once/Norms_Dts.delta[j]
  DisRate.Times[[j]] <- DisRate
  # OracA用于记录每一次重复实验中，可被视作Oracle的研究集合
  A.orac.Times[[j]] <- which(DisRate <= rto)
  # print(DisRate)
  # print(A.orac.Times[[j]])
}
print(Norms_Dts.delta)
print(NonZeroSum_TDeltaDts)

#  将DisRate.Times 写入xlsx文件
{
  # 将 DisRate.Times 转换为数据框，并添加 Times_次序数 列
  DisRate.Times.df <- do.call(rbind, lapply(1:length(DisRate.Times), function(i) {
    cbind(Times = i, as.data.frame(t(DisRate.Times[[i]])))
  }))
  colnames(DisRate.Times.df) <- c("Times", paste0("DisRate_Auxi_Targ_", 1:K))
  # 添加A.orac.Times到原数据框内
  DisRate.Times.df$Oracle_Seq <- sapply(A.orac.Times, function(x) paste(x, collapse = ","))
  write_xlsx(DisRate.Times.df, path = "DisRate_AOrac_Times.xlsx")
}

##############获取每次重复实验中的Oracle.set，然后呢？##################






# #########################绘制ROC曲线#####################
# file_Curve <- "/home/chenran/SourceのCode/Files_Generated/Outcome_Output/STF_ADMM.Otc.xlsx"  # 请将此路径替换为您的文件路径
# Paint_ROC.Curve(file_Curve, 1)   # 1表示据sheet_1st 绘制ROC曲线
# Paint_ROC.Curve(file_Curve, 2)   # 2表示据sheet_2nd 绘制ROC曲线







# max(apply(abs(mat),2,sum))     # 计算L1,∞范数












