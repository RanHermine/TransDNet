# 实证分析 empirical analysis

library(this.path)
library(parallel)
library(doParallel)
Encoding_Code_path <- dirname(this.path())
Sys.setenv(Encoding_Code_path = Encoding_Code_path)

instance_data_path <- file.path(dirname(Encoding_Code_path), "实证分析数据")
source(file.path(Encoding_Code_path, 'Orig_loss_Func', 'Dtrace_Functions_revised.R'))
source(file.path(Encoding_Code_path, 'empirical_analysis_quotes.R'))
source(file.path(Encoding_Code_path, 'Funcs_0227.R'))

source(file.path(Encoding_Code_path, 'Orig_loss_Func', 'Validation_DiffNet_TL.R'))
out_dir <- file.path(dirname(Encoding_Code_path), 'Files_Generated', 'Files_Gen_260212', '实例结果01')

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
setwd(out_dir)

# 加载并提取数据到全局环境
peking_env <- new.env()
load(file.path(instance_data_path, "PekingAdhdData.rdata"), envir = peking_env)

library(openxlsx)
write.xlsx(lapply(peking_env$TDC, as.data.frame), "output.xlsx")


kki_env <- new.env()
load(file.path(instance_data_path, "KKIAdhdData.rdata"), envir = kki_env)

neuro_env <- new.env()
load(file.path(instance_data_path, "NeuroIMAGEAdhdData.rdata"), envir = neuro_env)

nyu_env <- new.env()
load(file.path(instance_data_path, "NUYadhdData.rdata"), envir = nyu_env)

ohsu_env <- new.env()
load(file.path(instance_data_path, "OHSUAdhdData.rdata"), envir = ohsu_env)






TDC_peking <- peking_env$TDC
ADHD_peking <- peking_env$ADHD

TDC_kki <- kki_env$TDC
ADHD_kki<- kki_env$ADHD

TDC_neuro <- neuro_env$TDC
ADHD_neuro<- neuro_env$ADHD

TDC_nyu <- nyu_env$TDC
ADHD_nyu<- nyu_env$ADHD

TDC_ohsu <- ohsu_env$TDC
ADHD_ohsu<- ohsu_env$ADHD

# 将list(df)变成R_weighted
list_df_to_Rweight <- function(list_df) {
  
  mat_list <- lapply(list_df, as.matrix)
  R_list <- lapply(mat_list, cor)
  avg_R <- Reduce('+', R_list) / length(R_list)
  
  return(list(avg_R = avg_R, mat_list = mat_list))
}

# 作为target集
peking_TDC_grp<- list_df_to_Rweight(TDC_peking)
Rw_peking_TDC <- peking_TDC_grp$avg_R
mat_list_peking_TDC <- peking_TDC_grp$mat_list

peking_ADHD_grp<- list_df_to_Rweight(ADHD_peking)
Rw_peking_ADHD <- peking_ADHD_grp$avg_R
mat_list_peking_ADHD <- peking_ADHD_grp$mat_list

# 作为辅助集  内部
kki_TDC_grp<- list_df_to_Rweight(TDC_kki)
Rw_kki_TDC <- kki_TDC_grp$avg_R
mat_list_kki_TDC <- kki_TDC_grp$mat_list

kki_ADHD_grp<- list_df_to_Rweight(ADHD_kki)
Rw_kki_ADHD <- kki_ADHD_grp$avg_R
mat_list_kki_ADHD <- kki_ADHD_grp$mat_list


neuro_TDC_grp<- list_df_to_Rweight(TDC_neuro)
Rw_neuro_TDC <- neuro_TDC_grp$avg_R
mat_list_neuro_TDC <- neuro_TDC_grp$mat_list

neuro_ADHD_grp<- list_df_to_Rweight(ADHD_neuro)
Rw_neuro_ADHD <- neuro_ADHD_grp$avg_R
mat_list_neuro_ADHD <- neuro_ADHD_grp$mat_list


nyu_TDC_grp<- list_df_to_Rweight(TDC_nyu)
Rw_nyu_TDC <- nyu_TDC_grp$avg_R
mat_list_nyu_TDC <- nyu_TDC_grp$mat_list

nyu_ADHD_grp<- list_df_to_Rweight(ADHD_nyu)
Rw_nyu_ADHD <- nyu_ADHD_grp$avg_R
mat_list_nyu_ADHD <- nyu_ADHD_grp$mat_list

ohsu_TDC_grp<- list_df_to_Rweight(TDC_ohsu)
Rw_ohsu_TDC <- ohsu_TDC_grp$avg_R
mat_list_ohsu_TDC <- ohsu_TDC_grp$mat_list

ohsu_ADHD_grp<- list_df_to_Rweight(ADHD_ohsu)
Rw_ohsu_ADHD <- ohsu_ADHD_grp$avg_R
mat_list_ohsu_ADHD <- ohsu_ADHD_grp$mat_list


  
X.list <- list(mat_list_peking_TDC, mat_list_kki_TDC, mat_list_neuro_TDC, mat_list_nyu_TDC, mat_list_ohsu_TDC)
Y.list <- list(mat_list_peking_ADHD, mat_list_kki_ADHD, mat_list_neuro_ADHD, mat_list_nyu_ADHD, mat_list_ohsu_ADHD)

RX.list <- list(Rw_peking_TDC, Rw_kki_TDC, Rw_neuro_TDC, Rw_nyu_TDC, Rw_ohsu_TDC)
RY.list <- list(Rw_peking_ADHD, Rw_kki_ADHD, Rw_neuro_ADHD, Rw_nyu_ADHD, Rw_ohsu_ADHD)

nx.vec <- sapply(X.list, length)
ny.vec <- sapply(Y.list, length)

#定义基本变量
p = ncol(RX.list[[1]])
tuning = 'aic'
K = length(RX.list)-1
correlation = 'True'
rho = 1
CDeltaA = 4
CMNO = max(2*CDeltaA*p/ny.vec[1], 2*CDeltaA) 
wgt.mtd <- 'num-diff'





# 对辅助集进行排序
Otc_Dtrace_Multi <-empirical_Dpmdtl_parallel(RX.list, RY.list, nx.vec, ny.vec, tuning, CDeltaA)
DeltaTA_Dtrace.list <- Otc_Dtrace_Multi$Delta.list
DeltaRet_TargDtrace <- Otc_Dtrace_Multi$Delta_Dtrace_ret
DeltaLambda_TargDtrace <- Otc_Dtrace_Multi$lambda_Dtrace

MatBinary.list <- lapply(DeltaTA_Dtrace.list, function(x) {(abs(x) > 1e-3) * 1L })   # 将非零元素强制转化为1
MatBinary.list <- lapply(MatBinary.list[-1], function(x) MatBinary.list[[1]]-x)
Sparsity_Diff <- sapply(MatBinary.list, Matrix::nnzero)   # 非零元素个数vec

cat(order(Sparsity_Diff), Sparsity_Diff)


#####################################################################################
############################### 交叉验证- 获取可迁移集  #############################
#####################################################################################

num_cores <- detectCores()
cl <- makeCluster(num_cores)
clusterExport(cl, "Encoding_Code_path")
clusterEvalQ(cl, {
  library(openxlsx)
  library(doParallel)
  source(file.path(Encoding_Code_path, 'Funcs_0227.R'))
  source(file.path(Encoding_Code_path, 'Orig_loss_Func','Dtrace_Functions_revised.R'))
  # source(file.path(Encoding_Code_path, 'Orig_loss_Func','Validation_DiffNet_TL.R'))
  source(file.path(Encoding_Code_path, 'empirical_analysis_quotes.R'))
  
})
registerDoParallel(cl)        # 只看部分Oracle和NonOracle 

CV_Auxi_lossvec <- foreach(j = 1:K, .combine=c)%dopar%{
  set.seed(sample(1:10000, 1))
  AuxiCV_Matloss_260225(X.list=X.list, Y.list=Y.list, nx.vec=nx.vec, ny.vec=ny.vec, K =K, deltaTarg =Delta_Dtrace.list[[1]], 
                      Sparsity_Diff=Sparsity_Diff, CDeltaA=CDeltaA, CMNO=CMNO, rho=rho, j=j, correlation=correlation, 
                      tuning = tuning, lam2 = NULL, lambda = NULL, nlambda = 10,lambda.min.ratio = NULL,shrink=NULL,prec=0.001)
}

stopCluster(cl)
loss_values <- vector('list', K)

loss_values[1:K] <- CV_Auxi_lossvec[1:K]
OracDet_7ValLoss_df <- data.frame(do.call(rbind, loss_values))
colnames(OracDet_7ValLoss_df) <-  c('Index',"max", "l1", "l1_row", "spectral", "Frob", "Nuclear", 'ValMean', 'std_err')



################# C0Clarify_Cluster_OracleDetetct  #############
# 找出三折交叉验证中最小值的索引，注意这是采用了前j个辅助集，且辅助集的序号还在Sparsity_Diff中
ValMean <- OracDet_7ValLoss_df$ValMean
min_idx <- which.min(ValMean)
std_err <- OracDet_7ValLoss_df$std_err[min_idx]
sigma_num <- 1

val_range_single_std <- c(ValMean[min_idx] - sigma_num*std_err, ValMean[min_idx] + sigma_num*std_err)
within_range_idx <- which(ValMean >= val_range_single_std[1] & ValMean <= val_range_single_std[2])
max_within_range_idx <- ifelse(length(within_range_idx) > 0, max(within_range_idx), min_idx)
A.orac.idx <- order(Sparsity_Diff)[1:max_within_range_idx]  # order只返回索引
A.orac.idx <- as.integer(c(1, 1+A.orac.idx))

cat('valmean_vec是', paste(ValMean, collapse = ' '), '\n')
cat('valloss_range是', paste(val_range_single_std, collapse = ' '), '\n')
cat('有', paste(within_range_idx, collapse = ''), '处于范围内', '\n')
cat('前', max_within_range_idx, '个辅助样本可迁移', '\n')


#####################################################################################
################## 对可迁移集进行基于迁移学习的差异网络分析步骤 #####################
#####################################################################################


wgt_otc <- Sig_Weight(SigmaX.list=RX.list[A.orac.idx], SigmaY.list=RY.list[A.orac.idx], nx.vec=nx.vec[A.orac.idx], 
                      ny.vec=ny.vec[A.orac.idx], wgt.mtd.idx=2)
RX.A.wgt <- wgt_otc$SigmaX.A.wgt            # 没有和TargetΣ进行最后一步的数量加权
RY.A.wgt <- wgt_otc$SigmaY.A.wgt
nsum <- nx.vec[A.orac.idx]+ny.vec[A.orac.idx]
Otc_SigmaWgt <- Dpmdtl.revised(SigmaX=RX.A.wgt, SigmaY=RY.A.wgt, nsum = nsum[1], lambda=NULL,nlambda=10,
                               lambda.min.ratio=0.04, rho=rho, shrink=1.5, prec=0.01, tuning=tuning, Cmax=CDeltaA) 
DeltaA_Ret <- Otc_SigmaWgt$Dpmdtl
lambdaA_Ret <- Otc_SigmaWgt$lambda




# DeltaTL.list <- lambdaTL.list <- vector('list',length(DeltaA_Ret))
# # 这里能不能再开10个线程，加快速度
# for(i in 1:length(DeltaA_Ret)){
#   DeltaA_Est <- DeltaA_Ret[[i]]
#   Otc_DeltaΔTL <- Dpmdtl_0304(SigmaX=RX.list[[1]], SigmaY=RY.list[[1]], nsum = nx.vec[1]+ny.vec[1],   # nsum = n1+n0
#                               lambda=lambdaA_Ret, nlambda=5,lambda.min.ratio=0.3, rho=rho,shrink=1.5,prec=0.005,     # 继续沿用ΔA产生的λ
#                               tuning=tuning, Cmax=CMNO, DeltaA_Est=DeltaA_Est, retname = 'empirical_analysis_TDN')
#   DeltaTL.list[[i]] <- Otc_DeltaΔTL$Dpmdtl[[Otc_DeltaΔTL$opt[5]]]   #以max范数选一个ΔA附近的Δ,不固定选取的idx
#   lambdaTL.list[[i]] <- Otc_DeltaΔTL$lambda[Otc_DeltaΔTL$opt[5]]
# }

Bias_correct_DeltaTLs <- DeltaTL_parallel(RX.list, RY.list, nx.vec, ny.vec, DeltaA_Ret, lambdaA_Ret, 
                             rho, tuning, CMNO)
DeltaTL.list <- Bias_correct_DeltaTLs$DeltaTL.list
lambdaTL.list <- Bias_correct_DeltaTLs$lambdaTL.list
bias.list <- Bias_correct_DeltaTLs$bias.list
  
# 让DeltaTL.list的每个元素的colnames都和peking_env$TDC[[1]]一样，符合aal规范
DeltaTL.list <- lapply(DeltaTL.list, `colnames<-`, colnames(peking_env$TDC[[1]]))




ValueLoss_A <- sapply(DeltaA_Ret, function(x) value_loss(x, SigmaX = RX.list[[1]], SigmaY = RY.list[[1]]))
ValueLoss_TL <- sapply(DeltaTL.list, function(x) value_loss(x, SigmaX = RX.list[[1]], SigmaY = RY.list[[1]]))


library(openxlsx)
save_matrices_to_excel(DeltaA_Ret, '实证_DeltaA_Ret.xlsx',T)
save_matrices_to_excel(DeltaTL.list, '实证_DeltaTL.list.xlsx',T)
save_matrices_to_excel(bias.list, '实证_bias.list.xlsx',T)
save_matrices_to_excel(DeltaRet_TargDtrace, 'peking_Dtrace_Only.xlsx',T)
DeltaRet_TargDtrace

# 去除值较小的元素
DeltaTL.list <- lapply(DeltaTL.list, function(x){
  x[abs(x) < 1e-3] <- 0
  x
})

# 注意,实证数据中,没有Tdelta
n_pku <- nx.vec[1] + ny.vec[1]
opt <- switch('aic', ## default is "none"
              none=NA,
              aic=dpmdtl.ic(RX.list[[1]], RY.list[[1]], DeltaTL.list, n_pku,2),    # 弄明白这里的nsun是什么？是targ的x+y还是targ+auxi总和的x+y
              bic=dpmdtl.ic(RX.list[[1]], RY.list[[1]], DeltaTL.list, n_pku,log(n_pku)),
              nbic=dpmdtl.ic(RX.list[[1]], RY.list[[1]], DeltaTL.list, n_pku,2*log(n_pku)/(n_pku)))

opt
diffnet_pku <- DeltaTL.list[[opt[5]]]
save_matrices_to_excel(list(diffnet_pku), 'transdiffnet_pku.xlsx')






