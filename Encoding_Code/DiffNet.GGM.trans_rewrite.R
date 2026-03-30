# Δ = Ω1-Ω2

# https://github.com/cran/TransTGGM/blob/master/R/Initial.R  __TransTGGM全部代码
# # steps
# {
#   # 1. 获取辅助研究的样本数ni，用样本数加权获得Δnhat
#   # 2. 获取辅助_目标Δ的差异量Diff=Δ0hat-Δihat1,用差异量Diff_L1范数和样本数加权获得ΔBhat，其中Diff也进行样本数加权获得delta.hat.diff
#   # 3. 将Δnhat和Bhat，ΔBhat和Bhat分别带入到Δ_GGM的公式中(原TensorGGM的step2a和step2b)
#   # 4. 分别用cd方法获取optimal obj，带入到无lasso的Dtrace函数中，取最小值的Δ为最终结果
# }

# 这个deltat是已经通过加lasso的Dtrace估计出来的，相当于初始化,相当于Δ.0.hat
# 此处的n是nx和ny的总值（auxi和targ都是）

# 要求所有的函数，输出时n.wgt与diff.wgt都是固定的[1]和[2]

######################################以下是主函数###################################################################################

delta.GGM.trans <- function(Delta.list, SigmaX.list, SigmaY.list, n.vec, nx.vec,  #Y是健康组，X是患病组
                            A.size, A.lambda = NULL, A.orac.idx ,wgt.mtd = 'num-diff', method = NULL, rho = 1,
                            lam1 = NULL, lam2 = NULL, lam2.inuse, Cents, ratio.min, ratio.max){
  alpha.num <- n.vec[-1]/sum(n.vec[-1])
  wgt.mtd.vec = c('num', 'num-diff') # 这是Δ加权方式
  wgt.mtd.idx <- match(wgt.mtd, wgt.mtd.vec)  # wgt.mtd是加权方式，取其索引
  method.vec <- c('Soft Threshold','ADMM','Dtl.re','Dtl.sigma.wgt','Dtl.A2T','Biasdelta', 'Dtl.A2T_Oracle') # 这是Δ的迁移方式
  n.mtd <- length(method.vec)
  
  if (is.null(wgt.mtd) || is.na(wgt.mtd.idx)) {
    cat('This weighting method is not supported!，SO Delta will be weighted by sample number in default. \n')
    wgt.mtd.idx <- 1  # 设置默认加权方式为 'num'
    }
  # 以下是Initial.diffnet返回的obj_list
  # Init.trans <- list(delta.hat.nw = delta.hat.nw, delta.hat.dw = delta.hat.dw, 
  #                   Diff.nw=Diff.nw,time = time)
  
  init.res <- Initial.diffnet(Delta.list,nx.vec[-1],A.orac = NULL, alpha.num)     
  # print(init.res$Diff.nw)   # 打印出来为非零矩阵
  # 此处的加权方式只计算一种，如果需要得出另一种加权方式，需要重新调用
  delta.outcome.list <- Gen.delta.mtd.list(Delta.list, SigmaX.list, SigmaY.list, n.vec,nx.vec, 
                                           A.size, init.res, A.orac.idx,  # 这里的参数与delta.GGM.trans传入的参数一致；
                                           wgt.mtd.idx, n.mtd, lam1 = NULL, lam2 = NULL,  # 这里的n.vec包含目标和辅助数据集的样本量
                                           rho = 1, lam2.inuse, Cents, ratio.min, ratio.max )
  # 如果指定了 method，返回对应的 delta.outcome，一次性产生4种Δ，逐一进行比较
  return (delta.outcome.list)
}   # 主函数终点



