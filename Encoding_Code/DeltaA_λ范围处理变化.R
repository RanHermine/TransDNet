##### 2025-02-12 具体修改λ范围，为求一个最好的的ΔA



# 第一步：选择ΔA_Est --> 修改λ
# λ 尽量往小里改


# 预制λ和各参数,最终需要并到delta.dtl.re.sig.wgt中去
# 预制λ和各参数,最终需要并到Delta_SigWgt中去
{ wgt_otc <- Sig_Weight(SigmaX.list, SigmaY.list, nx.vec,ny.vec, wgt.mtd.idx=1)
SigmaX.A.wgt <- wgt_otc$SigmaX.A.wgt            # 没有和TargetΣ进行最后一步的数量加权
SigmaY.A.wgt <- wgt_otc$SigmaY.A.wgt
e <- SigmaY.A.wgt-SigmaX.A.wgt; lambda.min.ratio.DeltaA <- 0.08; shrink <- 1.5; prec.DeltaA <- 0.01; nlambda.DeltaA = 10
lambda.max <- max(abs(e))   # 变为原来一半
lambda.min <- lambda.min.ratio.DeltaA*lambda.max;  # 变为一半
lambda.DeltaA <- exp(seq(log(lambda.max),log(lambda.min),
                         length=nlambda.DeltaA));      # 设置nlambda = 20
# lambda.DeltaA <- lambda.DeltaA - shrink*prec     # 这一步delta.sig.wgt函数中会进行
}

Dts_TargAuxiCV <- Delta_SigWgt(SigmaX.list=SigmaX.list, SigmaY.list=SigmaY.list, nx.vec=nx.vec[c(1,j)], ny.vec=ny.vec[c(1,j)],
                               tuning=tuning, wgt.mtd.idx = 1, rho=rho, lambda = lambda.DeltaA, nlambda = nlambda.DeltaA ,
                               lambda.min.ratio = lambda.min.ratio.DeltaA,shrink=shrink, prec=prec.DeltaA,norm1)     # 需要事先输出10个λ的范围
DeltaA_Est.list[[i]] <- DeltaA_Est <- Dts_TargAuxiCV$DeltaA_Est



# 修改后的λ取值范围
e <- SigmaY-SigmaX; lambda.min.ratio <- 0.04; shrink <- 1.5; prec <- 0.01
lambda.max <- max(abs(e))   # 变为原来一半
lambda.min <- lambda.min.ratio*lambda.max;  # 变为一半
lambda <- exp(seq(log(lambda.max),log(lambda.min),
                  length=nlambda));      # 设置nlambda = 20
lambda <- lambda - shrink*prec     # 需要事先输出10个λ的范围



# 原函数
e <- S1-S0;
# print('e 矩阵内不为零的数')
# print(sum((e!=0)))
if(!is.null(lambda)){ nlambda <- length(lambda); }
if(is.null(lambda))
{
  if(is.null(lambda.min.ratio)){ lambda.min.ratio <- 0.04; }
  lambda.max <- 2*max(abs(e));     # lambda.max <- max(abs(e))
  # print(lambda.max)
  lambda.min <- lambda.min.ratio*lambda.max;
  # print(lambda.min)
  lambda <- exp(seq(log(lambda.max),log(lambda.min),
                    length=nlambda));
}


if(is.null(rho)){ rho <- 1; }
if(is.null(shrink)){ shrink <- 1.5; }
lambda <- lambda - shrink*prec



