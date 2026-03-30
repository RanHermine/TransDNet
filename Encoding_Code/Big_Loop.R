# 修改返回的list顺序，每个只用进行一次即可
# 把具体的list$,改成[wgt.mtd.idx]
# 外面要再套一个ifelse函数
# method.vec <- c('Soft Threshold', 'ADMM', 'Dtl.re.wgt', 'Dtl.sigma.wgt','DeltaA.MNO.Dts)

# wgt.mtd.idx = 1 意味着以样本量作为权重，wgt.mtd.idx = 2 意味着以n/diff作为权重

Gen.delta.mtd.list <- function(Delta.list, SigmaX.list, SigmaY.list, n.vec, nx.vec, A.size, init.res, A.orac.idx , wgt.mtd.idx, n.mtd, lam1 = NULL, lam2 = NULL,  # 这里的n.vec和nx.vec包含目标和辅助数据集的样本量
                               rho = 1,  lam2.inuse, Cents, ratio.min, ratio.max) {
  p <- ncol(Delta.list[[1]])
  
  K <- ifelse(!is.null(A.orac.idx), length(A.orac.idx), 0)
  
  delta.0.hat <- Delta.list[[1]]
  delta.K.hat <- init.res[[wgt.mtd.idx]]
  BDiff.0.est <- init.res[[wgt.mtd.idx+2]]  # 最最初始的BDiff.est由Initial.diffnet初始加权得到
  lam1 <- 0.1* max(apply(abs(delta.0.hat), 2, sum)) /(n.vec[1]/log(p))  # lam1过大
  {
    # lam1 <- 0.01 * max(apply(abs(delta.0.hat), 2, sum)) / sqrt(n.vec[1]/log(p))  # lam1过大
    # lam1 <-  1/(2*p*sqrt(log(p) * n.vec.Orac[1])*max(apply(abs(delta.0.hat), 2, sum)))  # lam1过小
    # lam1 <-  2 * max(apply(abs(delta.0.hat), 2, sum)) / sqrt(log(n.vec.Orac[1])/p)     # lam1稍微有些些大
    # lam1 <-  1/(2*p*log(p) * n.vec.Orac[1]*sum(delta.0.hat^2))
    # lam1 <- 0
  }  # λ1的多次取值记录
  BDiff.est.stf <- BDiff.est.STF(delta.0.hat, delta.K.hat, lam1)
  BDiff.est.admm <- BDiff.est.ADMM(delta.0.hat, delta.K.hat, BDiff.0.est, lam1, rho = 1, kappa = 1, max_iter = 1000, tol = 1e-3)
  delta.outcome.list <- list()

  for (sol.ind in 1:n.mtd) {   # n.mtd就是method.vec的长度
    if (sol.ind == 1) {
      delta.est.stf.list <- lapply(0:(ratio.max*Cents), function(i) {
        lam2.fornow <- lam2.inuse * (ratio.min+i/Cents)  # 逐步调整 lam2.fornow
        delta.est.stf <- delta.est.STF(delta.K.hat, BDiff.est.stf, lam2.fornow)
        list(delta = delta.est.stf, lam2 = lam2.fornow)
      })
      delta.outcome.list[[sol.ind]] <- delta.est.stf.list  ##返回的是个列表，里面有20个矩阵
    }
    else if (sol.ind == 2) {
      delta.est.admm.list <- lapply(0:(ratio.max*Cents), function(i) {
      lam2.fornow <- lam2.inuse * (ratio.min+i/Cents)  # 逐步调整 lam2.fornow
      
      delta.est.admm <- Delta.est.ADMM(delta.0.hat, delta.K.hat, BDiff.est.admm, lam2.fornow, rho = 1, gamma = 1, max_iter = 1000, tol = 1e-3)
      list(delta = delta.est.admm, lam2 = lam2.fornow)
      })
      delta.outcome.list[[sol.ind]] <- delta.est.admm.list   # delta.est.admm.list有20个列表，每个列表里包含一个Δ和一个λ2
    } 
    else if (sol.ind == 3) {
      # Σx和Σy加权，L1_dtl.re获得Δ.TL.SigWgt
      delta.outcome.list[[sol.ind]] <- delta.dtl.re.sig.wgt(SigmaX.list[c(1, A.orac.idx + 1)], SigmaY.list[c(1, A.orac.idx + 1)], n.vec[c(1, A.orac.idx + 1)], 
                                                            wgt.mtd.idx, rho, lam2 = NULL,nlambda = NULL, opt_needed = FALSE)
      DeltaA_Est_Sigwgt <- delta.outcome.list[[3]]$DeltaA_Est
      {wb <- createWorkbook()
        addWorksheet(wb, "delta.0.hat")  
        writeData(wb, "delta.0.hat", delta.0.hat)
        
        addWorksheet(wb, "DeltaA_Est_Sigwgt")    ## 计算有问题
        writeData(wb, "DeltaA_Est_Sigwgt", DeltaA_Est_Sigwgt)
        
        saveWorkbook(wb, "delta.0.hat和DeltaA_Est_Sigwgt.xlsx", overwrite = TRUE)}  # 将delta.0.hat和DeltaA_Est_Sigwgt写进Delta_2.xlsx中
      }
    else if (sol.ind == 4) {
      # 将ΣX和ΣY（Auxi和Targ）加权，送入Dtrace获得ΔA——(不用单独的ΔA_Est,而是传入整个ΔAlist，再并行计算)
      ##用ΣX_Targ和ΣY_Targ和||Δ3-ΔA||代入原来的Dtrace函数（去掉原来的||Δ3||)
      delta.outcome.list[[sol.ind]] <- Mtd_3rd_MNO(SigmaX.list[[1]], SigmaY.list[[1]], DeltaA_Est_Sigwgt, n.vec[1], wgt.mtd.idx )
    }
    else if (sol.ind == 5) {
      ###----------------- 用计算得到的Orac_idx获取Δ.TL -----------###
      delta.outcome.list[[sol.ind]] <- DeltaA.MNO.Dts(SigmaX.list[c(1, A.orac.idx + 1)], SigmaY.list[c(1, A.orac.idx + 1)], BDiff.est.stf, delta.0.hat, 
                                                      nx.vec[c(1, A.orac.idx + 1)], wgt.mtd.idx, rho, lam2 = NULL)
      # delta.outcome.list[[sol.ind]] <- Dts.TL.5th(SigmaX.list[c(1, A.orac.idx + 1)], SigmaY.list[c(1, A.orac.idx + 1)], BDiff.est.stf, nx.vec[c(1, A.orac.idx + 1)], wgt.mtd.idx, rho, lam2 = NULL, )
      # delta.outcome.list[[sol.ind]] <- Dts.WgtSigma_DiffNet(delta.Mtd_3rd.list, SigmaX.list[c(1, A.orac.idx + 1)][[1]], SigmaY.list[c(1, A.orac.idx + 1)][[1]], rho)
      }
    else if (sol.ind == 6) {
      # 用A.size来代替A.Orac.idx, 即Oracle_Δ
      if(A.size != 0){
        delta.outcome.list[[sol.ind]] <- DeltaA.MNO.Dts(SigmaX.list[c(1:(A.size+1))], SigmaY.list[c(1:(A.size+1))], BDiff.est.stf, delta.0.hat, nx.vec[c(1:(A.size+1))], wgt.mtd.idx, rho, lam2 = NULL, )
      }
    }
    else if(sol.ind == 7){
      delta.outcome.list[[sol.ind]] <- Mtd_7th_MNO(SigmaX.list[[1]], SigmaY.list[[1]], delta.0.hat, DeltaA_Est_Sigwgt, n.vec[1])
    }
    
  }
  return(list(
    delta.outcome.list = delta.outcome.list,
    BDiff.est.stf = BDiff.est.stf,
    BDiff.est.admm = BDiff.est.admm,
    lam1 = lam1
  ))
}




process_orac_lists <- function(Delta.list, SigmaX.list, SigmaY.list, nx.vec, ny.vec, A.orac.idx, A.size) {
  if (A.size == 0) {
    return(list(Delta.list.Orac = NULL, SigmaX.list.Orac = NULL, SigmaY.list.Orac = NULL, 
                nx.vec.Orac = NULL, ny.vec.Orac = NULL, n.vec.Orac = NULL))
  }
  
  Delta.list.Orac <- Delta.list[c(1, A.orac.idx + 1)]
  SigmaX.list.Orac <- SigmaX.list[c(1, A.orac.idx + 1)]
  SigmaY.list.Orac <- SigmaY.list[c(1, A.orac.idx + 1)]
  nx.vec.Orac <- nx.vec[c(1, A.orac.idx + 1)]
  ny.vec.Orac <- ny.vec[c(1, A.orac.idx + 1)]
  n.vec.Orac <- nx.vec.Orac + ny.vec.Orac
  
  return(list(Delta.list.Orac = Delta.list.Orac, SigmaX.list.Orac = SigmaX.list.Orac, 
              SigmaY.list.Orac = SigmaY.list.Orac, nx.vec.Orac = nx.vec.Orac, 
              ny.vec.Orac = ny.vec.Orac, n.vec.Orac = n.vec.Orac))
}
