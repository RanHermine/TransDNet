# BDiff.est.hat 是BDiff通过软阈值函数求解出的结果
# 有一个列表A.Σ.hea.list，表示辅助数据集中健康组的协方差，Σ;
# A.Σ.ill.list,表示辅助数据集中健康组的协方差，Σ,每个元素为矩阵，个数是K；


# MVDN的C源文件存储位置是C:\Users\13597\Desktop\Fruit-Gen\2024_My_Code\MVDN_src

# ①分别代入目标和辅助数据集，然后将得到的dtl值加权，取值最小的一个
# dtl.delta.re <- function(SigmaX,SigmaY, BDiff.est.hat,delta.0.hat, rho = 1, lamb.dtl){     # delta.0.hat是最初用数量或者一范数差异加权获得的Δ^0, SigmaX,SigmaY是辅助数据集中的Σx（患病组）和Σy（健康组）

alpha.num_div_dis <- function(Sigma.list, Sigma.bcm, K, ni.vec) {     # bcm，即benchmark_matrix，基准矩阵
  dis.Sigma <- numeric(K)
  for (i in 1:K) {
    dis_1infi <- max(apply(abs(Sigma.list[[i]] - Sigma.bcm),2, sum))
    dis.Sigma[i] <- ni.vec[i]/(dis_1infi)
  }
  dis_alpha <- dis.Sigma/sum(dis.Sigma)
  return(dis_alpha)
}



# 修改的Mtd_3rd   _______20241106
## =======================Mtd_3rd===================================
# 先Targ+Auxi整体求一个ΔA，然后仅用TargΣ代入以λ|Δ-ΔA|为惩罚项的修改后的Dtrace中            --2024/12/02
# 再按照样本量加权获得Δ.targ.TL__正常；   #SigmaX.list, SigmaY.list是辅助集的矩阵list


#   产生的DeltaA_Est 不正常
                 # 当p=50时，正常； 当p=80时，不正常；
 #  这是什么原因？
Mtd_3rd_MNO <- function(TSigmaX, TSigmaY, DeltaA_Est, n.vec, wgt.mtd.idx)  
{
  tuning = 'aic'
  DeltaTL_oTC <- Dpmdtl.MNO(TSigmaX, TSigmaY,nsum = n.vec[1],   # nsum = n1+n0
                       lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                       rho=NULL,shrink=NULL,prec=0.001,
                       tuning=tuning, DeltaA_Est, C = 1)
  DiffNet.ret.list <- DeltaTL_oTC$Dpmdtl
  lam2.list <- DeltaTL_oTC$lambda
  return(list(DiffNet.ret.list = DiffNet.ret.list, lam2.list = as.numeric(lam2.list), DeltaA_Est = DeltaA_Est))   
}


## ==================# Mtd_4th========================================
#  # 给Σx和Σy加权,用加权后的Σx和Σy代入求解Δ.TL.Σ.wgt
delta.dtl.re.sig.wgt <- function(SigmaX.list, SigmaY.list, n.vec, wgt.mtd.idx, rho, lam2 = NULL,nlambda = NULL, opt_needed){
  K <- length(n.vec)-1
  AllSampNum <- sum(n.vec)
  ny.vec <- nx.vec<- n.vec/2 
  wgt_otc <- Sig_Weight(SigmaX.list, SigmaY.list,K, nx.vec,ny.vec, wgt.mtd.idx)
  SigmaX.A.wgt <- wgt_otc$SigmaX.A.wgt            # 没有和TargetΣ进行最后一步的数量加权
  SigmaY.A.wgt <- wgt_otc$SigmaY.A.wgt
  tuning="aic"
  otc.dpmdtl <- Dpmdtl.revised(SigmaX.A.wgt, SigmaY.A.wgt, nsum = AllSampNum,   # nsum = nA+nT
                               lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                               rho=NULL,shrink=NULL,prec=0.001,
                               tuning, C = 1)      # 这里的C需要调整，正常应当是“1”
  
  # delta.targ.TL.retlist <- deltaK_TL[[DeltaBest.idx]] + BDiff.est.hat  ## 08/20
  DiffNet.ret.list <- otc.dpmdtl$Dpmdtl
  save_matrices_to_excel(DiffNet.ret.list,'ret_SigWgt.xlsx')
  
  Targ_opt <- switch(tuning, ## default is "none"
                     none=NA,
                     aic=dpmdtl.ic(SigmaX.list[[1]],SigmaY.list[[1]],DiffNet.ret.list,n.vec[1],2),
                     bic=dpmdtl.ic(SigmaX.list[[1]],SigmaY.list[[1]],DiffNet.ret.list,n.vec[1],log(n.vec[1])),
                     nbic=dpmdtl.ic(SigmaX.list[[1]],SigmaY.list[[1]],DiffNet.ret.list,n.vec[1],2*log(n.vec[1])/(n.vec[1])))
  
  DeltaA_Est <- DiffNet.ret.list[[Targ_opt[1]]]   # 获得了最优的Δ
  if(opt_needed){
    return(list(DiffNet.ret.list = DiffNet.ret.list, lam2.list = as.numeric(otc.dpmdtl$lambda), opt = otc.dpmdtl$opt))    # 返回的是一个含有nlambda个矩阵的列表.
  }
  else {
    return(list(DiffNet.ret.list = DiffNet.ret.list, lam2.list = as.numeric(otc.dpmdtl$lambda), DeltaA_Est = DeltaA_Est))    # 返回的是一个含有nlambda个矩阵的列表.
  }
}




## ==================# Mtd_5th_The Constructed Mtd ========================================
# Targ和Auxi的Σ加权直接代入Dtrace
# 再将Targ的Σ代入经修改后的Dtrace（含有λ|Δ3|1+τ|Δ3-ΔA|F^2作为惩罚项）
{
  Dts.TL.5th<- function(SigmaX.list, SigmaY.list, BDiff.est.stf, nx.vec,
                        wgt.mtd.idx, rho, lam2 = NULL){
    # 此处部分可以接用sig.wgt的Delta_Est
    print(paste('sum(DeltaA_Est!=0) =',sum(DeltaA_Est!=0)))   # 当p=50时非零元素总数为2
    
    Targ.dpmdtl <- Dpmdtl.Mtd_5th(SigmaX.list[[1]], SigmaY.list[[1]],  nsum =n.vec[1],   # nsum = nA+nT
                                  lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                                  rho=NULL,shrink=NULL,prec=0.001,
                                  tuning="aic",tau=1000, DeltaA_Est)
    return(list(DiffNet.ret.list = Targ.dpmdtl$Dpmdtl, lam2.list = as.numeric(Targ.dpmdtl$lambda)))
  }
  
  Dpmdtl.Mtd_5th <- function(SigmaX,SigmaY,nsum = NULL,   # nsum = n1+n0
                             lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                             rho=NULL,shrink=NULL,prec=0.001,
                             tuning="bic", tau, DeltaA_Est){                      # tuning=c("none","aic","bic","nbic")
    if(ncol(SigmaX)!=ncol(SigmaY))
    {
      cat("SigmaX and SigmaY need to have the same number of columns.\n");
      return(NULL);
    }
    ## the number of parameters is p(p+1)/2
    p <- ncol(SigmaX); 
    # SigmaX和SigmaY实质都是相关矩阵
    e <- SigmaY-SigmaX;  
    if (any(is.na(e)) || any(is.infinite(e))) {
      stop("Matrix e contains NA or infinite values.")
    }
    if(!is.null(lambda)){ nlambda <- length(lambda); }
    if(is.null(lambda))
    {
      if(is.null(lambda.min.ratio)){ lambda.min.ratio <- 0.04; }
      lambda.max <- 2*max(abs(e));
      lambda.min <- lambda.min.ratio*lambda.max;
      lambda <- exp(seq(log(lambda.max),log(lambda.min),
                        length=nlambda));
    }
    if(is.null(rho)){ rho <- 1; }
    if(is.null(shrink)){ shrink <- 1.5; }  
    lambda <- lambda - shrink*prec;
    
    ret = vector("list", nlambda);
    
    for(i in 1:nlambda){
      ret[[i]] <- matrix(NA,nrow=p,ncol=p);
      ret[[i]]<- L1_dts_Mtd_5th(SigmaX,SigmaY,rho,lambda[i],tau,DeltaA_Est);
    }
    
    
    opt <- switch(tuning[1], ## default is "none"
                  none=NA,
                  aic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2),
                  bic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,log(nsum)),
                  nbic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2*log(nsum)/(nsum)))
    
    # if(!is.na(opt[1])){ names(opt) <- c("max","1","L1","sp","F","nc"); }
    return(list(Dpmdtl=ret,lambda=lambda,nlambda=nlambda,opt=opt[1],loss_min = opt[2], SigmaX = SigmaX, SigmaY = SigmaY));
    
  }
  
  
  L1_dts_Mtd_5th <- function(SigmaX,SigmaY,rho,lambda, tau, DeltaA_Est){
    
    dyn.load("C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/My_SrC/dtl0914.dll")
    Delta0<-solve(SigmaY+diag(nrow(SigmaY)))-solve(SigmaX+diag(nrow(SigmaX)))
    ##Lambda0<-Delta0
    ##Delta0<-diag(nrow(SigmaX))
    Lambda0<-matrix(1,nrow(SigmaX),ncol(SigmaX))
    tol = 1e-3
    p = dim(Delta0)[1]
    k = 0
    M1 = eigen(SigmaX)
    M2 = eigen(SigmaY)
    Ux = M1$vectors
    Dx = M1$values
    Uy = M2$vectors
    Dy = M2$values
    C1 = matrix(0,p,p)
    C2 = matrix(0,p,p)
    for (i in 1:p){
      for (j in 1:p){
        C1[i,j] = 1/(Dy[i]*Dx[j]+2*rho)
        C2[i,j] = 1/(Dy[j]*Dx[i]+2*rho)
      }
    }
    Delta1 = Delta0
    Delta2 = Delta0
    Delta3 = Delta0
    Lambda1 = Lambda0
    Lambda2 = Lambda0
    Lambda3 = Lambda0
    
    
    #while (k<10000){
    #z1 = kro(SigmaX-SigmaY+rho*Delta2+rho*Delta3+Lambda3-Lambda1,C1,Ux,Uy)
    #z2 = kro(SigmaX-SigmaY+rho*z1+rho*Delta3+Lambda1-Lambda2,C2,Uy,Ux)
    #z3 = S((Lambda2/rho-Lambda3/rho+z1+z2)/2,(lambda/rho)/2)
    #if (F_dis(Delta1,z1)<tol&&F_dis(Delta2,z2)<tol&&F_dis(z1,z2)<tol)
    #{
    #   break
    #}
    #Delta1 = z1
    #Delta2 = z2
    #Delta3 = z3
    #Lambda1 = Lambda1+rho*(Delta1-Delta2)
    #Lambda2 = Lambda2+rho*(Delta2-Delta3)
    #Lambda3 = Lambda3+rho*(Delta3-Delta1)
    #k = k+1
    #}
    l=p^2
    Delta3 = .C("dtl", as.double(Delta0),Delta3=double(l),as.double(Lambda0),as.double(SigmaX),  
                as.double(SigmaY), as.integer(rho), as.double(C1),as.double(C2),
                as.double(Ux),as.double(Uy),as.double(tol),as.integer(p),as.double(lambda), as.integer(tau), as.double(DeltaA_Est))$Delta3;
    Delta3<-matrix(Delta3,nrow=p,ncol=p)
    return (Delta3)
  }
}


### ------------- DeltaA.MNO.Dts --------------###
# 给Σx和Σy加权,用加权后的Σx和Σy代入求解Δ0hat
# 再将TΣ.X,TΣ.Y代入经修改后的Dtrace中，获得
# MNO = Minus Norm Only


#  先用Target集的数据求出Δ0，再用加权之后的Σ代入以|Δ-Δ0|为惩罚项的Dtrace中



## ==================# DeltaA.MNO.Dts_Mtd_5th========================================
# 这是最终版
if(T){
  DeltaA.MNO.Dts <- function(SigmaX.list, SigmaY.list, delta.0.hat, BDiff.est.stf = NULL, nx.vec,
                             wgt.mtd.idx, rho, lam2 = NULL,  norm_idx = NULL, Orac_Detect = F ){
    ny.vec <- nx.vec
    K <- length(nx.vec)-1
    Sum_nA <- 2*sum(nx.vec)
    wgt_otc <- Sig_Weight(SigmaX.list, SigmaY.list, K,nx.vec, ny.vec, wgt.mtd.idx)
    SigmaX.A.wgt <- wgt_otc$SigmaX.A.wgt
    SigmaY.A.wgt <- wgt_otc$SigmaY.A.wgt
    tuning = 'aic'
    Targ.dpmdtl <- Dpmdtl.MNO(SigmaX.A.wgt, SigmaY.A.wgt, nsum = Sum_nA,   # nsum = nA+nT
                              lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                              rho=NULL,shrink=NULL,prec=0.001,
                              tuning=tuning, delta.0.hat, C =1 )
    save_matrices_to_excel(Targ.dpmdtl$Dpmdtl, file_name = "ΔA_MNO_最终版.xlsx")
    if(Orac_Detect){
      ret <- Targ.dpmdtl$Dpmdtl
      #  以下直接在Dpmdtl和Dpmdtl.MNO中都被定义过，直接$调用就行
      # opt <- switch(tuning, ## default is "none"               # 取决于tuning[1]的取值，如果取bic，则用dpmdtl.ic(SigmaX,SigmaY.list[[1]],ret,n1+n0,log(2*nx.vec[1])),
      #               none=NA,
      #               aic=dpmdtl.ic(SigmaX.list[[1]],SigmaY.list[[1]],ret,2*nx.vec[1],2),
      #               bic=dpmdtl.ic(SigmaX.list[[1]],SigmaY.list[[1]],ret,2*nx.vec[1],log(2*nx.vec[1])),
      #               nbic=dpmdtl.ic(SigmaX.list[[1]],SigmaY.list[[1]],ret,2*nx.vec[1],2*log(2*nx.vec[1])/(2*nx.vec[1])))
      DeltaBest <- ret[[opt[1]]]
      # DeltaBest <- ret[[9]]
      # write_xlsx(DeltaBest, "最终版MNO.xlsx")
      loss.norm <- opt[2]
        # DeltaBest.idx <- Targ.dpmdtl$opt----1105
        # loss.norm <- loss(Targ.dpmdtl$Dpmdtl[[DeltaBest.idx]], SigmaX.list[[1]], SigmaY.list[[1]])
      return(loss.norm)   # 返回的是num
    }else{
      return(list(DiffNet.ret.list = Targ.dpmdtl$Dpmdtl, lam2.list = as.numeric(Targ.dpmdtl$lambda)))
    }
  }
  
  
  Dpmdtl.MNO <- function(SigmaX, SigmaY,nsum = NULL,   # nsum = n1+n0
                         lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                         rho=NULL,shrink=NULL,prec=0.001,
                         tuning="aic", DeltaA_Est, C = 1){                        # tuning=c("none","aic","bic","nbic")
    if(ncol(SigmaX)!=ncol(SigmaY))
    {
      cat("SigmaX and SigmaY need to have the same number of columns.\n");
      return(NULL);
    }
    ## the number of parameters is p(p+1)/2
    p <- ncol(SigmaX); 
    # SigmaX和SigmaY实质都是相关矩阵
    e <- SigmaY-SigmaX;  
    if (any(is.na(e)) || any(is.infinite(e))) {
      stop("Matrix e contains NA or infinite values.")
    }
    if(!is.null(lambda)){ nlambda <- length(lambda); }
    if(is.null(lambda))
    {
      if(is.null(lambda.min.ratio)){ lambda.min.ratio <- 0.04; }
      lambda.max <- 2*max(abs(e));
      lambda.min <- lambda.min.ratio*lambda.max;
      lambda <- exp(seq(log(lambda.max),log(lambda.min),
                        length=nlambda));
    }
    if(is.null(rho)){ rho <- 1; }
    if(is.null(shrink)){ shrink <- 1.5; }  
    lambda <- lambda - shrink*prec;
    lambda <- C * lambda
    ret = vector("list", nlambda);
    
    for(i in 1:nlambda){
      ret[[i]] <- matrix(NA,nrow=p,ncol=p);
      # 传入的λ变化后，传出的λ也需要改
      ret[[i]]<- L1_dts.MNO(SigmaX,SigmaY,rho, lambda[i], DeltaA_Est);
      # ret[[i]]<- L1_dts.MNO(SigmaX,SigmaY,rho, lambda[i], DeltaA_Est);
    }
    
    
    opt <- switch(tuning[1], ## default is "none"
                  none=NA,
                  aic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2),
                  bic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,log(nsum)),
                  nbic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2*log(nsum)/(nsum)))
    
    # if(!is.na(opt[1])){ names(opt) <- c("max","1","L1","sp","F","nc"); }
    # return(list(Dpmdtl=ret,lambda= lambda,nlambda=nlambda,opt=opt, SigmaX = SigmaX, SigmaY = SigmaY));
    return(list(Dpmdtl=ret,lambda=lambda,nlambda=nlambda,opt=opt[1],loss_min = opt[2], SigmaX = SigmaX, SigmaY = SigmaY));
  } 
  
  
  L1_dts.MNO <- function(SigmaX,SigmaY,rho,lambda, DeltaA_Est){
    dyn.load("C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/My_SrC/dtl0916.dll")  # 这个是已经修改后的L1_dts
    # Delta0<-solve(SigmaY+diag(nrow(SigmaY)))-solve(SigmaX+diag(nrow(SigmaX)))
    Delta0<-DeltaA_Est
    ##Lambda0<-Delta0
    ##Delta0<-diag(nrow(SigmaX))
    Lambda0<-matrix(1,nrow(SigmaX),ncol(SigmaX))
    tol = 1e-3
    p = dim(Delta0)[1]
    k = 0
    M1 = eigen(SigmaX)
    M2 = eigen(SigmaY)
    Ux = M1$vectors
    Dx = M1$values
    Uy = M2$vectors
    Dy = M2$values
    C1 = matrix(0,p,p)
    C2 = matrix(0,p,p)
    for (i in 1:p){
      for (j in 1:p){
        C1[i,j] = 1/(Dy[i]*Dx[j]+2*rho)
        C2[i,j] = 1/(Dy[j]*Dx[i]+2*rho)
      }
    }
    Delta1 = Delta0
    Delta2 = Delta0
    Delta3 = Delta0
    Lambda1 = Lambda0
    Lambda2 = Lambda0
    Lambda3 = Lambda0
    
    
    #while (k<10000){
    #z1 = kro(SigmaX-SigmaY+rho*Delta2+rho*Delta3+Lambda3-Lambda1,C1,Ux,Uy)
    #z2 = kro(SigmaX-SigmaY+rho*z1+rho*Delta3+Lambda1-Lambda2,C2,Uy,Ux)
    #z3 = S((Lambda2/rho-Lambda3/rho+z1+z2)/2,(lambda/rho)/2)
    #if (F_dis(Delta1,z1)<tol&&F_dis(Delta2,z2)<tol&&F_dis(z1,z2)<tol)
    #{
    #   break
    #}
    #Delta1 = z1
    #Delta2 = z2
    #Delta3 = z3
    #Lambda1 = Lambda1+rho*(Delta1-Delta2)
    #Lambda2 = Lambda2+rho*(Delta2-Delta3)
    #Lambda3 = Lambda3+rho*(Delta3-Delta1)
    #k = k+1
    #}
    l=p^2
    Delta3 = .C("dtl", as.double(Delta0),Delta3=double(l),as.double(Lambda0),as.double(SigmaX),  
                as.double(SigmaY), as.integer(rho), as.double(C1),as.double(C2),
                as.double(Ux),as.double(Uy),as.double(tol),as.integer(p),as.double(lambda), as.double(DeltaA_Est))$Delta3;
    Delta3<-matrix(Delta3,nrow=p,ncol=p)
    return (Delta3)
  }
}



## ==================# Mtd_7th========================================
# de_biase    将Δ转化为δ，ΔTL=ΔA+δ<==> δ=Δ-ΔA
# 生成的Δ中数字E50+，这是怎么回事？(delta.0.hat数字正常)
Mtd_7th_MNO <- function(SigmaX, SigmaY, delta.0.hat, DeltaA_Est, nT)  # 传入的是Target集的Σ和n
{
  tuning = 'aic'
  DeltaTL_oTC <- Dpmdtl_7th(SigmaX, SigmaY,nsum = nT,   # nsum = n1+n0
                            lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                            rho=NULL,shrink=NULL,prec=0.001,
                            tuning=tuning,delta.0.hat, DeltaA_Est, C = 0.01)
  DiffNet.ret.list <- DeltaTL_oTC$Dpmdtl
  DiffNet.ret.list <- lapply(DiffNet.ret.list, function(x) x + DeltaA_Est)
  # 将ret和DeltaA_Est写进xlsx
  
  wb <- createWorkbook()
  addWorksheet(wb, sheetName = "DeltaA_Est")
  writeData(wb, sheet = "DeltaA_Est", DeltaA_Est)
  for (i in seq_along(DiffNet.ret.list)) {
    sheet_name <- paste0("Matrix_", i)
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet_name, DiffNet.ret.list[[i]])}
  saveWorkbook(wb, "Mtd7th_Ret.xlsx", overwrite = TRUE)
  
  lam2.list <- DeltaTL_oTC$lambda   # 这个λ可能存在问题，因为这原本是用来求Δ，而不是δ_bias，会导致数量级错配
  return(list(DiffNet.ret.list = DiffNet.ret.list, lam2.list = lam2.list))   
}

Dpmdtl_7th <- function(SigmaX, SigmaY,nsum = NULL,   # nsum = n1+n0
                       lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                       rho=NULL,shrink=NULL,prec=0.001,
                       tuning="aic", delta.0.hat, DeltaA_Est, C ){                        # tuning=c("none","aic","bic","nbic")
  if(ncol(SigmaX)!=ncol(SigmaY))
  {
    cat("SigmaX and SigmaY need to have the same number of columns.\n");
    return(NULL);
  }
  ## the number of parameters is p(p+1)/2
  p <- ncol(SigmaX); 
  # SigmaX和SigmaY实质都是相关矩阵
  e <- SigmaY-SigmaX;  
  if (any(is.na(e)) || any(is.infinite(e))) {
    stop("Matrix e contains NA or infinite values.")
  }
  if(!is.null(lambda)){ nlambda <- length(lambda); }
  if(is.null(lambda))
  {
    if(is.null(lambda.min.ratio)){ lambda.min.ratio <- 0.04; }
    lambda.max <- 2*max(abs(e));
    lambda.min <- lambda.min.ratio*lambda.max;
    lambda <- exp(seq(log(lambda.max),log(lambda.min),
                      length=nlambda));
  }
  if(is.null(rho)){ rho <- 1; }
  if(is.null(shrink)){ shrink <- 1.5; }  
  lambda <- lambda - shrink*prec;
  lambda <- C * lambda     
  ret = vector("list", nlambda);
  
  for(i in 1:nlambda){
    ret[[i]] <- matrix(NA,nrow=p,ncol=p);
    ret[[i]]<- L1_dts_7th(SigmaX, SigmaY,rho, lambda[i], delta.0.hat, DeltaA_Est);  # 返回的是δ
  }
  
  
  opt <- switch(tuning, ## default is "none"
                none=NA,
                aic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2),
                bic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,log(nsum)),
                nbic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2*log(nsum)/(nsum)))
  
  # if(!is.na(opt[1])){ names(opt) <- c("max","1","L1","sp","F","nc"); }
  return(list(Dpmdtl=ret,lambda=lambda,nlambda=nlambda,opt=opt[1],loss_min = opt[2]));
} 


L1_dts_7th <- function(SigmaX, SigmaY,rho, lambda, delta.0.hat, DeltaA_Est){
  dyn.load("C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/My_SrC/dtl1109.dll")  # 这个是已经修改后的L1_dts
  # Delta0<-solve(SigmaY+diag(nrow(SigmaY)))-solve(SigmaX+diag(nrow(SigmaX)))   # 初始Dtrace结果
  Delta0<-delta.0.hat - DeltaA_Est
  Lambda0<-matrix(1,nrow(SigmaX),ncol(SigmaX))
  tol = 1e-5
  p = dim(Delta0)[1]
  k = 0
  M1 = eigen(SigmaX)
  M2 = eigen(SigmaY)
  Ux = M1$vectors
  Dx = M1$values
  Uy = M2$vectors
  Dy = M2$values
  C1 = matrix(0,p,p)
  C2 = matrix(0,p,p)
  for (i in 1:p){
    for (j in 1:p){
      C1[i,j] = 1/(Dy[i]*Dx[j]+2*rho)
      C2[i,j] = 1/(Dy[j]*Dx[i]+2*rho)
    }
  }
  Delta1 = Delta0
  Delta2 = Delta0
  Delta3 = Delta0
  Lambda1 = Lambda0
  Lambda2 = Lambda0
  Lambda3 = Lambda0
  
  
  #while (k<10000){
  #z1 = kro(SigmaX-SigmaY+rho*Delta2+rho*Delta3+Lambda3-Lambda1,C1,Ux,Uy)
  #z2 = kro(SigmaX-SigmaY+rho*z1+rho*Delta3+Lambda1-Lambda2,C2,Uy,Ux)
  #z3 = S((Lambda2/rho-Lambda3/rho+z1+z2)/2,(lambda/rho)/2)
  #if (F_dis(Delta1,z1)<tol&&F_dis(Delta2,z2)<tol&&F_dis(z1,z2)<tol)
  #{
  #   break
  #}
  #Delta1 = z1
  #Delta2 = z2
  #Delta3 = z3
  #Lambda1 = Lambda1+rho*(Delta1-Delta2)
  #Lambda2 = Lambda2+rho*(Delta2-Delta3)
  #Lambda3 = Lambda3+rho*(Delta3-Delta1)
  #k = k+1
  #}
  l=p^2
  Delta3 = .C("dtl", as.double(Delta0),Delta3=double(l),as.double(Lambda0),as.double(SigmaX),  
              as.double(SigmaY), as.integer(rho), as.double(C1),as.double(C2),
              as.double(Ux),as.double(Uy),as.double(tol),as.integer(p),as.double(lambda), as.double(DeltaA_Est))$Delta3;
  Delta3<-matrix(Delta3,nrow=p,ncol=p)
  return (Delta3)
}















### ------------- Dts.WgtSigma_DiffNet --------------###
# 给Σx和Σy加权,用加权后的Σx和Σy代入求解Δ0hat
# 再将TΣ.X,TΣ.Y代入经修改后的Dtrace中，重新迭代
Dts.WgtSigma_DiffNet <- function(DiffNet.list, SigmaX, SigmaY, rho){
  Target.DiffNet.TL <- Dpmdtl.WgtSigma_DiffNet(DiffNet.list, SigmaX = SigmaX, SigmaY = SigmaY,rho = 1)
  return( list(DiffNet.ret.list = Target.DiffNet.TL$Dpmdtl, lam2.list = Target.DiffNet.TL$lambda))
}


Dpmdtl.WgtSigma_DiffNet<- function(DiffNet.list, SigmaX,SigmaY,nsum = NULL,   # nsum = n1+n0
                                   lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                                   rho=NULL,shrink=NULL,prec=0.001,
                                   tuning=c("none","aic","bic","nbic")){
  if(ncol(SigmaX)!=ncol(SigmaY))
  {
    cat("SigmaX and SigmaY need to have the same number of columns.\n");
    return(NULL);
  }
  ## the number of parameters is p(p+1)/2
  p <- ncol(SigmaX); 
  # SigmaX和SigmaY实质都是相关矩阵
  e <- SigmaY-SigmaX;  
  if (any(is.na(e)) || any(is.infinite(e))) {
    stop("Matrix e contains NA or infinite values.")
  }
  if(!is.null(lambda)){ nlambda <- length(lambda); }
  if(is.null(lambda))
  {
    if(is.null(lambda.min.ratio)){ lambda.min.ratio <- 0.04; }
    lambda.max <- 2*max(abs(e));
    lambda.min <- lambda.min.ratio*lambda.max;
    lambda <- exp(seq(log(lambda.max),log(lambda.min),
                      length=nlambda));
  }
  if(is.null(rho)){ rho <- 1.5; }
  if(is.null(shrink)){ shrink <- 1.5; }  
  lambda <- lambda - shrink*prec;
  lambda <- 1.2 * lambda
  ret = vector("list", nlambda);
  
  for(i in 1:nlambda){
    ret[[i]] <- matrix(NA,nrow=p,ncol=p);
    ret[[i]]<- L1_dts.WgtSigma_DiffNet(DiffNet.list[[i]],SigmaX,SigmaY,rho,lambda[i]);
  }
  
  
  
  opt <- switch(tuning[1], ## default is "none"
                none=NA,
                aic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2),
                bic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,log(nsum)),
                nbic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2*log(nsum)/(nsum)))
  
  # if(!is.na(opt[1])){ names(opt) <- c("max","1","L1","sp","F","nc"); }
  return(list(Dpmdtl=ret,lambda=lambda,nlambda=nlambda,opt=opt[1],loss_min = opt[2], SigmaX = SigmaX, SigmaY = SigmaY));
  
}

L1_dts.WgtSigma_DiffNet <- function(Delta.Orig, SigmaX,SigmaY,rho,lambda){
  dyn.load("C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/My_SrC/dtl.dll")  # 这个是已经修改后的L1_dts
  # dyn.load("/home/chenran/Source_Code/dtl.so")  # 这个是已经修改后的L1_dts
  # Delta0<-solve(SigmaY+diag(nrow(SigmaY)))-solve(SigmaX+diag(nrow(SigmaX)))
  Delta0 <- Delta.Orig
  ##Lambda0<-Delta0
  ##Delta0<-diag(nrow(SigmaX))
  Lambda0<-matrix(1,nrow(SigmaX),ncol(SigmaX))
  tol = 1e-3
  p = dim(Delta0)[1]
  k = 0
  M1 = eigen(SigmaX)
  M2 = eigen(SigmaY)
  Ux = M1$vectors
  Dx = M1$values
  Uy = M2$vectors
  Dy = M2$values
  C1 = matrix(0,p,p)
  C2 = matrix(0,p,p)
  for (i in 1:p){
    for (j in 1:p){
      C1[i,j] = 1/(Dy[i]*Dx[j]+2*rho)
      C2[i,j] = 1/(Dy[j]*Dx[i]+2*rho)
    }
  }
  Delta1 = Delta0
  Delta2 = Delta0
  Delta3 = Delta0
  Lambda1 = Lambda0
  Lambda2 = Lambda0
  Lambda3 = Lambda0
  
  
  #while (k<10000){
  #z1 = kro(SigmaX-SigmaY+rho*Delta2+rho*Delta3+Lambda3-Lambda1,C1,Ux,Uy)
  #z2 = kro(SigmaX-SigmaY+rho*z1+rho*Delta3+Lambda1-Lambda2,C2,Uy,Ux)
  #z3 = S((Lambda2/rho-Lambda3/rho+z1+z2)/2,(lambda/rho)/2)
  #if (F_dis(Delta1,z1)<tol&&F_dis(Delta2,z2)<tol&&F_dis(z1,z2)<tol)
  #{
  #   break
  #}
  #Delta1 = z1
  #Delta2 = z2
  #Delta3 = z3
  #Lambda1 = Lambda1+rho*(Delta1-Delta2)
  #Lambda2 = Lambda2+rho*(Delta2-Delta3)
  #Lambda3 = Lambda3+rho*(Delta3-Delta1)
  #k = k+1
  #}
  l=p^2
  Delta3 = .C("dtl", as.double(Delta0),Delta3=double(l),as.double(Lambda0),as.double(SigmaX),  
              as.double(SigmaY), as.integer(rho), as.double(C1),as.double(C2),
              as.double(Ux),as.double(Uy),as.double(tol),as.integer(p),as.double(lambda))$Delta3;
  Delta3<-matrix(Delta3,nrow=p,ncol=p)
  return (Delta3)
}













## ====================最初版_Useless==========================================

if(F){
  DeltaA.MNO.Dts <- function(SigmaX.list, SigmaY.list, BDiff.est.stf, nx.vec,
                             wgt.mtd.idx, rho, lam2 = NULL){
    ny.vec <- nx.vec
    K <- length(nx.vec)-1
    Sum_nA <- 2*sum(nx.vec[-1])
    wgt_otc <- Sig_Weight(SigmaX.list, SigmaY.list, K, nx.vec,ny.vec, wgt.mtd.idx)
    SigmaX.A.wgt <- wgt_otc$SigmaX.A.wgt
    SigmaY.A.wgt <- wgt_otc$SigmaY.A.wgt
    otc.dpmdtl <- Dpmdtl.revised(SigmaX.A.wgt, SigmaY.A.wgt,  nsum = Sum_nA,   # nsum = nA+nT
                                 lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                                 rho=NULL,shrink=NULL,prec=0.001,
                                 tuning="aic")         # tuning=c("none","aic","bic","nbic")
    retA <- otc.dpmdtl$Dpmdtl  # 这里返回的retA是Δk.TL.list
    DiffNet.retA  <- lapply(retA, function(x) x + BDiff.est.stf)   #########这一行需要注意，是根据辅助集估计出来的DiffNet
    penalty <- log(Sum_nA)
    DeltaBest.idx <- dpmdtl.ic(SigmaY.A.wgt, SigmaX.A.wgt, retA, n = Sum_nA, penalty=log(Sum_nA))[3]
    # DeltaA_Est <- retA[[DeltaBest.idx]]
    DeltaA_Est <- retA[[5]]
    Targ.dpmdtl <- Dpmdtl.MNO(SigmaX.list[[1]], SigmaY.list[[1]],  nsum =n.vec[1],   # nsum = nA+nT
                              lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                              rho=NULL,shrink=NULL,prec=0.001,
                              tuning="nbic", DeltaA_Est)
    return(list(DiffNet.ret.list = Targ.dpmdtl$Dpmdtl, lam2.list = as.numeric(Targ.dpmdtl$lambda)))
    
  }
  
  
  Dpmdtl.MNO <- function(SigmaX, SigmaY,nsum = NULL,   # nsum = n1+n0
                         lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                         rho=NULL,shrink=NULL,prec=0.001,
                         tuning="nbic", DeltaA_Est){                        # tuning=c("none","aic","bic","nbic")
    ## ==========================================================
    if(ncol(SigmaX)!=ncol(SigmaY))
    {
      cat("SigmaX and SigmaY need to have the same number of columns.\n");
      return(NULL);
    }
    ## the number of parameters is p(p+1)/2
    p <- ncol(SigmaX); 
    # SigmaX和SigmaY实质都是相关矩阵
    e <- SigmaY-SigmaX;  
    if (any(is.na(e)) || any(is.infinite(e))) {
      stop("Matrix e contains NA or infinite values.")
    }
    if(!is.null(lambda)){ nlambda <- length(lambda); }
    if(is.null(lambda))
    {
      if(is.null(lambda.min.ratio)){ lambda.min.ratio <- 0.04; }
      lambda.max <- 2*max(abs(e));
      lambda.min <- lambda.min.ratio*lambda.max;
      lambda <- exp(seq(log(lambda.max),log(lambda.min),
                        length=nlambda));
    }
    if(is.null(rho)){ rho <- 1; }
    if(is.null(shrink)){ shrink <- 1.5; }  
    lambda <- lambda - shrink*prec;
    
    ret = vector("list", nlambda);
    
    for(i in 1:nlambda){
      ret[[i]] <- matrix(NA,nrow=p,ncol=p);
      # 传入的λ变化后，传出的λ也需要改
      ret[[i]]<- L1_dts.MNO(SigmaX,SigmaY,rho, lambda[i], DeltaA_Est);
    }
    
    
    opt <- switch(tuning[1], ## default is "none"
                  none=NA,
                  aic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2),
                  bic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,log(nsum)),
                  nbic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2*log(nsum)/(nsum)))
    
    # if(!is.na(opt[1])){ names(opt) <- c("max","1","L1","sp","F","nc"); }
    return(list(Dpmdtl=ret,lambda= lambda,nlambda=nlambda,opt=opt[1],loss_min = opt[2], SigmaX = SigmaX, SigmaY = SigmaY));
    # 此处λ传出，需要修改
  } 
  
  
  L1_dts.MNO <- function(SigmaX,SigmaY,rho,lambda, DeltaA_Est){
    dyn.load("C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/My_SrC/dtl0916.dll")  # 这个是已经修改后的L1_dts
    Delta0<-solve(SigmaY+diag(nrow(SigmaY)))-solve(SigmaX+diag(nrow(SigmaX)))
    ##Lambda0<-Delta0
    ##Delta0<-diag(nrow(SigmaX))
    Lambda0<-matrix(1,nrow(SigmaX),ncol(SigmaX))
    tol = 1e-3
    p = dim(Delta0)[1]
    k = 0
    M1 = eigen(SigmaX)
    M2 = eigen(SigmaY)
    Ux = M1$vectors
    Dx = M1$values
    Uy = M2$vectors
    Dy = M2$values
    C1 = matrix(0,p,p)
    C2 = matrix(0,p,p)
    for (i in 1:p){
      for (j in 1:p){
        C1[i,j] = 1/(Dy[i]*Dx[j]+2*rho)
        C2[i,j] = 1/(Dy[j]*Dx[i]+2*rho)
      }
    }
    Delta1 = Delta0
    Delta2 = Delta0
    Delta3 = Delta0
    Lambda1 = Lambda0
    Lambda2 = Lambda0
    Lambda3 = Lambda0
    
    
    #while (k<10000){
    #z1 = kro(SigmaX-SigmaY+rho*Delta2+rho*Delta3+Lambda3-Lambda1,C1,Ux,Uy)
    #z2 = kro(SigmaX-SigmaY+rho*z1+rho*Delta3+Lambda1-Lambda2,C2,Uy,Ux)
    #z3 = S((Lambda2/rho-Lambda3/rho+z1+z2)/2,(lambda/rho)/2)
    #if (F_dis(Delta1,z1)<tol&&F_dis(Delta2,z2)<tol&&F_dis(z1,z2)<tol)
    #{
    #   break
    #}
    #Delta1 = z1
    #Delta2 = z2
    #Delta3 = z3
    #Lambda1 = Lambda1+rho*(Delta1-Delta2)
    #Lambda2 = Lambda2+rho*(Delta2-Delta3)
    #Lambda3 = Lambda3+rho*(Delta3-Delta1)
    #k = k+1
    #}
    l=p^2
    Delta3 = .C("dtl", as.double(Delta0),Delta3=double(l),as.double(Lambda0),as.double(SigmaX),  
                as.double(SigmaY), as.integer(rho), as.double(C1),as.double(C2),
                as.double(Ux),as.double(Uy),as.double(tol),as.integer(p),as.double(lambda), as.double(DeltaA_Est))$Delta3;
    Delta3<-matrix(Delta3,nrow=p,ncol=p)
    return (Delta3)
  }
}


if(F){Dpmdtl.3rd<- function(SigmaX, SigmaY,nsum = NULL,   # nsum = n1+n0
                       delta.0.hat,BDiff.est.hat,
                       lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                       rho=NULL,shrink=NULL,prec=0.001,
                       tuning=c("bic","aic","none","nbic")){
  if(ncol(SigmaX)!=ncol(SigmaY))
  {
    cat("SigmaX and SigmaY need to have the same number of columns.\n");
    return(NULL);
  }
  ## the number of parameters is p(p+1)/2
  p <- ncol(SigmaX); 
  # SigmaX和SigmaY实质都是相关矩阵
  e <- SigmaY-SigmaX;  
  if(!is.null(lambda)){ nlambda <- length(lambda); }
  if(is.null(lambda))
  {
    if(is.null(lambda.min.ratio)){ lambda.min.ratio <- 0.04; }
    lambda.max <- 2*max(abs(e));
    lambda.min <- lambda.min.ratio*lambda.max;
    lambda <- exp(seq(log(lambda.max),log(lambda.min),
                      length=nlambda));
  }
  
  ## print出lambda.min和lambda.max，估计出一个lambda，然后每次循环中就用lambda，避免多次循环中lambda点堆积
  if(is.null(rho)){ rho <- 1; }
  if(is.null(shrink)){ shrink <- 1.5; }  
  lambda <- lambda - shrink*prec;
  lambda <- 100 * lambda
  ret = vector("list", nlambda);
  for(i in 1:nlambda){
    ret[[i]] <- matrix(NA,nrow=p,ncol=p);
    ret[[i]]<- L1_dts.MNO(SigmaX,SigmaY,rho, lambda[i], DeltaA_Est);
  }
  
  
  opt <- switch(tuning[1], ## default is "none"
                none=NA,
                aic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2),
                bic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,log(nsum)),
                nbic=dpmdtl.ic(SigmaX,SigmaY,ret,nsum,2*log(nsum)/(nsum)))
  
  # if(!is.na(opt[1])){ names(opt) <- c("max","1","L1","sp","F","nc"); }
  return(list(Dpmdtl=ret,lambda=lambda,nlambda=nlambda,opt=opt[1],loss_min = opt[2]));
  
}
  
  ###这个定义的没用
  #重新定义一个dtl，专门用于Δ^0代回Dtrace原式子
  L1_dts.3rd <- function(SigmaX,SigmaY,rho = 1, delta.0.hat,BDiff.est.hat, lambda){
    # dyn.load("C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/My_SrC/dtl.re0712.dll")  
    Delta0<-delta.0.hat-BDiff.est.hat
    ##Lambda0<-Delta0
    ##Delta0<-diag(nrow(SigmaX))
    Lambda0<-matrix(1,nrow(SigmaX),ncol(SigmaX))
    tol = 1e-3
    p = dim(Delta0)[1]
    k = 0
    M1 = eigen(SigmaX)
    M2 = eigen(SigmaY)
    Ux = M1$vectors
    Dx = M1$values
    Uy = M2$vectors
    Dy = M2$values
    C1 = matrix(0,p,p)
    C2 = matrix(0,p,p)
    for (i in 1:p){
      for (j in 1:p){
        C1[i,j] = 1/(Dy[i]*Dx[j]+2*rho)
        C2[i,j] = 1/(Dy[j]*Dx[i]+2*rho)
      }
    }
    
    # 进行初始化，方便用dtl，传参
    Delta1 = Delta0
    Delta2 = Delta0
    Delta3 = Delta0+BDiff.est.hat
    Lambda1 = Lambda0
    Lambda2 = Lambda0
    Lambda3 = Lambda0
    
    
    #while (k<10000){
    #z1 = kro(SigmaX-SigmaY+rho*Delta2+rho*Delta3+Lambda3-Lambda1,C1,Ux,Uy)
    #z2 = kro(SigmaX-SigmaY+rho*z1+rho*Delta3+Lambda1-Lambda2,C2,Uy,Ux)
    #z3 = S((Lambda2/rho-Lambda3/rho+z1+z2)/2,(lambda/rho)/2)
    #if (F_dis(Delta1,z1)<tol&&F_dis(Delta2,z2)<tol&&F_dis(z1,z2)<tol)
    #{
    #   break
    #}
    #Delta1 = z1
    #Delta2 = z2
    #Delta3 = z3
    #Lambda1 = Lambda1+rho*(Delta1-Delta2)
    #Lambda2 = Lambda2+rho*(Delta2-Delta3)
    #Lambda3 = Lambda3+rho*(Delta3-Delta1)
    #k = k+1
    #}
    l=p^2
    Delta3 = .C("dtl", as.double(Delta0),Delta3=double(l),as.double(Lambda0),as.double(SigmaX),  # dtl.re0712是修改后的文件，此行需要修改
                as.double(SigmaY), as.integer(rho), as.double(C1),as.double(C2),
                as.double(Ux),as.double(Uy),as.double(tol),as.integer(p),as.double(lambda), as.double(BDiff.est.hat))$Delta3; # dtl经修改
    Delta3<-matrix(Delta3,nrow=p,ncol=p)
    return (Delta3)
  }    # 循环，对每一个辅助域做代回，获得delta.auxi.tl,其元素是经迁移之后的Δk
}  ## Method_3rd的Dpmdtl修改函数和L1_dts_没有用到











