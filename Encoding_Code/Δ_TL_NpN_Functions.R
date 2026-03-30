# 2024/05/31
# 吴尘染
#山东大学金融研究院

# Ctrl+F for undone



# 储存生成的数据_undone
------------------------------------------------------------------------------------
# Gaussian CDF tranformation 由Normal生成NPN，该NPN_data nonbinary
GaussianCdfTransform = function(z,mu, sigma){
  d = ncol(z)
  # define and standardize g = f^{-1}
  g = NULL
  mug0=mean(mu);vg0=mean(sigma^2)
  bFunc = NULL
  for(k in c(1:d)){
    g = c(g, function(x) x)
    bFunc = c(bFunc, function(x) x)
  }
  gMean = rep(0,d)
  gRatio= rep(0,d)  
  for (i in 1:d) {
    grid = seq(mu[i]-5*sigma[i],mu[i]+5*sigma[i],length=1000)
    delta = grid[2] - grid[1]
    w = dnorm(grid,mu[i],sigma[i])
    bFunc[[i]] = function(x) {pnorm(x,mug0,vg0)}
    gMean[i] = delta*sum(w*bFunc[[i]](grid))
    gRatio[i]= sigma[i] /sqrt( delta*sum((w*(bFunc[[i]](grid) - gMean[i])^2)))
    g[[i]] = function(x) {(bFunc[[i]](x)- gMean[i] )*gRatio[i]   + mu[i]}      
  }
  # conduct the transformation
  x = 0*z
  for (i in 1:d) {x[,i] = g[[i]](z[,i])}
  return(x)
}

##########_binary and truncated data needed for simulation_undone to be tailored###############
# 生成binary data(with noise)
{# 加载必要的库
  library(MASS)

  generate_multivariate_normal <- function(n, mu, Sigma) {
    mvrnorm(n, mu, Sigma)
  }
  
  # 转换为二元数据
  generate_binary_data <- function(mv_data, threshold, noise_level = 0.1) {
    # 加入噪声
    noisy_data <- mv_data + rnorm(length(mv_data), mean = 0, sd = noise_level)
    
    # 应用阈值
    binary_data <- ifelse(noisy_data > threshold, 1, 0)
    
    return(binary_data)
  }
  # 后期调用可调
  n <- 100 # 样本大小
  mu <- c(0, 0) # 均值向量
  Sigma <- matrix(c(1, 0.5, 0.5, 1), ncol = 2) # 协方差矩阵
  threshold <- 0 # 阈值
  noise_level <- 0.1 # 噪声水平

  mv_data <- generate_multivariate_normal(n, mu, Sigma)
  binary_data <- generate_binary_data(mv_data, threshold, noise_level)
}

# 生成truncated data(with noise)
{
  library(MASS)

  generate_multivariate_normal <- function(n, mu, Sigma) {
    mvrnorm(n, mu, Sigma)
  }

  generate_truncated_data <- function(mv_data, lower_threshold, upper_threshold, noise_level = 0.1) {
    # 加入噪声
    noisy_data <- mv_data + matrix(rnorm(length(mv_data), mean = 0, sd = noise_level), nrow = nrow(mv_data))
    
    # 应用阈值进行截断，对X的每一列数据进行检查，>up_thres or <lo_thres 的数据都要修改，其他不变
    truncated_data <- apply(noisy_data, 2, function(x) {
      x[x < lower_threshold] <- lower_threshold
      x[x > upper_threshold] <- upper_threshold
      return(x)
    })
    
    return(truncated_data)
  }
  
  # example
  n <- 100 # 样本大小
  mu <- c(0, 0) # 均值向量
  Sigma <- matrix(c(1, 0.5, 0.5, 1), ncol = 2) # 协方差矩阵
  lower_threshold <- -1 # 下阈值
  upper_threshold <- 1 # 上阈值
  noise_level <- 0.1 # 噪声水平
  
  # 生成多元正态数据
  mv_data <- generate_multivariate_normal(n, mu, Sigma)
  
  # 转换为截断数据
  truncated_data <- generate_truncated_data(mv_data, lower_threshold, upper_threshold, noise_level)
}
------------------------------------------------------------------------------------

# 求NPN_Σ，此处先求Rhat/Rhat_mixed
# 变量类型相同，求Rhat
install.packages('pcaPP')
library(mixedCCA)
estimateR <- function(X, type = "trunc", use.nearPD = TRUE, rho = 0.01, tol = 1e-3){
  X <- as.matrix(X)
  
  n <- nrow(X)
  p1 <- ncol(X)
  
  if (!(type %in% c("continuous", "binary","trunc","pearson"))){
    stop("Unrecognized type of data. Should be one of continuous, binary,trunc or pearson.")
  }
  
  if(type == "pearson"){
    R1 <- cor(X)
  } else if (type == "continuous"){
    
    # pcaPP用于计算基于kendall's tau矩阵的协差阵
    R1 <- sin(pi/2 * pcaPP::cor.fk(X))
  } else {
    zratio1 <- colMeans(X==0)
    # 对稀疏数据进行处理，否则kendall系数会接近0；
    R1 <- fromKtoR(Kendall_matrix(X), zratio = zratio1, type = type, tol = tol)
  }
  
  if ( use.nearPD == TRUE & min(eigen(R1)$values) < 0 ) {
    message(" minimum eigenvalue of correlation estimator is ", min(eigen(R1)$values), "\n nearPD is used")
    R1 <- as.matrix(Matrix::nearPD(R1, corr = TRUE)$mat)
  }
  # shrinkage method
  #将协方差向对角矩阵收缩，减少噪声和变异性；
  if(rho<0 | rho>1){ stop("rho must be be between 0 and 1.") }
  R1 <- (1-rho)*R1 + rho*diag(p1)
  
  return(list(type = type, R = R1))
}

#变量类型不同求Rhat_mixed
estimateR_mixed <- function(X1, X2, type1 = "trunc", type2 = "continuous", use.nearPD = TRUE, rho = 0.01, tol = 1e-3){
  X1 <- as.matrix(X1)
  X2 <- as.matrix(X2)
  if (nrow(X1) != nrow(X2)){ # Check of they have the same length.
    stop ("X1 and X2 must have the same sample size.")
  }
  # if (!(type1 %in% c("continuous", "binary","trunc"))){
  #   stop("Unrecognized type of dataset X1. Should be one of continuous, binary or trunc.")
  # }
  # if (!(type2 %in% c("continuous", "binary","trunc"))){
  #   stop("Unrecognized type of dataset X2. Should be one of continuous, binary or trunc.")
  # }
  n <- length(X1)
  p1 <- ncol(X1); p2 <- ncol(X2)
  type <- rep(NA, 2); type[1] <- type1; type[2] <- type2
  
  if (sum(type %in% c("continuous", "binary", "trunc")) != 2){
    stop("Unrecognised type of variables. Should be one of continuous, binary or trunc.")
  }
  
  if (type[1] == type[2]) {
    # both datasets are of the same type
    Xcomb <- cbind(X1, X2)
    Rall <- estimateR(Xcomb, type = type[1], use.nearPD = use.nearPD, rho = rho, tol = tol)$R
    R1 <- Rall[1:p1, 1:p1]
    R2 <- Rall[(p1 + 1):(p1 + p2), (p1 + 1):(p1 + p2)]
    R12 <- Rall[1:p1, (p1 + 1):(p1 + p2)]
  } else {
    # datasets are of different type
    if (type[1] == "continuous"){
      zratio2 <- colMeans(X2==0)
      # 连续型数据的相关矩阵
      R1 <- sin(pi/2 * pcaPP::cor.fk(X1))
      R2 <- fromKtoR(Kendall_matrix(X2), zratio = zratio2, type = type[2], tol = tol)
      R12 <- fromKtoR_mixed(Kendall_matrix(X1, X2), zratio2 = zratio2, type1 = type[1], type2 = type[2], tol = tol)
      Rall <- rbind(cbind(R1, R12), cbind(t(R12), R2))
    } else if (type[2] == "continuous"){
      zratio1 <- colMeans(X1==0)
      R1 <- fromKtoR(Kendall_matrix(X1), zratio = zratio1, type = type[1], tol = tol)
      R12 <- fromKtoR_mixed(Kendall_matrix(X1, X2), zratio1 = zratio1, type1 = type[1], type2 = type[2], tol = tol)
      R2 <- sin(pi/2 * pcaPP::cor.fk(X2))
      Rall <- rbind(cbind(R1, R12), cbind(t(R12), R2))
    } else {
      zratio1 <- colMeans(X1==0)
      zratio2 <- colMeans(X2==0)
      R1 <- fromKtoR(Kendall_matrix(X1), zratio = zratio1, type = type[1], tol = tol)
      R2 <- fromKtoR(Kendall_matrix(X2), zratio = zratio2, type = type[2], tol = tol)
      R12 <- fromKtoR_mixed(Kendall_matrix(X1, X2), zratio1 = zratio1, zratio2 = zratio2, type1 = type[1], type2 = type[2], tol = tol)
      Rall <- rbind(cbind(R1, R12), cbind(t(R12), R2))
    }
    
    if ( use.nearPD == TRUE & min(eigen(Rall)$values) < 0 ) {
      message(" minimum eigenvalue of correlation estimator is ", min(eigen(Rall)$values), "\n nearPD is used")
      Rall <- as.matrix(Matrix::nearPD(Rall, corr = TRUE)$mat)
    }
    # shrinkage method
    Rall <- (1-rho)*Rall + rho*diag(p1+p2)
    R1 <- Rall[1:p1, 1:p1]
    R2 <- Rall[(p1 + 1):(p1 + p2), (p1 + 1):(p1 + p2)]
    R12 <- Rall[1:p1, (p1 + 1):(p1 + p2)]
  }
  
  return(list(type = type, R1 = R1, R2 = R2, R12 = R12, R = Rall))
}

------------S_hat <- R_hat------------------------------------------------------------------------
# 根据S_hat生成Δ(undone_codes needed to be tailored for Original input which is S_hat instead of design matrix X)
##################Dtrace_Functionsnew.R############### 大括号只作示意，内代码不直接运行
{  
# 产生Δ并无用处
# genp <- function(p,sparsity,sigma){
#   Delta = matrix(0,p,p)
#   for(i in 1:(p-1)){
#     for(j in (i+1):p){
#       if(runif(1)<sparsity){
#         Delta[i,j] = sign(rnorm(1))*sigma
#       }
#     }
#   }
#   Delta = Delta+t(Delta)
#   meig = eigen(Delta,only.values=T)$values[p]
#   Delta = Delta-(meig-1)*diag(p)
#   return(Delta)
# }
# 
# genp1 <- function(p,n,sigma){
#   A = matrix(1,p,p)
#   l = which(upper.tri(A)==TRUE)
#   m = sample(l,n)
#   theta = matrix(0,p,p)
#   theta[m]=sign(rnorm(n))*sigma
#   theta = theta+t(theta)
#   return(theta)
# }

#################################################################
## d-trace loss algorithm


L1_dts <- function(SigmaX,SigmaY,rho,lambda)
{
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
              as.double(Ux),as.double(Uy),as.double(tol),as.integer(p),as.double(lambda))$Delta3;
  Delta3<-matrix(Delta3,nrow=p,ncol=p)
  return (Delta3)
}

##lambda selection
Dpmdtl<- function(X1,X0,
                  lambda=NULL,nlambda=10,lambda.min.ratio=NULL,
                  rho=NULL,shrink=NULL,prec=0.001,
                  correlation=FALSE,
                  tuning=c("none","aic","bic","nbic"))
{
  ## ==========================================================
  ## calculate covariance matrices, calculate lambdas, etc
  ## ==========================================================
  if(ncol(X1)!=ncol(X0))
  {
    cat("X1 and X0 need to have the same number of columns.\n");
    return(NULL);
  }
  n1 <- nrow(X1); n0 <- nrow(X0);
  ## the number of parameters is p(p+1)/2
  p <- ncol(X1); 
  
  
  if(correlation){ S1 <- cor(X1); S0 <- cor(X0); } else
  { S1 <- cov(X1)*(1-1/n1); S0 <- cov(X0)*(1-1/n0); }
  e <- S1-S0;  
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
  for(i in 1:nlambda)
  {
    ret[[i]] <- matrix(NA,nrow=p,ncol=p);
    ret[[i]]<- L1_dts(S1,S0,rho,lambda[i]);
    
  }
  
  
  ## ==============================================================
  ## run tuning
  ## ==============================================================
  opt <- switch(tuning[1], ## default is "none"
                none=NA,
                aic=dpmdtl.ic(S1,S0,ret,n1+n0,2),
                bic=dpmdtl.ic(S1,S0,ret,n1+n0,log(n1+n0)),
                nbic=dpmdtl.ic(S1,S0,ret,n1+n0,2*log(n1+n0)/(n1+n0)))
  
  if(!is.na(opt[1])){ names(opt) <- c("max","1","L1","sp","F","nc"); }
  return(list(Dpmdtl=ret,lambda=lambda/2,nlambda=nlambda,opt=opt));
  
}

## function to calculate loss
## return a vector of different types of losses
## D=estimated difference matrix
## S1,S0=true, validation set, or training set covariances

loss <- function(D,S1,S0){   
  ##err <- sum(diag(D%*%D%*%(S1%*%S0+S0%*%S1)))/4-sum(diag(D%*%(S1-S0)));
  err <- (S1%*%D%*%S0+S0%*%D%*%S1)/2-S1+S0;
  return(c(max(abs(err)), ## max
           sum(abs(err)), ## l1, element-wise
           max(apply(err,1,function(r){ sum(abs(r)) })), ## matrix L1
           svd(err,nu=0,nv=0)$d[1], ## spectral
           sqrt(sum(err^2)), ## frobenius
           sum(svd(err,nu=0,nv=0)$d))) ## nuclear
  
}

## tuning methods
dpmdtl.ic <- function(S1,S0,ret,n,penalty)
{
  lowtri <- which(lower.tri(ret[[1]],diag=TRUE));
  df <- sapply(ret,function(x){ sum(x[c(lowtri)]!=0); });
  ic <- scale(n*sapply(ret,loss,S1,S0),
              center=-penalty*df,scale=FALSE);
  return(apply(ic,1,which.min));
}
}

------------------------------------------------------------------------------------
# 生成Δ之后，用tensorGGM进行trans，将tensorGGM中的tensor转化为vector_undone




# ______________________________________________________________________________

# initial function for tensor data
tensor.GGM.trans = function(t.data, A.data, A.lambda, A.orac = NULL, c=0.6,
                            t.lambda.int.trans=NULL, t.lambda.int.aggr=NULL,
                            theta.algm="cd", cov.select="inverse",
                            cov.select.agg.size = "inverse",
                            cov.select.agg.diff = "tensor.prod",
                            symmetric = TRUE, init.method="Tlasso",
                            init.method.aux="Tlasso", mode.set = NULL,
                            init.iter.Tlasso=2, cn.lam2=seq(0.1,2,length.out =10),
                            c.lam.Tlasso=20, c.lam.sepa=20, adjust.BIC=FALSE,
                            normalize = TRUE, inti.the=TRUE, sel.ind="fit"){
  
  p.vec = dim(t.data)    # dim()获取对象的维度，p.vec的每个元素表示对应维度的大小
  M = length(p.vec) - 1  # M是张量的阶数
  if(M < 2){
    warning("Error: M is less than 2!")
  }
  n = p.vec[M+1]
  p.vec = p.vec[1:M]
  
  if(is.null(mode.set)){
    mode.set = 1:M
  } else {
    mode.set = mode.set
  }
  
  # split the target data
  nc = n*c
  t.data.tran=0
  # floor 向下取整；t.data[..]表示在每个维度上都获取样本，索引值为1到nc，将这些样本传给t.data.tran;
  eval(parse(text=paste('t.data.tran=t.data[',paste(rep(',',M),collapse=''),
                        '1:floor(nc)]')))
  # 用trans剩余的样本来做聚合，但是聚合并未出现在论文里?
  t.data.aggr=0
  eval(parse(text=paste('t.data.aggr=t.data[',paste(rep(',',M),collapse=''),
                        'setdiff(1:n,1:floor(nc))]')))
  
  # trans.estimate用于估计精度矩阵Ω_hat
  res.trans = trans.estimate(t.data.tran, A.data, A.lambda, A.orac = A.orac,
                             t.lambda.int=t.lambda.int.trans, adjust.BIC=adjust.BIC,
                             mode.set = mode.set, init.iter=init.iter.Tlasso,
                             init.method=init.method, init.method.aux=init.method.aux,
                             theta.algm=theta.algm, cov.select=cov.select,
                             c.lam.sepa=c.lam.sepa, c.lam.Tlasso=c.lam.Tlasso,
                             cn.lam2=cn.lam2, normalize = normalize,
                             inti.the=inti.the)
  # initial precision matrices of all modes in the target domain
  t.Omega.hat.list = res.trans$t.Omega.hat.list
  
  # transfer learning-based precision matrices of all modes
  # using the weight (in Sigma.A.m) determined by the sample sizes
  Theta.hat.list.trans = res.trans$Theta.hat.list
  # using the weight (in Sigma.A.m) determined by the differences
  Theta.hat.list.trans.diff = res.trans$Theta.hat.diff.list # 获取基于差异的精度矩阵
  
  if(sel.ind == "predict"){
    n.a = dim(t.data.aggr)[M+1]
    X = matrix(0, nrow = n.a, ncol = prod(p.vec))
    for (i in 1:n.a) {
      t.data.aggr.i=0
      eval(parse(text=paste('t.data.aggr.i=t.data.aggr[',paste(rep(',',M),collapse=''),'i]')))
      t.data.i.vec = as.vector(t.data.aggr.i)
      X[i,] = t.data.i.vec
    }
    Sigma.X = cov(X)
    
    KOmega.hat=1; KOmega.hat.diff=1; KOmega.hat0 = 1;
    for (m in M:1){
      KOmega.hat0 = kronecker(KOmega.hat0, t.Omega.hat.list[[m]])
      # Theta.hat using the weight (in Sigma.A.m) determined by the sample sizes
      KOmega.hat = kronecker(KOmega.hat, Theta.hat.list.trans[[m]])
      # Theta.hat using the weight (in Sigma.A.m) determined by the differences
      KOmega.hat.diff = kronecker(KOmega.hat.diff, Theta.hat.list.trans.diff[[m]])
    }
    
    pre0 = sum(diag(Sigma.X %*% KOmega.hat0)) - log(det(KOmega.hat0))
    pre1 = sum(diag(Sigma.X %*% KOmega.hat)) - log(det(KOmega.hat))
    pre1.diff = sum(diag(Sigma.X %*% KOmega.hat.diff)) - log(det(KOmega.hat.diff))
    
    
    # Theta.hat using the weight (in Sigma.A.m) determined by the sample sizes
    W.list = which.min(c(pre0, pre1))
    if(W.list == 2){
      Omega.hat.final.list = Theta.hat.list.trans
    } else {
      Omega.hat.final.list = t.Omega.hat.list
    }
    Omega.hat.final.sym.list = Omega.hat.final.list
    for (m in 1:M) {
      Omega.hat.final.sym.list[[m]] = Omega.hat.final.list[[m]]
    }
    
    # Theta.hat using the weight (in Sigma.A.m) determined by the differences
    W.list.diff = which.min(c(pre0, pre1.diff))
    if(W.list == 2){
      Omega.hat.final.list.diff = Theta.hat.list.trans.diff
    } else {
      Omega.hat.final.list.diff = t.Omega.hat.list
    }
    Omega.hat.final.sym.list.diff = Omega.hat.final.list.diff
    for (m in 1:M) {
      Omega.hat.final.sym.list.diff[[m]] = Omega.hat.final.list.diff[[m]]
    }
    
  }
  
  if(sel.ind == "fit"){
    # covariance matrices for aggregation & Theta.hat using the weight (in Sigma.A.m) determined by the sample sizes
    init.aggr = Initial.aggr(t.data.aggr, t.lambda.int=t.lambda.int.aggr,
                             method = init.method, cov.select=cov.select.agg.size,
                             c.lam.sepa=c.lam.sepa, c.lam.Tlasso=c.lam.Tlasso,
                             normalize = normalize)
    t.sigma.tilde.list = init.aggr$t.S.hat.list
    
    Omega.res.list = select.1(t.sigma.tilde.list, t.Omega.hat.list, Theta.hat.list.trans, mode.set)
    Omega.hat.final.list = Omega.res.list$Omega.hat.final.list
    Omega.hat.final.sym.list = Omega.res.list$Omega.hat.final.sym.list
    W.list = Omega.res.list$W.list
    
    # covariance matrices for aggregation & Theta.hat using the weight (in Sigma.A.m) determined by the differences
    init.aggr = Initial.aggr(t.data.aggr, t.lambda.int=t.lambda.int.aggr,
                             method = init.method, cov.select=cov.select.agg.diff,
                             c.lam.sepa=c.lam.sepa, c.lam.Tlasso=c.lam.Tlasso,
                             normalize = normalize)
    t.sigma.tilde.list = init.aggr$t.S.hat.list
    
    Omega.res.list.diff = select.1(t.sigma.tilde.list, t.Omega.hat.list, Theta.hat.list.trans.diff, mode.set)
    Omega.hat.final.list.diff = Omega.res.list.diff$Omega.hat.final.list
    Omega.hat.final.sym.list.diff = Omega.res.list.diff$Omega.hat.final.sym.list
    W.list.diff = Omega.res.list.diff$W.list
  }
  
  tensor.GGM.trans.res = list(Omega.list = Omega.hat.final.list,
                              Omega.sym.list = Omega.hat.final.sym.list,
                              Omega.list.diff = Omega.hat.final.list.diff,
                              Omega.sym.list.diff = Omega.hat.final.sym.list.diff,
                              res.trans.list = res.trans,
                              W.list=W.list, W.list.diff=W.list.diff)
  return(tensor.GGM.trans.res)
}



trans.estimate = function(t.data.tran, A.data, A.lambda, A.orac = NULL, t.lambda.int = NULL, 
                         adjust.BIC = FALSE, mode.set = NULL, init.method = "sepa", 
                         init.method.aux = "sepa", init.iter = 3, normalize = TRUE, 
                         theta.algm = "cd", cov.select = "tensor.prod", c.lam.sepa = 20, 
                         c.lam.Tlasso = 20, cn.lam2 = 1, inti.the = TRUE){
  p.vec = dim(t.data.tran)
  M = length(p.vec) - 1
  n.da = p.vec[M + 1]
  p.vec = p.vec[-(M + 1)]
  if (is.null(mode.set)) {
    mode.set = 1:M
  }
  else {
    mode.set = mode.set
  }
  K = length(A.data)
  nA.vec = rep(0, K)
  for (k in 1:K) {
    p.vec.A = dim(A.data[[k]])
    nA.vec[k] = p.vec.A[length(p.vec.A)]
  }
  if (is.null(t.lambda.int)) {
    if (init.method == "sepa") {
      t.lambda.tran = c.lam.sepa * sqrt(p.vec * log(p.vec)/(n.da * 
                                                              prod(p.vec)))
    }
    if (init.method == "Tlasso") {
      t.lambda.tran = c.lam.Tlasso * sqrt(log(p.vec)/(n.da * 
                                                        prod(p.vec)))
    }
    if (M == 2) {
      t.lambda.tran = c.lam.sepa * sqrt(p.vec * log(p.vec)/(n.da * 
                                                              prod(p.vec)))
    }
  }
  else {
    t.lambda.tran = t.lambda.int
  }
  init.res = Initial(t.data.tran, t.lambda.tran, A.data, A.lambda, 
                     A.orac = A.orac, method = init.method, method.aux = init.method.aux, 
                     TT = init.iter, normalize = normalize, mode.set = mode.set)
  init.time = init.res$time
  t.Omega.hat.list = init.res$t.Omega.hat.list
  if (cov.select == "inverse") {
    S.hat.A.list = init.res$S.hat.A.M0
    S.hat.A.diff.list = init.res$S.hat.A.M.diff0
  }
  if (cov.select == "tensor.prod") {
    S.hat.A.list = init.res$S.hat.A.M1
    S.hat.A.diff.list = init.res$S.hat.A.M.diff1
  }
  t1 = proc.time()
  Theta.hat.diff.list = list()
  for (m in mode.set) {
    mi = match(m, mode.set)
    S.hat.A = S.hat.A.diff.list[[mi]]
    Omega.hat0 = t.Omega.hat.list[[m]]
    lam1 = 2 * max(apply(abs(Omega.hat0), 2, sum)) * sqrt(log(p.vec[m])/n.da)
    delta.hat = delta.est(S.hat.A, Omega.hat0, lam1 = lam1)
    h.hat = max(apply(delta.hat, 2, function(x) sum(abs(x))))
    lam2.del = min(h.hat * sqrt(p.vec[m] * log(p.vec[m])/n.da/prod(p.vec)), 
                   h.hat^2)
    lam2.N = sqrt(p.vec[m] * log(p.vec[m])/sum(nA.vec)/prod(p.vec))
    lambda2 = cn.lam2 * min(max(lam2.del, lam2.N), n.da * 
                              lam2.N)
    Omega.hat00 = Omega.hat0 * inti.the + 0 * (!inti.the)
    Theta.tuning.res = Theta.tuning(lambda2, S.hat.A, delta.hat, 
                                    Omega.hat00, n.A = sum(nA.vec), theta.algm = theta.algm, 
                                    adjust.BIC = adjust.BIC)
    Theta.hat.m = Theta.tuning.res$Theta.hat.m
    Theta.hat.diff.list[[mi]] = Theta.hat.m
  }
  Theta.hat.list = list()
  for (m in mode.set) {
    mi = match(m, mode.set)
    S.hat.A = S.hat.A.list[[mi]]
    Omega.hat0 = t.Omega.hat.list[[m]]
    lam1 = 2 * max(apply(abs(Omega.hat0), 2, sum)) * sqrt(log(p.vec[m])/n.da)
    delta.hat = delta.est(S.hat.A, Omega.hat0, lam1 = lam1)
    h.hat = max(apply(delta.hat, 2, function(x) sum(abs(x))))
    lam2.del = min(h.hat * sqrt(p.vec[m] * log(p.vec[m])/n.da/prod(p.vec)), 
                   h.hat^2)
    lam2.N = sqrt(p.vec[m] * log(p.vec[m])/sum(nA.vec)/prod(p.vec))
    lambda2 = cn.lam2 * min(max(lam2.del, lam2.N), n.da * 
                              lam2.N)
    Omega.hat00 = Omega.hat0 * inti.the + 0 * (!inti.the)
    Theta.tuning.res = Theta.tuning(lambda2, S.hat.A, delta.hat, 
                                    Omega.hat00, n.A = sum(nA.vec), theta.algm = theta.algm, 
                                    adjust.BIC = adjust.BIC)
    Theta.hat.m = Theta.tuning.res$Theta.hat.m
    Theta.hat.list[[mi]] = Theta.hat.m
  }
  t.theta = proc.time() - t1
  if (sum(A.orac) > 0) {
    if (cov.select == "inverse") {
      S.hat.A.list.o = init.res$S.hat.A.M0.o
    }
    if (cov.select == "tensor.prod") {
      S.hat.A.list.o = init.res$S.hat.A.M1.o
    }
    Theta.hat.list.o = list()
    for (m in mode.set) {
      mi = match(m, mode.set)
      S.hat.A = S.hat.A.list.o[[mi]]
      Omega.hat0 = t.Omega.hat.list[[m]]
      lam1 = 2 * max(apply(abs(Omega.hat0), 2, sum)) * 
        sqrt(log(p.vec[m])/n.da)
      delta.hat = delta.est(S.hat.A, Omega.hat0, lam1 = lam1)
      lambda2 = cn.lam2 * sqrt(p.vec[m] * log(p.vec[m])/sum(nA.vec[A.orac])/prod(p.vec))
      Theta.tuning.res = Theta.tuning(lambda2, S.hat.A, 
                                      delta.hat, Omega.hat0, n.A = sum(nA.vec[A.orac]), 
                                      theta.algm = theta.algm, adjust.BIC = adjust.BIC)
      Theta.hat.m = Theta.tuning.res$Theta.hat.m
      Theta.hat.list.o[[mi]] = Theta.hat.m
    }
    res.trans = list(Theta.hat.list = Theta.hat.list, Theta.hat.diff.list = Theta.hat.diff.list, 
                     S.hat.A.list = S.hat.A.list, S.hat.A.diff.list = S.hat.A.diff.list, 
                     t.Omega.hat.list = t.Omega.hat.list, init.res = init.res, 
                     init.time = init.time, theta.time = t.theta, Theta.hat.list.o = Theta.hat.list.o, 
                     S.hat.A.list.o = S.hat.A.list.o)
  }
  else {
    res.trans = list(Theta.hat.list = Theta.hat.list, Theta.hat.diff.list = Theta.hat.diff.list, 
                     S.hat.A.list = S.hat.A.list, S.hat.A.diff.list = S.hat.A.diff.list, 
                     t.Omega.hat.list = t.Omega.hat.list, init.res = init.res, 
                     init.time = init.time, theta.time = t.theta)
  }
  return(res.trans)
}








# 获取包内函数的源代码
getAnywhere(trans.estimate)

# pcaPP::cor.fk(X2)内部函数
{
  
  library(pcaPP)
  getAnywhere("cor.fk")
  
  function (x, y = NULL) 
  {
    cor = TRUE
    if (is.null(y)) {
      if (!is.matrix(x) && !is.data.frame(x)) 
        stop("x must be either numeric vector, matrix or data.frame.")
      {
        p <- ncol(x)
        dn <- colnames(x)
        ret <- diag(p)
        dimnames(ret) <- list(dn, dn)
        for (i in 1:p) {
          if (!cor) 
            ret[i, i] <- cor.fk(x[, i], x[, i])
          if (i == p) 
            return(ret)
          ord <- order(x[, i])
          cur.x <- x[ord, i]
          for (j in (i + 1):p) ret[i, j] <- ret[j, i] <- .cor.fk.2d(cur.x, 
                                                                    x[ord, j], cor)
        }
        }
    }
    else {
      if (length(x) != length(y)) 
        stop("x and y must have same length.")
      ord <- order(x)
      return(.cor.fk.2d(x[ord], y[ord], cor))
    }
  }
}

# 加载包
{
library(TransTGGM)
useDynLib(Difdtl)
export(genp,genp1,L1_dts,Dpmdtl,loss,dpmdtl.ic)
importFrom("stats","cor","cov","rnorm","runif")
importFrom("MASS","mvrnorm")
}
