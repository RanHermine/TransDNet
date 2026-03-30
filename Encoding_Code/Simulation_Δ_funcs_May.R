install.packages("devtools")
library(devtools)
install_github('jijiadong/MVDN')
library(MVDN)

# Difdtl_H Yuan
# 链接上Difdtl代码
source('C:/Users/13597/Desktop/Fruit-Gen/Difdtl_code/Example_Difdtl.R')
source('C:/Users/13597/Desktop/Fruit-Gen/MVDN_Code/Example_MVDN.R')
source('C:/Users/13597/Desktop/Fruit-Gen/Difdtl_code/Example_Difdtl.R')

# 生成矩阵元素的列表
SigmaY.list <- Delta.list <- SigmaX.list <- vector("list", K+1)

# 判断矩阵是否为正定矩阵
is.pos.def <- function(mat) {
  if (!isSymmetric(mat)) {
    return(FALSE)
  }
  eigenvalues <- eigen(mat, only.values = TRUE)$values
  return(all(eigenvalues > 0))
}

# 计算每个正定矩阵的逆
inv.mat.li <- function(mat.li) {
  lapply(mat.li, function(mat) {
    if (is.pos.def(mat)) {
      return(solve(mat))
    } else {
      stop("This matrix is not positive definite")
    }
  })
}

# TransCLIME_Sai Li

# 数据生成，生成四种Ω矩阵
DataGen<-function(K,A.size,h, n.vec,s=10, p=100,type='Toep', ntest=100){
  
  if(type=='Toep'){
    Theta<-toeplitz(0.6^(1:p)*2)
    Theta[which(abs(Theta)<=0.05, arr.ind=T)]<- 0
  }else if(type=='Bdiag'){
    Theta<-kronecker(diag(p/4), toeplitz(c(1.2,0.9,0.6,0.3)))
  }else{
    Theta<-diag(1,p)+matrix(runif(p^2,0, 0.8),ncol=p,nrow=p)
    Theta<-(Theta+t(Theta))/2
    for(j in 1:p){
      for(l in 1:p){
        Theta[j,l]=Theta[j,l]/sqrt(abs(j-l)+1)
      }
    }
    for(j in 1:p){
      Theta[,j]<-Theta[,j]*(abs(Theta[,j])>=quantile(abs(Theta[,j]),1-s/p))
      Theta[j,]<-Theta[j,]*(abs(Theta[j,])>=quantile(abs(Theta[j,]),1-s/p))
    }
    Theta<-diag(max(0.1-min(eigen(Theta)$values),0),p)+Theta
  }
  Sig<- solve(Theta)
  X<-rmvnorm(n.vec[1],rep(0,p), sigma=Sig)
  Theta.out<-diag(1,p)
  Omega.vec<-0
  for(k in 1 : K){
    if(k<=A.size){
      Delta.k<-matrix(rbinom(p^2,size=1,prob=0.1)*runif(p^2,-h/p,h/p),ncol=p)
      #  cat(max(colSums(abs(Delta.k))),'\n')
      Sig.k<-(diag(1,p)+Delta.k)%*%Sig 
      Sig.k<-(Sig.k+t(Sig.k))/2
      if(min(eigen(Sig.k)$values)<0.05){
        Sig.k<-Sig.k+diag(0.1-min(eigen(Sig.k)$values),p)
      }
      X<- rbind(X, rmvnorm(n.vec[k+1],rep(0,p), sigma=Sig.k))
    }else{
      #Delta.out<-diag(0.5,p)+matrix(rbinom(p^2,size=1,prob=0.4)*runif(p^2,-0.2,0.2),ncol=p)
      Delta.out<-diag(1,p)+matrix(rbinom(p^2,size=1,prob=0.1)*0.4,ncol=p)
      Sig.k<-(diag(1,p)+Delta.out)%*%Sig
      Sig.k<-(Sig.k+t(Sig.k))/2
      if(min(eigen(Sig.k)$values)<0.05){
        Sig.k<-Sig.k+diag(0.1-min(eigen(Sig.k)$values),p)
      }
      X<- rbind(X, rmvnorm(n.vec[k+1],rep(0,p), sigma=Sig.k))
    }
    Omega.vec<-c(Omega.vec, max(colSums(abs(diag(1,p)-Sig.k%*%Theta))))
    
  }
  cat(Omega.vec,'\n')
  list(X=X, Theta0=Theta, X.test=rmvnorm(ntest,rep(0,p), sigma=Sig), Omega.l1=max(Omega.vec))
  
}

# BH校正 & FDR检验
BH.func<-function(z.abs,alpha, plot=F){
  M=length(z.abs)
  fdr.est<-NULL
  t.seq<-seq(0,sqrt(2*log(M)-2*log(log(M))),0.01)
  for(t in t.seq){
    fdr.est<-c(fdr.est,M*2*(1-pnorm(t))/max(sum(z.abs>= t),1))
  }
  t.hat<-NULL
  t.hat<- t.seq[which(fdr.est<=alpha)[1]]
  if(plot){
    plot(t.seq,fdr.est, type='l')
    abline(h=alpha, col='blue')
  }
  
  if(is.na(t.hat)){
    t.hat<-sqrt(2*log(M))
  }
  #cat(t.hat, which(Z.w > t.hat),'\n')
  which(z.abs >= t.hat)
}



# _确保正定性
# 将最小的特征值升到0.1以上
if(min(eigen(Sig.k)$values)<0.05){
  Sig.k<-Sig.k+diag(0.1-min(eigen(Sig.k)$values),p)
}

SigmaX.list <- lapply(SigmaX.list,function(x) x +diag(p))  # 给SigmaX.list每个Σx加上diag(p)

# 判断矩阵是否存在NULL或者NA
for (i in 1:length(nx.vec)){
  if (any(is.na( Delta.list[[i]])) || is.null( Delta.list[[i]])) {
    print("Warning: r Delta.list contains NA or is NULL.\n")
  }
}


# 用dmpdtl获得ret(列表)之后，用dpmdtl.ic选取最优的矩阵

DeltaBest.idx <- dpmdtl.ic(SigmaX, SigmaY, ret.list, n, penalty)[[3]]


# 2024/08/14
write.csv(stf.all.Gns, 'stf.TL.Gns.csv')
write.csv(admm.all.Gns, 'ADMM.TL.Gns.csv')
# write.csv(Method_3rd_4th.all.Gns, 'Method_3rd_4th.Gns.csv')
write.csv(Method_Dtl_re, "Method_Dtl_re.csv", row.names = FALSE)
write.csv(Method_Dtl_sigma_wgt, "Method_Dtl_sigma_wgt.csv", row.names = FALSE)


















