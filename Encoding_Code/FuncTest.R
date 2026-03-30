





Orac_Detect_Parallel <- function(SigmaX.list, SigmaY.list, delta.0.hat, nx.vec, wgt.mtd.idx, rho, alpha.num, lam2 = NULL){
  lapply(c("parallel", "foreach", "doParallel"), library, character.only = TRUE)
  
  num_cores <- min(detectCores()-2,K)   # 单线
  # num_cores <- min(detectCores()-2, 4)    # 并行
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  
  clusterExport(cl, varlist = c("SigmaX.list", "SigmaY.list", "delta.0.hat", "nx.vec", "wgt.mtd.idx", "rho", "alpha.num", "lam2"), envir = environment())
  clusterEvalQ(cl, {
    # source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_LossF_Altered.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Dtrace_Functions_revised.R')
    source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/dtl_TL_Solus.R')}
  )
  single_OracleDetect <- function(i){
    # i >= 2
    SigmaX.list <- SigmaX.list[c(1,i)]
    SigmaY.list <- SigmaY.list[c(1,i)]
    nx.vec <- nx.vec[c(1,i)]

    Oracle_Auxi_Otc <- DeltaA.MNO.Dts(SigmaX.list, SigmaY.list, delta.0.hat, BDiff.est.stf = NULL, nx.vec,
                                      wgt.mtd.idx, rho, lam2 = NULL,alpha.num, norm_idx = 2, Orac_Detect = T)
    #  返回的是Δ from Target+One_Auxi 的loss函数值
    loss.norms <- Oracle_Auxi_Otc$loss.norms
    loss.norms <- c(i, loss.norms)
    # Dynamically create the logfile name based on the value of i
    logfile <- paste0("loss_log_", i, ".txt")
    
    # Log the loss.norms into the dynamically generated logfile
    write(paste("i =", i, "Loss Norms:", paste(loss.norms, collapse = ", ")), 
          file = logfile, append = TRUE)
    
    auxi_optIdx <- c(i, Oracle_Auxi_Otc$opt)  # 返回六个norm下使得loss最低的索引
    DiffNet.ret.list <- Oracle_Auxi_Otc$DiffNet.ret.list
    lam2.list <- Oracle_Auxi_Otc$lam2.list
    return(list(loss.norms = loss.norms,  auxi_optIdx = auxi_optIdx,    # 返回的是vec
                DiffNet.ret.list = DiffNet.ret.list, lam2.list = lam2.list))  # 返回的是list
  }
  results <- parLapply(cl, 2:length(nx.vec), single_OracleDetect)
  stopCluster(cl)
  
  # 处理并行结果，将它们合并到一个数据框和一个列表中
  loss.norms.all <- do.call(rbind, lapply(results, function(x) x$loss.norms))
  colnames(loss.norms.all) <- c('Index', 'max', 'l1', 'l1_row', 'spectral', 'Frob', 'Nuclear')
  
  auxi_optIdx.all <- do.call(rbind, lapply(results, function(x) x$auxi_optIdx))
  colnames(auxi_optIdx.all) <- c('Index', 'max', 'l1', 'l1_row', 'spectral', 'Frob', 'Nuclear')
  
  # 将结果按列表合并
  DiffNet.ret.list.all <- lapply(results, function(x) x$DiffNet.ret.list)
  lam2.list.all <- lapply(results, function(x) x$lam2.list)
  
  # 返回最终结果
  return(list(
    loss.norms = loss.norms.all,  # data.frame of loss.norms
    auxi_optIdx = auxi_optIdx.all,  # data.frame of auxi_optIdx
    DiffNet.ret.list = DiffNet.ret.list.all,  # list of matrices (DiffNet.ret.list)
    lam2.list = lam2.list.all  # list of lam2 values
  ))
}



