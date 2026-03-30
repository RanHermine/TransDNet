library(readxl)
library(writexl)
library(ggplot2)

# 加载您的函数
source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Orig_loss_Func/Validation_DiffNet_TL.R')

# ============================================
# 1. 设置路径参数
# ============================================

# 基础路径（两个文件夹的父目录）
base_path <- "C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_260212"

# 两个大文件夹名称
folder_list <- c(
  "random_3_p=100_nT=150_nS=150_4_8_0315_122105",
  "random_3_p=100_nT=150_nS=150_4_8_0315_122105"
)
  
# 完整路径
folder_paths <- file.path(base_path, folder_list)

# ============================================
# 2. 提取共同前缀作为输出文件夹名称
# ============================================

get_common_prefix <- function(str1, str2) {
  # 将字符串拆分为字符向量
  chars1 <- strsplit(str1, "")[[1]]
  chars2 <- strsplit(str2, "")[[1]]
  
  # 找到最短长度
  min_len <- min(length(chars1), length(chars2))
  
  # 找到最后一个匹配的位置
  last_match <- 0
  for (i in 1:min_len) {
    if (chars1[i] == chars2[i]) {
      last_match <- i
    } else {
      break
    }
  }
  
  # 返回共同前缀
  if (last_match > 0) {
    return(substr(str1, 1, last_match))
  } else {
    return("Merged_Result")
  }
}

# 获取输出文件夹名称
output_folder_name <- get_common_prefix(folder_list[1], folder_list[2])
cat(sprintf("检测到共同前缀: %s\n", output_folder_name))

# 创建输出文件夹路径
output_folder <- file.path(base_path, output_folder_name)
if (!dir.exists(output_folder)) {
  dir.create(output_folder, recursive = TRUE)
  cat(sprintf("创建输出文件夹: %s\n", output_folder))
} else {
  cat(sprintf("使用已有输出文件夹: %s\n", output_folder))
}

# ============================================
# 3. 其他参数设置
# ============================================

legend_DiffNet <- c("Dtrace", "Pooled", "TDN", "ONDSA", "TransCLIME-Δ") 
KAh_list <- c(1, 2, 3)
max_iter_per_folder <- 15  # 根据实际最大iter数调整

# ============================================
# 4. 对每个KAh进行处理
# ============================================

for (KAh in KAh_list) {
  
  cat(sprintf("\n========== 处理 KAh = %d ==========\n", KAh))
  
  # 动态收集所有成功读取的数据
  gns_df_list <- list()
  
  # 遍历两个文件夹收集数据
  for (i in seq_along(folder_paths)) {
    folder <- folder_paths[i]
    folder_name <- folder_list[i]  # 用于显示
    
    kAh_path <- file.path(folder, paste0('KAh', KAh))
    
    # 如果KAh文件夹不存在，跳过
    if (!dir.exists(kAh_path)) {
      cat(sprintf("  跳过不存在的KAh路径: %s\n", kAh_path))
      next
    }
    
    # 遍历该文件夹下所有iter文件夹
    for (iter in 1:max_iter_per_folder) {
      iter_path <- file.path(kAh_path, paste0('iter', iter))
      
      # 检查iter文件夹是否存在
      if (!dir.exists(iter_path)) {
        next
      }
      
      # 构建文件名（注意空格：KAh =  x _DeltaAtoTL.Gns.xlsx）
      gns_file <- file.path(iter_path, paste('KAh = ', KAh ,'_DeltaAtoTL.Gns.xlsx'))
      
      # 检查文件是否存在
      if (!file.exists(gns_file)) {
        cat(sprintf("  警告: 文件缺失: %s/KAh%d/iter%d\n", folder_name, KAh, iter))
        next
      }
      
      # 读取所有sheet
      tryCatch({
        sheets <- excel_sheets(gns_file)
        
        # 读取每个sheet
        gns_KAh_xlsx.list <- lapply(seq_along(sheets), function(i) {
          df <- read_excel(gns_file, sheet = i)
          as.data.frame(df)
        })
        
        # 为list命名
        if (length(gns_KAh_xlsx.list) <= length(legend_DiffNet)) {
          names(gns_KAh_xlsx.list) <- legend_DiffNet[1:length(gns_KAh_xlsx.list)]
        } else {
          names(gns_KAh_xlsx.list) <- paste0("Method_", 1:length(gns_KAh_xlsx.list))
        }
        
        # 添加到总列表
        gns_df_list[[length(gns_df_list) + 1]] <- gns_KAh_xlsx.list
        
        cat(sprintf("  成功读取 [%2d]: %s/KAh%d/iter%d (%d sheets)\n", 
                    length(gns_df_list), folder_name, KAh, iter, length(sheets)))
        
      }, error = function(e) {
        cat(sprintf("  错误: 读取失败 %s/KAh%d/iter%d: %s\n", 
                    folder_name, KAh, iter, e$message))
      })
    }
  }
  
  iter_all_num <- length(gns_df_list)
  cat(sprintf("KAh=%d: 总共成功读取 %d 个有效重复\n", KAh, iter_all_num))
  
  if (iter_all_num == 0) {
    warning(sprintf("KAh=%d: 未读取到任何有效数据，跳过", KAh))
    next
  }
  
  # ============================================
  # 5. 对收集到的重复做平均
  # ============================================
  # ============================================
  # 5. 对收集到的重复做平均（仅平均FPR, TPR, Precision）
  # ============================================
  
  n_methods <- length(gns_df_list[[1]])
  method_names <- names(gns_df_list[[1]])
  
  cat(sprintf("  方法数量: %d (%s)\n", n_methods, paste(method_names, collapse=", ")))
  
  Average.Gns <- vector('list', n_methods)
  names(Average.Gns) <- method_names
  
  for (method_idx in 1:n_methods) {
    method_name <- method_names[method_idx]
    method_data_list <- lapply(gns_df_list, function(x) x[[method_idx]])
    
    # 找到所有数据框中都存在的列
    common_cols <- Reduce(intersect, lapply(method_data_list, names))
    
    # 对齐行数（使用最小行数）
    n_rows <- min(sapply(method_data_list, nrow))
    if (n_rows == 0) {
      warning(sprintf("方法 %s 没有数据行", method_name))
      next
    }
    
    # 使用第一个数据框作为基础模板（保留所有列）
    base_df <- method_data_list[[1]][1:n_rows, , drop = FALSE]
    avg_df <- base_df
    
    # 只对FPR, TPR, Precision三列进行平均
    cols_to_avg <- c("FPR", "TPR", "Precision")
    cols_to_avg <- intersect(cols_to_avg, common_cols)
    
    if (length(cols_to_avg) > 0) {
      # 初始化求和矩阵
      sum_matrix <- matrix(0, nrow = n_rows, ncol = length(cols_to_avg))
      colnames(sum_matrix) <- cols_to_avg
      
      # 对指定列求和
      valid_count <- 0
      for (i in 1:iter_all_num) {
        df <- method_data_list[[i]]
        if (nrow(df) < n_rows) next
        
        mat <- as.matrix(df[1:n_rows, cols_to_avg, drop = FALSE])
        mat[is.na(mat)] <- 0
        mat[is.infinite(mat)] <- 0
        
        sum_matrix <- sum_matrix + mat
        valid_count <- valid_count + 1
      }
      
      # 计算平均并替换到结果中
      avg_matrix <- sum_matrix / valid_count
      
      for (col in cols_to_avg) {
        avg_df[[col]] <- avg_matrix[, col]
      }
    }
    
    Average.Gns[[method_idx]] <- avg_df
  }
  
  # ============================================
  # 6. 保存结果到输出文件夹
  # ============================================
  
  # 构建输出文件名（包含重复次数）
  output_file <- file.path(output_folder, 
                           sprintf('KAh = %d_Dtrace_Pooled_TDN_ONDSA_TransCLIME.xlsx', KAh))
  
  write_xlsx(Average.Gns, output_file)
  cat(sprintf("  已保存平均结果: %s\n", basename(output_file)))
  
  # ============================================
  # 7. 绘制PR和ROC曲线（保存到输出文件夹）
  # ============================================
  
  # 临时切换工作目录以保存图片到输出文件夹
  old_wd <- getwd()
  setwd(output_folder)
  
  DeltaAtoTL_PRAUC(
    Average.Gns,
    legend_DiffNet,
    list(),
    KAh,
    paste0('KAh = ', KAh, "重复", iter_all_num, "次平均")
  )
  
  setwd(old_wd)  # 恢复工作目录
  
  cat(sprintf("KAh=%d: PR和ROC曲线已保存到 %s\n", KAh, output_folder))
}

cat(sprintf("\n========== 所有KAh处理完成 ==========\n"))
cat(sprintf("所有结果保存在: %s\n", output_folder))



