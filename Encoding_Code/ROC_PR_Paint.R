
if(T){
  library(parallel)
  library(foreach)
  library(doParallel)
  library(ggplot2)
  library(openxlsx)
  library(dplyr)
  library(igraph)
  library(abind)
  library(MASS)
  library(Matrix)
  library(mvtnorm)
  library(pROC)
  library(writexl)
  library(tidyr)
  library(readxl)
  setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_4_Test')
  # setwd('/home/chenran/Outcome_Output')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Initial.DiffNet.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Dtrace_Functions_revised.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_STF_ADMM.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/dtl_TL_Solus.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet_Gen_4mtds_Big_Loop.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/DiffNet.GGM.trans_rewrite.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Encoding_Code/Validation_DiffNet_TL.R')
  source('C:/Users/13597/Desktop/Fruit-Gen/MVDN_Code/graph.generate.R')
}

setwd('C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_4_Test/Once_Mtds_p=20_Times=1_nT=40_nS=60_0914_1212')

ROC_PR_Paints <- function(Mtd_Combined_File, selected_sheets, ROC_PR_Otc_File) {
  
  # 设置绘图所需的颜色、形状、大小
  colors <- c("red", "green", "purple", "orange","#FFFF00", "blue",'cyan')
  legend_labels <- c('STF', 'ADMM', 'Dtl.re', 'Dtl.Sig_wgt','Dtl.A2T', 'Dtrace', 'Dts_Data_Pooled')
  shapes <- c(16, 17, 18, 19, 20, 15, 14)
  size <- 1.5  # 点的大小
  
  roc_data <- pr_data <- list()
  
  # 遍历每个选定的sheet，读取数据并保存TPR、FPR和Precision，并加入`sheet`列
  for (i in seq_along(selected_sheets)) {
    print(i)
    sheet <- as.integer(selected_sheets[i])
    data <- read_excel(Mtd_Combined_File, sheet = sheet)
    data <- na.omit(data)  # 移除缺失值
    data <- data[complete.cases(data), ]  # 保留完整的数据行
    
    # 检查数据是否为空
    if (nrow(data) > 0) {
      # 如果不为空，则加入到 roc_data 和 pr_data 中
      data$sheet <- factor(legend_labels[i], levels = legend_labels)  # 使用传入的标签顺序
      roc_data[[legend_labels[i]]] <- data[, c("Avg_FPR", "Avg_TPR", "sheet")]
      pr_data[[legend_labels[i]]] <- data[, c("Avg_TPR", "Avg_Precision", "sheet")]
    } else {
      # 如果为空，保留标签但不添加数据
      roc_data[[legend_labels[i]]] <- data.frame(Avg_FPR = 0, Avg_TPR = 0, sheet = factor(legend_labels[i], levels = legend_labels))
      pr_data[[legend_labels[i]]] <- data.frame(Avg_TPR = 0, Avg_Precision = 0, sheet = factor(legend_labels[i], levels = legend_labels))
    }
  }
  
  # 将所有ROC数据组合到一个数据框中
  roc_data_combined <- do.call(rbind, roc_data)
  roc_data_combined$sheet <- factor(roc_data_combined$sheet, levels = legend_labels)
  ### 绘制ROC曲线 ###
  roc_plot <- ggplot(roc_data_combined, aes(x = Avg_FPR, y = Avg_TPR, color = sheet)) +
    geom_line(na.rm = TRUE) +  # 去除 NA 的行
    geom_point(aes(shape = sheet), size = size, na.rm = TRUE) +
    scale_color_manual(values = colors, labels = legend_labels) +  # 为不同sheet设置颜色和标签
    scale_shape_manual(values = shapes, labels = legend_labels) +  # 为不同sheet设置形状和标签
    labs(title = "ROC Curves", x = "False Positive Rate (FPR)", y = "True Positive Rate (TPR)") +
    theme_minimal() +
    theme(legend.title = element_text(size = 12), # 保留图例标题
          legend.text = element_text(size = 10),  # 图例文本大小
          plot.title = element_text(hjust = 0.5, size = 15))  # 保留标题，并设置居中和大小
  
  # 设置白色背景并保存
  roc_plot <- roc_plot + theme_minimal(base_size = 15) +
    theme(panel.background = element_rect(fill = "white"),
          plot.background = element_rect(fill = "white"))
  
  # 保存ROC曲线
  ggsave(filename = paste0("ROC_", ROC_PR_Otc_File), plot = roc_plot, width = 8, height = 6)
  
  
  # 将所有PR数据组合到一个数据框中
  pr_data_combined <- do.call(rbind, pr_data)
  pr_data_combined$sheet <- factor(pr_data_combined$sheet, levels = legend_labels)
  ### 绘制PR曲线 ###
  pr_plot <- ggplot(pr_data_combined, aes(x = Avg_TPR, y = Avg_Precision, color = sheet)) +
    geom_line(na.rm = TRUE) +  # 去除 NA 的行
    geom_point(aes(shape = sheet), size = size, na.rm = TRUE) +
    scale_color_manual(values = colors, labels = legend_labels) +  # 为不同sheet设置颜色和标签
    scale_shape_manual(values = shapes, labels = legend_labels) +  # 为不同sheet设置形状和标签
    labs(title = "PR Curves", x = "TRUE Positive Rate (TPR)", y = "Precision (1-FDR)") +
    theme_minimal() +
    theme(legend.title = element_text(size = 12), # 保留图例标题
          legend.text = element_text(size = 10),  # 图例文本大小
          plot.title = element_text(hjust = 0.5, size = 15))  # 保留标题，并设置居中和大小
  
  pr_plot <- pr_plot + theme_minimal(base_size = 15) +
    theme(panel.background = element_rect(fill = "white"),
          plot.background = element_rect(fill = "white"))
  
  ggsave(filename = paste0("PR_", ROC_PR_Otc_File), plot = pr_plot, width = 8, height = 6)
}

Mtd_Combined_File <- 'Once_Mtds_p=20_Times=1_nT=40_nS=60_0914_1212.xlsx'
ROC_PR_Otc_File  <- paste0('Once_Mtds_p=20_Times=1_nT=40_nS=60_0914_1212_4test', ".png")
ROC_PR_Paints(Mtd_Combined_File, c(6), ROC_PR_Otc_File = ROC_PR_Otc_File)


getwd()
