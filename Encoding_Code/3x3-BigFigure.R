# Load required libraries
library(readxl)
library(ggplot2)
library(ggpubr)
library(stringr)
library(gridExtra)  # For arranging with text



ROC_PR_BigFigure <- function(parent_folder, graph_folder){
  # Set working directory
  setwd(parent_folder)
  graph_names <- c("scale-free", "small-world", "Random")
  param_part <- str_extract(graph_folders[1], "p=\\d+_nT=\\d+_nS=\\d+")
  
  # Define file name suffix and legend
  Gns_name <- "Dtrace_Pooled_TDN_ONDSA_TransCLIME.xlsx"
  legend_DiffNet <- c("Dtrace", "Pooled", "TransDNet", "ONDSA", "TransCLIME—Δ")  # Adjust if ONDSA produces multiple Δ; assuming one sheet per method
  
  # Initialize nested list for data
  graph_KAh.Gns <- vector("list", length(graph_names))
  names(graph_KAh.Gns) <- graph_names
  for (graph in graph_names) {
    graph_KAh.Gns[[graph]] <- vector("list", 3)
    names(graph_KAh.Gns[[graph]]) <- as.character(1:3)
  }
  
  # Load data
  for (i in seq_along(graph_folders)) {
    folder <- graph_folders[i]
    graph <- graph_names[i]
    
    for (KAh in 1:3) {
      KAh_Gns.xlsx <- paste0(folder, "/KAh = ", KAh, "_", Gns_name)
      sheet_names <- excel_sheets(KAh_Gns.xlsx)
      
      all_gns <- lapply(sheet_names, function(sheet) {
        read_excel(KAh_Gns.xlsx, sheet = sheet)
      })
      
      # Assume sheets correspond to legend in order; adjust if sheet names differ
      names(all_gns) <- legend_DiffNet
      
      graph_KAh.Gns[[graph]][[as.character(KAh)]] <- all_gns
    }
  }
  
  # Define colors for methods
  method_colors <- c("Dtrace" = "blue", "Pooled" = "green", "TransDNet" = "red", "ONDSA" = "purple", "TransCLIME—Δ" = "orange")
  
  # Function to create ROC plot for a given graph and KAh (no title)
  create_roc_plot <- function(graph, KAh) {
    data_list <- graph_KAh.Gns[[graph]][[as.character(KAh)]]
    
    # Combine data into long format
    df_all <- do.call(rbind, lapply(seq_along(legend_DiffNet), function(j) {
      df <- data_list[[j]]
      if (nrow(df) > 0) {
        df$method <- legend_DiffNet[j]
        return(df)
      }
    }))
    df_all <- df_all[!(is.na(df_all$FPR) | (df_all$FPR == 0 & df_all$TPR == 0)), ]
    # Plot ROC without title
    p <- ggplot(df_all, aes(x = FPR, y = TPR, color = method)) +
      geom_line(linewidth = 1) +
      scale_color_manual(values = method_colors) +
      scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0), limits = c(0, 1)) +   # 强制显示 0~1 的刻度
      scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0), limits = c(0, 1)) +   # y 轴也统一（可选，但推荐）
      theme_bw() +
      labs(x = "False Positive Rate (FPR)",
           y = "True Positive Rate (TPR)") +
      theme(legend.position = "none")  # Legend will be shared
    
    return(p)
  }
  
  # Function to create PR plot for a given graph and KAh (no title)
  create_pr_plot <- function(graph, KAh) {
    data_list <- graph_KAh.Gns[[graph]][[as.character(KAh)]]
    
    # Combine data into long format
    df_all <- do.call(rbind, lapply(seq_along(legend_DiffNet), function(j) {
      df <- data_list[[j]]
      if (nrow(df) > 0) {
        df$method <- legend_DiffNet[j]
        return(df)
      }
    }))
    df_all <- df_all[!(is.na(df_all$Precision) | (df_all$TPR == 0 & df_all$Precision == 0)), ]
    # Plot PR without title
    p <- ggplot(df_all, aes(x = TPR, y = Precision, color = method)) +  # TPR is Recall
      geom_line(linewidth = 1) +
      scale_color_manual(values = method_colors) +
      scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0), limits = c(0, 1)) +   # 强制显示 0~1 的刻度
      scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0), limits = c(0, 1)) +   # y 轴也统一（可选，但推荐）
      theme_bw() +
      labs(x = "Recall (TPR)",
           y = "Precision") +
      theme(legend.position = "none")  # Legend will be shared
    
    return(p)
  }
  
  # Generate ROC plots
  roc_plots <- list()
  count <- 1
  for (graph in graph_names) {
    for (KAh in 1:3) {
      roc_plots[[count]] <- create_roc_plot(graph, KAh)
      count <- count + 1
    }
  }
  
  # Generate PR plots
  pr_plots <- list()
  count <- 1
  for (graph in graph_names) {
    for (KAh in 1:3) {
      pr_plots[[count]] <- create_pr_plot(graph, KAh)
      count <- count + 1
    }
  }
  
  # Create text grobs for labels
  blank <- ggplot() + theme_void()
  col_labels <- lapply(1:3, function(k) {
    ggplot() + 
      annotate("text", x = 0.5, y = 0.35, label = paste("KAh =", k), size = 5.5, fontface = "bold") + 
      theme_void()
  })
  
  # 创建行标签（graph），字体稍大，角度 90 度，位置居中
  row_labels <- lapply(graph_names, function(g) {
    ggplot() + 
      annotate("text", x = 0.5, y = 0.5, label = g, size = 6, fontface = "bold", angle = 90) + 
      theme_void()
  })
  
  # 空白占位（左上角）
  blank <- ggplot() + theme_void()
  
  # 对于 ROC 的网格布局
  # widths: 第一列（行标签）更窄一些，后面三列等宽
  roc_grid <- arrangeGrob(
    grobs = c(
      list(blank),                  # 左上空白
      as.list(col_labels),          # KAh=1,2,3
      row_labels[[1]], roc_plots[1:3],
      row_labels[[2]], roc_plots[4:6],
      row_labels[[3]], roc_plots[7:9]
    ),
    ncol = 4,
    widths  = c(0.07, 1, 1, 1),     # 左侧行标签列变窄
    heights = c(0.08, 1, 1, 1)      # 上方标题行稍矮
  )
  
  # 提取公共图例
  legend <- get_legend(
    roc_plots[[1]] + 
      theme(legend.position = "bottom",      
            legend.text = element_text(size = 18),      # 图例文字放大
            legend.title = element_text(size = 1),     # 图例标题放大
            legend.key.size = unit(2, "lines")        # 图例线条/色块放大
            ) + 
      guides(color = guide_legend(title = "methods", nrow = 1))
  )
  
  # 组合：网格 + 下方图例
  roc_figure <- grid.arrange(roc_grid, legend, ncol = 1, heights = c(9, 1))
  
  # 同理处理 PR 图
  pr_grid <- arrangeGrob(
    grobs = c(
      list(blank),
      as.list(col_labels),
      row_labels[[1]], pr_plots[1:3],
      row_labels[[2]], pr_plots[4:6],
      row_labels[[3]], pr_plots[7:9]
    ),
    ncol = 4,
    widths  = c(0.07, 1, 1, 1),
    heights = c(0.08, 1, 1, 1)
  )
  
  pr_figure <- grid.arrange(pr_grid, legend, ncol = 1, heights = c(9, 1))
  
  # 保存（建议增大高度/宽度让间距更舒适）
  ggsave(paste0("ROC_", param_part, "_3x3_newcolor.png"), roc_figure, width = 13, height = 14, dpi = 400)
  ggsave(paste0("PR_", param_part, "_3x3_newcolor.png"), pr_figure, width = 13, height = 14, dpi = 400)
}

parent_folder <- "C:/Users/13597/Desktop/Fruit-Gen/2024_My_Code/Files_Generated/Files_Gen_260212"

folder_groups <- list(
  c("scale-free_3_p=50_nT=60_nS=60_4_8_0311_002115",
    "small-world_3_p=50_nT=60_nS=60_4_8_0311_024559",
    "random_3_p=50_nT=60_nS=60_4_8_0311_050549"),
  
  c("scale-free_3_p=50_nT=80_nS=80_4_8_0311_073355",
    "small-world_3_p=50_nT=80_nS=80_4_8_0311_085843",
    "random_3_p=50_nT=80_nS=80_4_8_0311_120410"),
  
  c("scale-free_3_p=50_nT=100_nS=100_4_8_0311_135018",
    "small-world_3_p=50_nT=100_nS=100_4_8_0311_170457",
    "random_3_p=50_nT=100_nS=100_4_8_0311_190115"),
  
  c("scale-free_3_p=100_nT=100_nS=100_4_8_0311_221540",
    "small-world_3_p=100_nT=100_nS=100_4_8_0313_061613",
    "random_3_p=100_nT=100_nS=100_4_8_0314_034958"),
  
  c("scale-free_3_p=100_nT=150_nS=150_4_8_0314_133802",
    "small-world_3_p=100_nT=150_nS=150_4_8_0315_030919",
    "random_3_p=100_nT=150_nS=150_4_8_0315_122105"),
  
  c("scale-free_3_p=100_nT=200_nS=200_4_8_0315_184715",
    "small-world_3_p=100_nT=200_nS=200_4_8_0317_114238",
    "random_3_p=100_nT=200_nS=200_4_8_0317_212639"),
  
  c("scale-free_3_p=150_nT=120_nS=120_4_10_0212_183650",
    "small-world_3_p=150_nT=120_nS=120_4_10_0220_135550",
    "random_3_p=150_nT=120_nS=120_4_10_0221_025809"),
  
  c("scale-free_3_p=150_nT=200_nS=200_4_8_0",
    "small-world_3_p=150_nT=200_nS=200_4_8_0304_140556",
    "random_3_p=150_nT=200_nS=200_4_8_0217_114327"),
  
  c("scale-free_3_p=150_nT=300_nS=300_4_8_0221_000643",
    "small-world_3_p=150_nT=300_nS=300_4_8_0",
    "random_3_p=150_nT=300_nS=300_4_8_0220_083842"),
  
  c("scale-free_3_p=200_nT=300_nS=300_4_8_0303_233820",
    "small-world_3_p=200_nT=300_nS=300_4_8_0302_212654",
    "random_3_p=200_nT=300_nS=300_4_8_0311_002015"),
  
  c("scale-free_3_p=200_nT=400_nS=400_4_8_0312_103505",
    "small-world_3_p=200_nT=400_nS=400_4_8_0315_184213",
    "random_3_p=200_nT=400_nS=400_4_8_0315_184321")
)

for (graph_folders in folder_groups) {
  message("Processing: ", graph_folders[1])
  tryCatch(
    ROC_PR_BigFigure(parent_folder, graph_folders),
    error = function(e) message("Error in group ", graph_folders[1], ": ", e$message)
  )
}

# random没run,sf/sm没run完
# "scale-free_3_p=200_nT=200_nS=200_4_8_0316_004129",
# "small-world_3_p=200_nT=200_nS=200_4_8_0318_015653",


# SM没run完


