library(readxl)
library(dplyr)
data_dir <- file.path(dirname(Encoding_Code_path), 'Files_Generated', 'Files_Gen_260212', '实例结果01')

dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
setwd(data_dir)

# ── 1. 读取矩阵 ──────────────────────────────────────────
df <- read_excel("transdiffnet_pku.xlsx", sheet = "Matrix_1")
df <- as.data.frame(df)
rownames(df) <- df[[1]]
df <- df[, -1]

# ── 2. 脑区编号 → 缩写 字典 ──────────────────────────────
aal_abbr <- c(
  "Mean_2001"="FAG",   "Mean_2002"="FAD",   "Mean_2101"="F1G",   "Mean_2102"="F1D",
  "Mean_2111"="F1OG",  "Mean_2112"="F1OD",  "Mean_2201"="F2G",   "Mean_2202"="F2D",
  "Mean_2211"="F2OG",  "Mean_2212"="F2OD",  "Mean_2301"="F3OPG", "Mean_2302"="F3OPD",
  "Mean_2311"="F3TG",  "Mean_2312"="F3TD",  "Mean_2321"="F3OG",  "Mean_2322"="F3OD",
  "Mean_2331"="ORG",   "Mean_2332"="ORD",   "Mean_2401"="SMAG",  "Mean_2402"="SMAD",
  "Mean_2501"="COBG",  "Mean_2502"="COBD",  "Mean_2601"="FMG",   "Mean_2602"="FMD",
  "Mean_2611"="FMOG",  "Mean_2612"="FMOD",  "Mean_2701"="GRG",   "Mean_2702"="GRD",
  "Mean_3001"="ING",   "Mean_3002"="IND",   "Mean_4001"="CIAG",  "Mean_4002"="CIAD",
  "Mean_4011"="CINMG", "Mean_4012"="CINMD", "Mean_4021"="CIPG",  "Mean_4022"="CIPD",
  "Mean_4101"="HIPPOG","Mean_4102"="HIPPOD","Mean_4111"="PARA_HIPPOG","Mean_4112"="PARA_HIPPOD",
  "Mean_4201"="AMYGDG","Mean_4202"="AMYGDD","Mean_5001"="V1G",   "Mean_5002"="V1D",
  "Mean_5011"="QG",    "Mean_5012"="QD",    "Mean_5021"="LINGG", "Mean_5022"="LINGD",
  "Mean_5101"="O1G",   "Mean_5102"="O1D",   "Mean_5201"="O2G",   "Mean_5202"="O2D",
  "Mean_5301"="O3G",   "Mean_5302"="O3D",   "Mean_5401"="FUSIG", "Mean_5402"="FUSID",
  "Mean_6001"="PAG",   "Mean_6002"="PAD",   "Mean_6101"="P1G",   "Mean_6102"="P1D",
  "Mean_6201"="P2G",   "Mean_6202"="P2D",   "Mean_6211"="GSMG",  "Mean_6212"="GSMD",
  "Mean_6221"="GAG",   "Mean_6222"="GAD",   "Mean_6301"="PQG",   "Mean_6302"="PQD",
  "Mean_6401"="LPCG",  "Mean_6402"="LPCD",  "Mean_7001"="NCG",   "Mean_7002"="NCD",
  "Mean_7011"="NLG",   "Mean_7012"="NLD",   "Mean_7021"="PALLG", "Mean_7022"="PALLD",
  "Mean_7101"="THAG",  "Mean_7102"="THAD",  "Mean_8101"="HESCHLG","Mean_8102"="HESCHLD",
  "Mean_8111"="T1G",   "Mean_8112"="T1D",   "Mean_8121"="T1AG",  "Mean_8122"="T1AD",
  "Mean_8201"="T2G",   "Mean_8202"="T2D",   "Mean_8211"="T2AG",  "Mean_8212"="T2AD",
  "Mean_8301"="T3G",   "Mean_8302"="T3D",   "Mean_9001"="CERCRU1G","Mean_9002"="CERCRU1D",
  "Mean_9011"="CERCRU2G","Mean_9012"="CERCRU2D","Mean_9021"="CER3G","Mean_9022"="CER3D",
  "Mean_9031"="CER4_5G","Mean_9032"="CER4_5D","Mean_9041"="CER6G","Mean_9042"="CER6D",
  "Mean_9051"="CER7BG","Mean_9052"="CER7BD","Mean_9061"="CER8G", "Mean_9062"="CER8D",
  "Mean_9071"="CER9G", "Mean_9072"="CER9D", "Mean_9081"="CER10G","Mean_9082"="CER10D",
  "Mean_9100"="VER1_2","Mean_9110"="VER3",  "Mean_9120"="VER4_5","Mean_9130"="VER6",
  "Mean_9140"="VER7",  "Mean_9150"="VER8",  "Mean_9160"="VER9",  "Mean_9170"="VER10"
)

# ── 3. 脑区编号 → 全名 字典 ──────────────────────────────
aal_full <- c(
  "Mean_2001"="Precentral_L",      "Mean_2002"="Precentral_R",
  "Mean_2101"="Frontal_Sup_L",     "Mean_2102"="Frontal_Sup_R",
  "Mean_2111"="Frontal_Sup_Orb_L", "Mean_2112"="Frontal_Sup_Orb_R",
  "Mean_2201"="Frontal_Mid_L",     "Mean_2202"="Frontal_Mid_R",
  "Mean_2211"="Frontal_Mid_Orb_L", "Mean_2212"="Frontal_Mid_Orb_R",
  "Mean_2301"="Frontal_Inf_Oper_L","Mean_2302"="Frontal_Inf_Oper_R",
  "Mean_2311"="Frontal_Inf_Tri_L", "Mean_2312"="Frontal_Inf_Tri_R",
  "Mean_2321"="Frontal_Inf_Orb_L", "Mean_2322"="Frontal_Inf_Orb_R",
  "Mean_2331"="Rolandic_Oper_L",   "Mean_2332"="Rolandic_Oper_R",
  "Mean_2401"="Supp_Motor_Area_L", "Mean_2402"="Supp_Motor_Area_R",
  "Mean_2501"="Olfactory_L",       "Mean_2502"="Olfactory_R",
  "Mean_2601"="Frontal_Sup_Medial_L","Mean_2602"="Frontal_Sup_Medial_R",
  "Mean_2611"="Frontal_Med_Orb_L", "Mean_2612"="Frontal_Med_Orb_R",
  "Mean_2701"="Rectus_L",          "Mean_2702"="Rectus_R",
  "Mean_3001"="Insula_L",          "Mean_3002"="Insula_R",
  "Mean_4001"="Cingulum_Ant_L",    "Mean_4002"="Cingulum_Ant_R",
  "Mean_4011"="Cingulum_Mid_L",    "Mean_4012"="Cingulum_Mid_R",
  "Mean_4021"="Cingulum_Post_L",   "Mean_4022"="Cingulum_Post_R",
  "Mean_4101"="Hippocampus_L",     "Mean_4102"="Hippocampus_R",
  "Mean_4111"="ParaHippocampal_L", "Mean_4112"="ParaHippocampal_R",
  "Mean_4201"="Amygdala_L",        "Mean_4202"="Amygdala_R",
  "Mean_5001"="Calcarine_L",       "Mean_5002"="Calcarine_R",
  "Mean_5011"="Cuneus_L",          "Mean_5012"="Cuneus_R",
  "Mean_5021"="Lingual_L",         "Mean_5022"="Lingual_R",
  "Mean_5101"="Occipital_Sup_L",   "Mean_5102"="Occipital_Sup_R",
  "Mean_5201"="Occipital_Mid_L",   "Mean_5202"="Occipital_Mid_R",
  "Mean_5301"="Occipital_Inf_L",   "Mean_5302"="Occipital_Inf_R",
  "Mean_5401"="Fusiform_L",        "Mean_5402"="Fusiform_R",
  "Mean_6001"="Postcentral_L",     "Mean_6002"="Postcentral_R",
  "Mean_6101"="Parietal_Sup_L",    "Mean_6102"="Parietal_Sup_R",
  "Mean_6201"="Parietal_Inf_L",    "Mean_6202"="Parietal_Inf_R",
  "Mean_6211"="SupraMarginal_L",   "Mean_6212"="SupraMarginal_R",
  "Mean_6221"="Angular_L",         "Mean_6222"="Angular_R",
  "Mean_6301"="Precuneus_L",       "Mean_6302"="Precuneus_R",
  "Mean_6401"="Paracentral_Lobule_L","Mean_6402"="Paracentral_Lobule_R",
  "Mean_7001"="Caudate_L",         "Mean_7002"="Caudate_R",
  "Mean_7011"="Putamen_L",         "Mean_7012"="Putamen_R",
  "Mean_7021"="Pallidum_L",        "Mean_7022"="Pallidum_R",
  "Mean_7101"="Thalamus_L",        "Mean_7102"="Thalamus_R",
  "Mean_8101"="Heschl_L",          "Mean_8102"="Heschl_R",
  "Mean_8111"="Temporal_Sup_L",    "Mean_8112"="Temporal_Sup_R",
  "Mean_8121"="Temporal_Pole_Sup_L","Mean_8122"="Temporal_Pole_Sup_R",
  "Mean_8201"="Temporal_Mid_L",    "Mean_8202"="Temporal_Mid_R",
  "Mean_8211"="Temporal_Pole_Mid_L","Mean_8212"="Temporal_Pole_Mid_R",
  "Mean_8301"="Temporal_Inf_L",    "Mean_8302"="Temporal_Inf_R",
  "Mean_9001"="Cerebelum_Crus1_L", "Mean_9002"="Cerebelum_Crus1_R",
  "Mean_9011"="Cerebelum_Crus2_L", "Mean_9012"="Cerebelum_Crus2_R",
  "Mean_9021"="Cerebelum_3_L",     "Mean_9022"="Cerebelum_3_R",
  "Mean_9031"="Cerebelum_4_5_L",   "Mean_9032"="Cerebelum_4_5_R",
  "Mean_9041"="Cerebelum_6_L",     "Mean_9042"="Cerebelum_6_R",
  "Mean_9051"="Cerebelum_7b_L",    "Mean_9052"="Cerebelum_7b_R",
  "Mean_9061"="Cerebelum_8_L",     "Mean_9062"="Cerebelum_8_R",
  "Mean_9071"="Cerebelum_9_L",     "Mean_9072"="Cerebelum_9_R",
  "Mean_9081"="Cerebelum_10_L",    "Mean_9082"="Cerebelum_10_R",
  "Mean_9100"="Vermis_1_2","Mean_9110"="Vermis_3","Mean_9120"="Vermis_4_5",
  "Mean_9130"="Vermis_6",  "Mean_9140"="Vermis_7","Mean_9150"="Vermis_8",
  "Mean_9160"="Vermis_9",  "Mean_9170"="Vermis_10"
)

# ── 4. 提取上三角非零元素对 ──────────────────────────────
mat   <- as.matrix(df)
n     <- nrow(mat)
rname <- rownames(mat)
cname <- colnames(mat)

result <- data.frame(
  脑区1_缩写 = character(),
  脑区1_全名 = character(),
  脑区2_缩写 = character(),
  脑区2_全名 = character(),
  差异值     = numeric(),
  stringsAsFactors = FALSE
)

for (i in 1:(n - 1)) {
  for (j in (i + 1):n) {
    val <- mat[i, j]
    if (val != 0) {
      result <- rbind(result, data.frame(
        脑区1 = aal_abbr[rname[i]],
        # 脑区1_全名 = aal_full[rname[i]],
        脑区2 = aal_abbr[cname[j]],
        # 脑区2_全名 = aal_full[cname[j]],
        差异值     = round(val, 4),
        stringsAsFactors = FALSE
      ))
    }
  }
}

# ── 5. 输出结果 ───────────────────────────────────────────
cat(sprintf("共发现 %d 对存在差异的脑区连接\n\n", nrow(result)))
print(result, row.names = TRUE)

# ── 6. 保存为 Excel ───────────────────────────────────────
# install.packages("writexl")  # 若未安装请先运行此行
library(writexl)
diff_brain_area_file <- paste0("差异网络脑区连接对_", format(Sys.Date(), "%m%d"), ".xlsx")

write_xlsx(result, diff_brain_area_file)
cat("\n结果已保存至：", diff_brain_area_file, "\n")