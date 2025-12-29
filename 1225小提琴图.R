# ==============================================================================
# 单一化合物相对吸附空间分布预测 (稳健归一化版)
# 功能：
# 1. [核心修改] 归一化前将 <1% 和 >99% 的极端值拉平 (Winsorization)
# 2. 提升地图对比度，避免极端值导致整体颜色偏淡
# ==============================================================================
# 2. 加载它 (这步是必须的)
library(ggspatial)
library(sf)      # 配合 ggspatial 使用
library(ggplot2) # 基础绘图包
# 1. 环境清理与包加载
rm(list = ls()[!ls() %in% c("final_m_et", "china_vect", "global_id_raster")]) 
gc()

packages <- c("terra", "sf", "ranger", "ggplot2", "viridis", "dplyr", "geodata", "scales")
for(p in packages){
  if(!require(p, character.only = T)) install.packages(p)
  library(p, character.only = T)
}

# 2. 检查模型
if(!exists("final_m_et")) {
  stop("❌ 错误：环境中找不到 'final_m_et' 模型。请先运行模型训练代码。")
} else {
  final_model <- final_m_et
  cat("✅ 已锁定模型: final_m_et (Standard Random Forest)\n")
}

# ==============================================================================
# 步骤 1: 准备数据并清洗
# ==============================================================================
cat("\n🌍 步骤 1: 准备数据并清洗...\n")

# (A) 边界
china_shp_path <- "C:/Users/电击小子/Desktop/china.shp" 
if(!exists("china_vect")) {
  if (file.exists(china_shp_path)) {
    china_vect <- vect(china_shp_path)
  } else {
    china_vect <- gadm(country = "CHN", level = 1, path = tempdir())
  }
}

# (B) 栅格
raster_path <- "C:/Users/电击小子/Desktop/raster/HWSD2.bil"
if(exists("global_id_raster")){
  # pass
} else if(file.exists(raster_path)) {
  global_id_raster <- rast(raster_path)
} else {
  # 模拟数据
  global_id_raster <- rast(ext=ext(china_vect), res=0.1) 
  values(global_id_raster) <- sample(1:10000, ncell(global_id_raster), replace=TRUE)
  names(global_id_raster) <- "MU_GLOBAL"
}

# (C) 属性表
csv_path <- "C:/Users/电击小子/Desktop/Default Dataset.csv"
soil_data_raw <- read.csv(csv_path)

soil_cols <- c("MU_GLOBAL", "OC", "pH", "Clay", "CEC")
soil_attributes <- soil_data_raw[, c(1, 2:5)]
colnames(soil_attributes) <- soil_cols

cat("🧹 正在清洗属性表...\n")
soil_attributes <- soil_attributes %>%
  filter(complete.cases(.)) %>%  
  group_by(MU_GLOBAL) %>%
  summarise(across(everything(), mean, na.rm = TRUE)) %>%
  ungroup()

# ==============================================================================
# 步骤 2: 空间裁剪与关联
# ==============================================================================
cat("\n✂️ 步骤 2: 裁剪地图并关联属性...\n")

china_proj <- project(china_vect, crs(global_id_raster))
china_rast <- crop(global_id_raster, china_proj)
china_rast <- mask(china_rast, china_proj)

china_pixels <- as.data.frame(china_rast, xy = TRUE, na.rm = TRUE)
colnames(china_pixels)[3] <- "MU_GLOBAL"

pred_data <- left_join(china_pixels, soil_attributes, by = "MU_GLOBAL")
pred_data <- na.omit(pred_data)

cat(sprintf("✅ 最终有效像素点: %d\n", nrow(pred_data)))

# ==============================================================================
# 步骤 3: 构造预测输入
# ==============================================================================
cat("\n🔮 步骤 3: 构造特征...\n")

model_features <- c("OC", "pH", "Clay", "CEC", "logKow", "lnCe", "Temperature", "Ratio")
pred_input <- pred_data

# 补全实验条
pred_input$logKow <- 3.36
pred_input$lnCe <- 4.605170186
pred_input$Temperature <- 298
pred_input$Ratio <- 0.01

pred_features <- pred_input[, model_features]

# ==============================================================================
# 步骤 4: 分块预测
# ==============================================================================
cat("\n🚀 步骤 4: 启动分块预测...\n")

batch_size <- 50000 
n_rows <- nrow(pred_features)
n_batches <- ceiling(n_rows / batch_size)

res_preds <- numeric(n_rows)

pb <- txtProgressBar(min = 0, max = n_batches, style = 3)

for(i in 1:n_batches) {
  idx_start <- (i - 1) * batch_size + 1
  idx_end <- min(i * batch_size, n_rows)
  idx <- idx_start:idx_end
  
  batch_data <- pred_features[idx, ]
  pred_obj <- predict(final_model, data = batch_data)
  res_preds[idx] <- pred_obj$predictions
  
  setTxtProgressBar(pb, i)
  gc() 
}
close(pb)


# ==============================================================================
# (前 4 步代码保持不变，请确保 res_preds 已经计算完毕)
# 如果前面的代码已经运行过，直接从这里开始运行
# ==============================================================================

# ==============================================================================
# 步骤 5: 反变换与统计分析 (不截断，求真实值)
# ==============================================================================
cat("\n📊 步骤 5: 正在进行反变换 (Inverse Log) 和统计...\n")

# 1. 反变换：从 ln(Y) 还原为 Y
# 假设模型预测的是 ln(Kd) 或 ln(Qe)
res_real_values <- exp(res_preds)

# 2. 打印详细统计数据 (直接在控制台查看数值)
summary_stats <- summary(res_real_values)
cat("------------------------------------------------------\n")
cat("🇨🇳 中国区域预测真实值统计 (Real Values Statistics):\n")
cat(sprintf("   最小值 (Min):    %.4f\n", min(res_real_values)))
cat(sprintf("   中位数 (Median): %.4f\n", median(res_real_values)))
cat(sprintf("   平均值 (Mean):   %.4f\n", mean(res_real_values)))
cat(sprintf("   最大值 (Max):    %.4f\n", max(res_real_values)))
cat("------------------------------------------------------\n")

# 3. 准备绘图数据
violin_df <- data.frame(
  Region = "China",
  Value = res_real_values
)


# ==============================================================================
# 步骤 6: 绘制纯净版小提琴图 (强制 Y 轴 0-300)
# ==============================================================================
cat("\n🎻 步骤 6: 正在生成分布小提琴图 (Y轴锁定 0-300)...\n")

p_violin <- ggplot(violin_df, aes(x = Region, y = Value)) +
  # 1. 绘制小提琴 (展示密度分布)
  # trim = FALSE: 保留平滑的尾部
  geom_violin(trim = FALSE, fill = "#4E84C4", color = "#2C5D94", alpha = 0.8) +
  
  # 2. 标题与标签
  labs(
    title = "Distribution of Predicted Adsorption Capacity in China",
    subtitle = "Phenanthrene (Zoomed in 0-300)", # 改个副标题提示一下
    y = "Adsorption Capacity (Original Unit)", 
    x = NULL
  ) +
  
  # 3. 主题设置
  theme_bw() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5, color = "grey30"),
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 11),
    axis.title.y = element_text(size = 12),
    panel.grid.major.x = element_blank()
  ) + 
  
  # 4. [关键修改] 强制锁定坐标轴范围 (相当于放大镜)
  # 这样不会删除大于300的数据，只是不显示它们，保证小提琴形状正确
  coord_cartesian(ylim = c(0, 300))

# 打印并保存
print(p_violin)

filename_violin <- "China_Distribution_Violin_Phenanthrene_0_300.png"
ggsave(filename_violin, p_violin, width = 6, height = 8, dpi = 300)

cat(sprintf("✅ 范围锁定版小提琴图已保存: %s\n", filename_violin))

# ==============================================================================
# 步骤 7: 绘制自然对数 (Natural Logarithm, ln) 小提琴图
# ==============================================================================
cat("\n🎻 步骤 7: 正在生成自然对数 (ln) 分布小提琴图...\n")

# 1. 准备数据
# res_preds 本身就是模型预测出的 ln 值，直接用它
log_violin_df <- data.frame(
  Region = "China",
  Value = res_preds 
)

# 2. 绘制 ln 小提琴图
p_violin_log <- ggplot(log_violin_df, aes(x = Region, y = Value)) +
  # 绘制小提琴
  geom_violin(trim = FALSE, fill = "#4E84C4", color = "#2C5D94", alpha = 0.8) +
  
  # 标题与标签
  labs(
    title = "Distribution of Predicted Adsorption Capacity in China",
    subtitle = "Phenanthrene (Natural Log Scale)", # 副标题说明是 ln 尺度
    y = "ln(Adsorption Capacity)",                 # Y轴标签明确写出 ln
    x = NULL
  ) +
  
  # 主题设置 (保持一致)
  theme_bw() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5, color = "grey30"),
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 11),
    axis.title.y = element_text(size = 12),
    panel.grid.major.x = element_blank()
  )

# 3. 打印并保存
print(p_violin_log)

filename_violin_log <- "China_Distribution_Violin_Phenanthrene_Ln.png"
ggsave(filename_violin_log, p_violin_log, width = 6, height = 8, dpi = 300)

cat(sprintf("✅ 自然对数版 (ln) 小提琴图已保存: %s\n", filename_violin_log))