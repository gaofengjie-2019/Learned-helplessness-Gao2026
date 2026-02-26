nk = read.csv("nk_lr.csv")
wt = read.csv("wt_lr.csv")
table(nk$source, nk$target)
table(wt$source, wt$target)
nk1 = nk[nk$source %in% "N_Slc17a7_AMY", ]
wt1 = wt[wt$source %in% "N_Slc17a7_AMY", ]
table(nk1$target)
table(wt1$target)
nk1 = nk[nk$target %in% "N_Slc17a7_AMY", ]
wt1 = wt[wt$target %in% "N_Slc17a7_AMY", ]
table(nk1$source)
table(wt1$source)
nk1 = nk[nk$source %in% "N_Gad1_AMY", ]
nk2 = nk1[nk1$target %in% "N_Slc17a7_AMY", ]
wt1 = wt[wt$source %in% "N_Gad1_AMY", ]
wt2 = wt1[wt1$target %in% "N_Slc17a7_AMY", ]
combined_data <- merge(nk2, wt2, by = "interaction_name", 
                       all = TRUE, 
                       suffixes = c("_nk", "_wt"))


#combined_data = combined_data[,c(1,6,16)]
combined_data$dif = combined_data$prob_nk - combined_data$prob_wt
combined_data$level = ifelse(combined_data$dif>0, "increase", "decrease")
combined_data$level[is.na(combined_data$prob_nk)] <- "decrease"
combined_data$level[is.na(combined_data$prob_wt)] <- "increase"
table(combined_data$level)
combined_data_in = combined_data[combined_data$level %in% "increase", ]
combined_data_in = combined_data_in[,c(1:3)]

# 加载必要的包
library(ggplot2)
library(dplyr)
library(tidyr)
# 转换数据为长格式（tidy data）
data_long <- combined_data_in %>%
  pivot_longer(
    cols = c(prob_nk, prob_wt),
    names_to = "group",
    values_to = "interaction_strength"
  )
#data_long$dif_stren = scale(data_long$dif_stren)
# 查看整理后的数据
max(data_long$interaction_strength)
# 绘制气泡图

data_long$group = factor(data_long$group, levels = c("prob_nk", "prob_wt"))

p <- ggplot(data_long, aes(x = group, y = interaction_name)) +
  # 添加气泡点，大小和颜色都基于dif_stren
  geom_point(aes(color = interaction_strength),size = 5) +
  
  # 自定义颜色：大于0为红色，小于0为蓝色，NA为灰色
  scale_color_gradient(
    low = "#FEF0EF",      # 浅色（接近白色）
    high = "#BC0022",     # 深红色
    na.value = "grey70",  # NA值为灰色
    name = "dif_stren Value",
    limits = c(0, 0.26),  # 设置颜色范围上限为0.18
    breaks = seq(0, 0.3, by = 0.1)  # 设置图例刻度
  ) +
  # 坐标轴和图例调整
  labs(
    title = "Differential ligand-receptor interactions between NK and WT",
    x = "",
    y = ""
  ) +
  
  # 主题设置
  theme_minimal() +
  theme(
    # 美化标题
    plot.title = element_text(hjust = 0.5, face = "bold", size = 7),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40", size = 7),
    
    # 坐标轴文本
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
    axis.text.y = element_text(size = 7),
    
    # 坐标轴标题
    axis.title.x = element_text(margin = margin(t = 10), size = 7),
    axis.title.y = element_text(margin = margin(r = 10), size = 7),
    
    # 网格线
    panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    
    # 图例
    legend.position = "right",
    legend.box = "vertical",
    legend.spacing.y = unit(0.5, "cm"),
    
    # 整体边距
    plot.margin = margin(20, 20, 20, 20)
  ) +
  
  # 使用自定义顺序排序y轴
  
  coord_flip()
print(p)
#xinxiliu analysis figure 5g.heatmap
nk3 = nk[nk$ligand %in% c("Sema7a", "Sema4d", "Fn1", "Gas6", "Pecam1","Flrt2","Lrrc4c","Sema5a","Hspg2"), ]
wt3 = wt[wt$ligand %in% c("Sema7a", "Sema4d", "Fn1", "Gas6", "Pecam1","Flrt2","Lrrc4c","Sema5a","Hspg2"), ]
nk3 = nk3[,c(13,12,7,5)]
wt3$s_t = paste(wt3$source, wt3$target, sep = "_")
wt3 = wt3[,c(12,13,7,5)]
merged_data <- full_join(wt3, nk3, by = "lr", suffix = c("_wt3", "_nk3"))
write.csv(merged_data, "temp.csv")
merged_data = read.csv("temp.csv")
#merged_data$dif = merged_data$prob_nk3- merged_data$prob_wt3
wt4 = merged_data[, c(6,7,9)]
data_wt <- wt4 %>%
  pivot_wider(
    names_from = interaction_name_nk3,  # 从该列取值作为新列名
    values_from = dif,              # 从该列取值填充新列
    values_fill = 0                      # 将空值设为0
  )
rowname = data_wt$s_t_nk3
data_wt = data_wt[, -1]
rownames(data_wt) = rowname
data_wt = as.matrix(data_wt)
#data_wt = data_wt[,-c(3,4,7,8)]
max(data_wt)
min(data_wt)
library(ComplexHeatmap) # 核心热图库
library(circlize) # 颜色和图形辅助
library(tidyverse) # 数据处理+ggplot2
library(grid)# 自定义图形（圆角依赖）
library(gground) 
col_fun <- colorRamp2(c(-0.06, 0,0.06), c("#2872d1","grey","#ff0d0d"))
#data_wt = data.frame(row.names = nk3$s_t, SEMA7A_PLXNC1 = nk3$prob)
p_basic <- Heatmap(
  data_wt, # 输入标准化后的数据
  name ="Differential strength", # 图例名称
  col = col_fun, # 颜色映射函数
  rect_gp = gpar( # 单元格边框设置
    col =NA, # 边框颜色（白色更清晰）
    fill = NA# 边框粗细
  ),
  cell_fun = function(j,i,x,y,w,h,fill){
    v = data_wt[i,j]
    grid.roundrect(
      x,y,
      width = w*0.92,
      height = h*0.92,
      r = unit(0.35, "snpc"),
      gp = gpar(fill = col_fun(v), col = NA)
    )
  },
  use_raster = F,
  width = ncol(data_wt) * unit(4,"mm"), # 热图宽度（按列数调整）
  height = nrow(data_wt) * unit(3,"mm"), # 热图高度（按行数调整）
  row_names_gp = gpar(fontsize =7), # 行名字体大小
  column_names_gp = gpar(fontsize =7),# 列名字体大小
  column_names_rot =45, # 列名旋转45度（避免重叠）
  cluster_rows =F, # 行聚类（按表达模式分组）
  cluster_columns =T, # 列聚类
  heatmap_legend_param = list( # 图例美化
    title ="Differential strength",
    title_gp = gpar(fontsize =7),
    labels_gp = gpar(fontsize =7)
  )
)

# 绘制热图（在RStudio的Plots窗口显示）
draw(p_basic)
