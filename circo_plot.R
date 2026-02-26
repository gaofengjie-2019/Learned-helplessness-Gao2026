library(tidygraph)
library(ggraph)
library(igraph)
library(dplyr)
nk1 = nk[nk$source %in% "Astrocyte", ]
nk2 = nk1[nk1$target %in% "N_Slc17a7_AMY", ]
wt1 = wt[wt$source %in% "Astrocyte", ]
wt2 = wt1[wt1$target %in% "N_Slc17a7_AMY", ]
combined_data <- merge(nk2, wt2, by = "interaction_name", 
                       all = TRUE, 
                       suffixes = c("_nk", "_wt"))
combined_data[is.na(combined_data)] <- 0
combined_data$dif = combined_data$prob_nk - combined_data$prob_wt
top20 <- combined_data[order(-combined_data$dif), ][1:20, ]
plotData = top20[,c(2:5)]
colnames(plotData) = c("source", "target", "ligand", "receptor")
v1 <- data.frame(name = "root", type = NA, celltype = NA, label = NA)
v2 <- data.frame( name =c(unique(plotData$source),
                          unique(plotData$target)),
                  type = NA, celltype =c(unique(plotData$source),
                                         unique(plotData$target)),label = NA)
v3 <-rbind(data.frame(name =paste0(unique(plotData$source),">@<ligand"), 
                      type = NA, 
                      celltype =unique(plotData$source), 
                      label = NA), data.frame(name =paste0(unique(plotData$target),">@<receptor"), 
                                              type = NA, celltype =unique(plotData$target), label = NA))
v4_ligand <- plotData %>%
  select(source, ligand) %>%
  distinct() %>%
  mutate(name =paste0(source,">@<", ligand), 
         type ="ligand", celltype = source,
         label = ligand)
v4_receptor <- plotData %>%
  select(target, receptor) %>%
  distinct() %>%
  mutate(name =
           paste0(target,">@<", receptor), type ="receptor", celltype = target, label = receptor)
vertices <- dplyr::bind_rows(v1, v2, v3, v4_ligand, v4_receptor) %>%
  distinct(name, .keep_all = TRUE)
sep <-">@<"
e1 <- data.frame(from = "root", to = c(unique(plotData$source), unique(plotData$target)))
e2 <- rbind( data.frame(from = unique(plotData$source), to = paste0(unique(plotData$source), sep, "ligand")), 
             data.frame(from = unique(plotData$target), to = paste0(unique(plotData$target), sep, "receptor")))
e3_ligand <- plotData %>%
  select(source, ligand) %>%
  distinct() %>%
  mutate(from =paste0(source, sep,"ligand"), to =paste0(source, sep, ligand)) %>%
  select(from, to)
e3_receptor <- plotData %>%
  select(target, receptor) %>%
  distinct() %>%
  mutate(from = paste0(target, sep, "receptor"), to = paste0(target, sep, receptor)) %>%
  select(from, to)
edges <- dplyr::bind_rows(e1, e2, e3_ligand, e3_receptor) %>% distinct()
mygraph <-graph_from_data_frame(edges, vertices = vertices)
mygraph_tbl <-as_tbl_graph(mygraph)

layout <- create_layout(mygraph_tbl, layout = 'dendrogram', circular = TRUE)
leaf_idx <- which(layout$leaf == TRUE)
n_leaves <- length(leaf_idx)# 重新计算角度，使其均匀分布在 0 到 2pi 之间
ideal_angles <- seq(0, 2*pi, length.out=n_leaves+1)[1:n_leaves] - pi/2
r_new <- sqrt(layout$x[leaf_idx][1]^2 + layout$y[leaf_idx][1]^2) * 0.7 # 缩小半径，让标签不溢出
# 更新坐标
layout$x[leaf_idx] <- r_new * cos(ideal_angles)
layout$y[leaf_idx] <- r_new * sin(ideal_angles)
# 计算文字角度 (防止文字倒立)
node_degrees <- ideal_angles * 180 / pi
layout$node_angle[leaf_idx] <- ifelse(node_degrees < -90 | node_degrees > 90, node_degrees + 180, node_degrees)
layout$hjust[leaf_idx] <- ifelse(node_degrees < -90 | node_degrees > 90, 1, 0)# --- 准备连线索引 ---
from_idx <- match(paste0(plotData$source, sep, plotData$ligand), layout$name)
to_idx <- match(paste0(plotData$target, sep, plotData$receptor), layout$name)
# 【Color Magic】根据 Target 决定线条颜色
target_colors <- layout$celltype[to_idx]
color_use <- c("N_Slc17a7_AMY" = "#FF6B6B", "Astrocyte" = "#9384B4")
pl <- ggraph(layout) + # 1. 绘制贝塞尔曲线 (Bundle edges)
  geom_conn_bundle(data = get_con(from = from_idx, to = to_idx, couple_color = target_colors),
                   aes(colour = couple_color),
                   tension = 0.2,   # 曲线的弯曲程度
                   alpha = 0.8,  # 透明度 
                   linewidth = 0.3) +  #控制线条粗细 # 2. 设置连线颜色 (使用自定义色盘)
  scale_edge_colour_manual(values = color_use) +# 3. 绘制节点 (实心圆代表 Ligand，空心圆代表 Receptor)
  geom_node_point(aes(filter = leaf, x = x*1.05, y = y*1.05, color = celltype, shape = type), size = 3) +# 4. 添加基因标签
  geom_node_text(aes(x = x*1.15, y = y*1.15, filter = leaf, 
                     label = label, angle = node_angle, hjust = hjust, color = celltype), 
                 size = 5, fontface = "bold") + 
  # 5. 美化主题
  theme_void() +
  coord_fixed() +
  scale_shape_manual(values = c(ligand = 19, receptor = 1)) +
  scale_colour_manual(values = color_use) +
  expand_limits(x = c(-1.4, 1.4), y = c(-1.4, 1.4))
pl

