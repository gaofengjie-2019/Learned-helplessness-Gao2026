th17 = lh[complete.cases(lh$Th17), ]
th17$group = paste(th17$genetype, th17$Treatment, sep = "_")
table(th17$group)
th17$group = factor(th17$group, levels = c("WT_PBS", "WT_PolyIC", "NOD2_PolyIC"))
plot_scatterbar_sd(data = lh,
                   xcol = genetype,            
                   ycol = LH1,
                   symsize = 3, fontsize = 13,TextXAngle = 45, # symsize: 散点的大小; fontsize: 字体大小
                   bwid = 0.6, ewid = 0.4,# bwid: 条形的宽度; # ewid: 误差线的宽度
                   b_alpha = 0.5, s_alpha = 0.8,# b_alpha: 条形的透明度 # s_alpha: 散点的透明度
                   jitter = 0.2, # jitter: 数据点的抖动量
                   ColPal = "okabe_ito") + # ColPal: 颜色调色板
  scale_fill_manual(values = c('#a6daef', '#f7c2cd', "#e5cce5"))+
  #facet_wrap("sex") + #根据"Gene"列分面
  geom_signif(mapping = aes(x = genetype, y = LH1),  # 显著性线的映射
              comparisons = list(c("WT", "NOD2")),  # 两两比较
              map_signif_level = TRUE,  # 映射显著性水平
              tip_length = c(0, 0, 0),  # 显著性线的长度
              y_position = c(23),  # 显著性线的纵坐标位置
              size = 0.5,  # 显著性线的粗细
              textsize = 4,  # 显著性标记的大小
              test = "t.test")+ylab("Escape failure")
ggplot(th17, aes(x = group, y = shock1Time))+
  geom_boxplot(aes(fill = group), outliers = F)+
  scale_fill_manual(values = c('#a6daef', '#f7c2cd', "#e5cce5"))+
  theme_classic()+
  theme(legend.position = "bottom", legend.direction = "horizontal")
fit = aov(shock1Time ~ group, data = th17)
summary(fit)
tukey_result = TukeyHSD(fit)
tukey_result
