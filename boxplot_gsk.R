library(ggplot2)
library(ggpubr)
library(grafify)
library(ggsignif)
library('xlsx')
lh = read.csv("lh1215.csv")
lh = lh[complete.cases(lh$include1), ]
lh$group = factor(lh$group, levels = c("WT_CON", "NOD2_CON",  "WT_GSK", "NOD2_GSK"))
lh$LH10 = ifelse(lh$LH > 15, "LH", "NLH")
ftable = table( lh$LH10,lh$group)
ftable
fisher.test(ftable)
chisq.test(ftable)
mosaicplot(t(ftable), color = c('#9C81E5','white'))

my_comparison = list(c("NOD2_CON", "WT_CON"),c("NOD2_GSK", "WT_GSK"))

p1 = plot_scatterbar_sd(data = lh,
                        xcol = group,            
                        ycol = LH,
                        symsize = 3, fontsize = 7, # symsize: 散点的大小; fontsize: 字体大小
                        #bwid = 0.6, ewid = 0.4,# bwid: 条形的宽度; # ewid: 误差线的宽度
                        #b_alpha = 1, s_alpha = 0.8,# b_alpha: 条形的透明度 # s_alpha: 散点的透明度
                        #jitter = 0.2, # jitter: 数据点的抖动量
                        ColPal = "okabe_ito") + # ColPal: 颜色调色板
  scale_fill_manual(values = c('white', '#018f52',"white", "#018f52"))+
  #facet_wrap("sex") + #根据"Gene"列分面
  geom_signif(mapping = aes(x = group, y = LH),  # 显著性线的映射
              #comparisons = list(c("WT","NOD2")),  # 两两比较
              comparisons = my_comparison,
              #map_signif_level = TRUE,  # 映射显著性水平
              #annotations = NA,  # 设置为NA，后面手动指定
              map_signif_level = T,  # 关闭自动映射
              #tip_length = c(0, 0, 0),  # 显著性线的长度
              y_position = c(max(lh$LH), max(lh$LH)),  # 显著性线的纵坐标位置
              size = 0.5,  # 显著性线的粗细
              textsize = 3,  # 显著性标记的大小
              test = "t.test"
  )+theme(axis.title.x = element_blank(), legend.position = "none")
p1
ggsave("14Th17抑制/LH_count.pdf", p1, units = "mm", width = 50,height = 40)
lh$genetype = factor(lh$genetype, levels = c("WT", "NOD2"))
library(tidyplots)
p = 
  lh %>%
  tidyplot(x=Treatment, y=e, fill=genetype) %>%
  add_mean_bar() %>%
  add_sem_errorbar() %>%
  add_data_points_jitter(color = "black") %>%
  add_test_asterisks(method = "t_test", hide_info = T)
p
ggsave("14Th17抑制/LH_count.pdf", p, units = "mm", width = 50,height = 40)

lh_virus = read.csv("Th17_i.csv", row.names = 1)
#lh_virus$group = paste(lh_virus$genetype, lh_virus$treatment, sep = "_")
lh_virus = lh_virus[complete.cases(lh_virus$include), ]
#lh_virus$LH10 = ifelse(lh_virus$LH > 15, "LH", "NLH")
sub_lh = lh_virus[lh_virus$Treatment %in% "GSK", ]
sub_lh$genetype = factor(sub_lh$genetype, levels = c("WT", "NOD2"))
p = 
  sub_lh %>%
  tidyplot(x=genetype, y=Th17) %>%
  add_mean_bar() %>%
  add_sem_errorbar() %>%
  add_data_points_jitter(color = "black") %>%
  add_test_asterisks(method = "wilcox_test", hide_info = T, hide.ns = F)
p

ggsave("14Th17抑制/Th17_con.pdf", p, units = "mm", width = 80,height = 40)

#lh_virus$LH10 = ifelse(lh_virus$LH > 15, "LH", "NLH")
lh_virus$group = factor(lh_virus$group, levels = c("WT_CON", "WT_GSK", "NOD2_CON", "NOD2_GSK"))
#"SIL.17A"   "BIL.17A"   "SIL.6"    
#"BIL.6"     "SIL.1b"    "BIL.1b"    "STNF.a"    "BTNF.a"    "LH"        "Shocktime" "Escape"
p1 = plot_scatterbar_sd(data = lh_virus,
                        xcol = group,            
                        ycol = Th17a,
                        symsize = 3, fontsize = 7, # symsize: 散点的大小; fontsize: 字体大小
                        #bwid = 0.6, ewid = 0.4,# bwid: 条形的宽度; # ewid: 误差线的宽度
                        #b_alpha = 1, s_alpha = 0.8,# b_alpha: 条形的透明度 # s_alpha: 散点的透明度
                        #jitter = 0.2, # jitter: 数据点的抖动量
                        ColPal = "okabe_ito") + # ColPal: 颜色调色板
  scale_fill_manual(values = c('white', '#C586DA',"white", "#C586DA"))+
  #facet_wrap("sex") + #根据"Gene"列分面
  geom_signif(mapping = aes(x = group, y = Th17a),  # 显著性线的映射
              #comparisons = list(c("WT","NOD2")),  # 两两比较
              comparisons = my_comparison,
              #map_signif_level = TRUE,  # 映射显著性水平
              #annotations = NA,  # 设置为NA，后面手动指定
              map_signif_level = T,  # 关闭自动映射
              #tip_length = c(0, 0, 0),  # 显著性线的长度
              y_position = c(max(lh_virus$Th17a), max(lh_virus$Th17a)),  # 显著性线的纵坐标位置
              size = 0.5,  # 显著性线的粗细
              textsize = 3,  # 显著性标记的大小
              test = "t.test"
              )+theme(axis.title.x = element_blank(), legend.position = "none")
p1
ggsave("14Th17抑制/Th17.pdf", p1, units = "mm", width = 50,height = 40)
#单因素和双因素方差分析
lh_virus = read.csv("Th17_i.csv", row.names = 1)
anova_result <- aov(BTNF.a ~ genetype+Treatment, data = lh_virus)
anova_result <- aov(STNF.a ~ genetype*Treatment, data = lh_virus)
summary(anova_result)
TukeyHSD(anova_result)
anova_result <- aov(BTNF.a ~ group, data = lh_virus)
summary(anova_result)
TukeyHSD(anova_result)
colnames(lh_virus)
#"SIL.17A"   "BIL.17A"  
#[9] "SIL.6"     "BIL.6"     "SIL.1b"    "BIL.1b"    "STNF.a"    "BTNF.a"