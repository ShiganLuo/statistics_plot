library(ggplot2)
BIM = read.csv("/home/lsg/GWAS/Betta_splendens/pi/BIM_20K10S_chr5.windowed.pi", header = TRUE, sep = "\t")
BMA = read.csv("/home/lsg/GWAS/Betta_splendens/pi/BMA_20K10S_chr5.windowed.pi", header = TRUE, sep = "\t")
BSM = read.csv("/home/lsg/GWAS/Betta_splendens/pi/BSM_20K10S_chr5.windowed.pi", header = TRUE, sep = "\t")
BSP = read.csv('/home/lsg/GWAS/Betta_splendens/pi/BSP_20K10S_chr5.windowed.pi', header = TRUE, sep = '\t')
BSS = read.csv("/home/lsg/GWAS/Betta_splendens/pi/BSS_20K10S_chr5.windowed.pi", header = TRUE, sep = "\t")
BIM$Species =  "Imbellis"
BMA$Species = "Mahachaiensis"
BSM$Species = "Smaragdina"
BSP$Species = "Splendens"
BSS$Species = "Siamorientalis"
jpeg(width = 300, height = 150, units = "mm", res = 300, file = "five.jpeg")
data = rbind(BIM, BMA, BSM, BSP, BSS)
ggplot(data, aes(x = BIN_START, y = PI, color = Species))+
    geom_smooth(method = "gam", se = FALSE, size = 0.8)+
    theme_minimal()+
    theme(
        panel.background = element_rect(fill = "white", color = "black"), # 设置绘图区域背景为白色，边框为黑色
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "black")  # 设置坐标轴线为黑色
    )+
    scale_color_manual(values = c("Imbellis" = "darkorange2" , "Mahachaiensis" = "salmon", "Smaragdina" = "steelblue2", "Splendens" = "#BC80BD", "Siamorientalis" = "lightseagreen"))+
    labs(x = "sequence", y = "Pi", color = "Species")
dev.off()
