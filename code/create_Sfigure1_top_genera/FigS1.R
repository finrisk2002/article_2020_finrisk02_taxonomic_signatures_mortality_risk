source("code/boxplot.R")   # Fig 1 boxplot
figS1 <- figure.boxplot
# pdf("FigS1.pdf", width=15,height=25); print(figS1); dev.off()
jpeg("output/figures/FigS1.jpeg", width=1500,height=1400); print(figS1); dev.off()
