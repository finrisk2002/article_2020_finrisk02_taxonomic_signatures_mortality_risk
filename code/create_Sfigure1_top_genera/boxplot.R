library(stringr)
library(tidyverse)
library(microbiome)
library(magrittr)
library(reshape2)

pseq <- readRDS(genus_level_phyloseq_path)

ph0 <- microbiome::transform(pseq, "compositional")
pseq <- core(ph0, detection = 0.1/100, prevalence = 50/100)
dfm <- melt(abundances(pseq))
dfm$Var1 <- str_replace(dfm$Var1, " \\(Bacteria\\)", "")
dfm$Var1 <- str_replace(dfm$Var1, "BacteriaPlasmid", "Plasmid")
o <- dfm %>% group_by(Var1) %>%
  summarise(median = median(value),
            mean = mean(value)) %>%
  arrange(median) %>%
  mutate(Var1 = factor(Var1, unique(Var1)))
#o0 <- o; o <- o0 %>% filter(median > 0.1/100)
top <- rev(as.character(levels(o$Var1))) #[1:50]
dfm <- subset(dfm, Var1 %in% top)
dfm$Var1 <- factor(dfm$Var1, levels=rev(top))
brs <- c(10^(-rev(seq(0:3))), 0.5)
# Truncate values below the threshold
th <- 0.001/100
dfm$value[dfm$value < th] <- th
theme_set(theme_classic(30))
basesize <- 40
p <- ggplot(dfm, aes(x=Var1, y=value)) +
  # geom_boxplot(fill = "gray") +
  geom_jitter(alpha = 0.15, width = 0.35) +       
  scale_y_continuous(# labels=scales::percent,
    labels = paste0(100 * brs, "%"),        
    trans  = "log10",
    breaks = brs
    #limits = c(1e-5, 1)
  ) +
  #scale_y_log10(labels=scales::percent, breaks = brs) +  
  coord_flip() +
  labs(x = "", y = "Relative abundance (%)") +
  theme(
    axis.text.x = element_text(size = basesize),
    axis.text.y = element_text(size = basesize),
    axis.title.x = element_text(size = basesize),
    axis.title.y = element_text(size = basesize)
  )
# print(p)
figure.boxplot <- p

#jpeg("fig1boxplot.jpeg", width=600, height=1000, quality=100)
#tiff("fig1boxplot.tif", width=700, height=1000, compression="none")
#print(figure.boxplot)
#dev.off()

# print(paste("The", length(top), "frequent genera cover on average", round(mean(100 * colSums(abundances(ph0)[taxa(pseq),])),1), "% of the ecosystem."))

