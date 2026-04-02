library(tidyverse)
library(tidymodels)
library(MASS)
library(car)
library(visdat)
library(glmnet)
library(ggpubr)
library(rcompanion)
library(corrplot)
library(varrank)
library(cowplot)

# Import data

trial2 <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/trial2.csv",
                   header = T)

fgroups <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/fgroups.csv",
                    header = T)

# Concordance 

all(trial2$Plot == fgroups$Plot) # Same order  

# Consolidating and removing some unnecessary variables

trial2_clean1a <- cbind(trial2, fgroups)

trial2_clean1 <- trial2_clean1a %>%
  dplyr::select( 
    -c(Plot,
       Lat,
       Lon,
#       State,
#       Region,
       gen_cov)) %>%
  dplyr::select(-contains(c("30cm", "60cm", "100cm", "200cm"))) # Removing deeper soil layers

# Visualize variables by type

vis_dat(trial2_clean1)

# Change some var type

trial2_clean2 <-
  trial2_clean1 %>%
  dplyr::mutate_if(is.integer, as.numeric)

vis_dat(trial2_clean2)

trial2.sub <- trial2_clean2 %>%
  mutate(OP = npf_cov + nps_cov + ipg_cov + ipf_cov + ips_cov) %>%
  mutate(OA = naf_cov + nag_cov + iaf_cov) 

# Quick normality check

par(mfrow = c(3, 3))

plotNormalHistogram(trial2.sub$Shannon, main = "Shannon") # Shannon index is kinda ok

plotNormalHistogram(trial2.sub$rich, main = "Richness") # Richness is right skewed

plotNormalHistogram(trial2.sub$iag_cov, main = "IAG") # IAG is right skewed

plotNormalHistogram(trial2.sub$npg_cov, main = "NPG") # NPG is right skewed

plotNormalHistogram(trial2.sub$OP, main = "Other perennials") # Other perennials is right skewed

plotNormalHistogram(trial2.sub$OA, main = "Other annuals") # Native is right skewed

# Correlation will be measured with non parametric methods 

# Quick correlation plot

subset <- trial2.sub %>%
  dplyr::select(c("iag_cov", "Shannon", "rich", "npg_cov",
                  "OP", "OA"))

par(mfrow = c(1, 1))

corrplot(cor(subset, method = "s"), method = "number")

#Regional subsets

trial2.sub_cd <- subset(trial2.sub, Region %in% c("Cold Deserts"))
trial2.sub_wc <- subset(trial2.sub, Region %in% c("Western Cordillera"))
trial2.sub_pr <- subset(trial2.sub, Region %in% c("West and South Central Semiarid Prairies"))

# Plot number by State and Ecoregion

trial2.sub %>% 
  group_by(State) %>%
  summarise(n = n())

trial2.sub %>% 
  group_by(Region) %>%
  summarise(n = n())

# Cold Deserts

# Shannon

shan_cd <- ggscatter(trial2.sub_cd, x = "iag_cov", y = "Shannon", add = "reg.line",
                      shape = 16,
                      color = "grey19",
                      size = 1,
                      add.params = list(color = "red",
                                        fill = "black",
                                        linetype = "dashed",
                                        size = 1),
                      conf.int = F, conf.int.level = 0.95, legend = "bottom",
                      xlab = "IAG % cover",  
                      ylab = "H'",
                      title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 4)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 3.4, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color = "red") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

shan_cd

# NPG

npg_cd <- ggscatter(trial2.sub_cd, x = "iag_cov", y = "npg_cov", add = "reg.line",
                      shape = 16,
                      color = "grey19",
                      size = 1,
                      add.params = list(color = "red",
                                        fill = "black",
                                        linetype = "dashed",
                                        size = 1),
                      conf.int = F, conf.int.level = 0.95, legend = "bottom",
                      xlab = "IAG % cover",  
                      ylab = "NPG % cover",
                      title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 100)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 90, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color = "red") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14) +
  geom_vline(xintercept = 50, color = "green", linetype = "dashed") +
  theme_classic() 

npg_cd

# Other perennials

op_cd <- ggscatter(trial2.sub_cd, x = "iag_cov", y = "OP", # add = "reg.line",
                     shape = 16,
                     color = "grey19",
                     size = 1,
                     add.params = list(color = "red",
                                       fill = "black",
                                       linetype = "dashed",
                                       size = 1),
                     conf.int = F, conf.int.level = 0.95, legend = "bottom",
                     xlab = "IAG % cover",  
                     ylab = "OP % cover",
                     title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 115)) +
#  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
#           label.x = 30, label.y = 110, p.accuracy = 0.001, r.accuracy = 0.01,
#           cor.coef.name = "rho", method = "spearman", size = 6) +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

op_cd

# Other annuals

oa_cd <- ggscatter(trial2.sub_cd, x = "iag_cov", y = "OA", add = "reg.line",
                                shape = 16,
                                color = "grey19",
                                size = 1,
                                add.params = list(color = "blue",
                                                  fill = "black",
                                                  linetype = "dashed",
                                                  size = 1),
                                conf.int = F, conf.int.level = 0.95, legend = "bottom",
                                xlab = "IAG % cover",  
                                ylab = "OA % cover",
                                title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 115)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 110, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color = "blue") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

oa_cd

# Richness

rich_cd <- ggscatter(trial2.sub_cd, x = "iag_cov", y = "rich", add = "reg.line",
                                     shape = 16,
                                     color = "grey19",
                                     size = 1,
                                     add.params = list(color = "red",
                                                       fill = "black",
                                                       linetype = "dashed",
                                                       size = 1),
                                     conf.int = F, conf.int.level = 0.95, legend = "bottom",
                                     xlab = "IAG % cover",  
                                     ylab = "Richness",
                                     title = "(B) Cold Deserts") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 40)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 35, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color = "red") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

rich_cd

# All Ecoregions

# Shannon

shan_all <- ggscatter(trial2.sub, x = "iag_cov", y = "Shannon", add = "reg.line",
                      shape = 16,
                      color = "grey19",
                      size = 1,
                      add.params = list(color = "red",
                                        fill = "black",
                                        linetype = "dashed",
                                        size = 1),
                      conf.int = F, conf.int.level = 0.95, legend = "bottom",
                      xlab = "IAG % cover",  
                      ylab = "H'",
                      title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 4)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 3.4, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color = "red") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

shan_all

# NPG

npg_all <- ggscatter(trial2.sub, x = "iag_cov", y = "npg_cov", add = "reg.line",
                     shape = 16,
                     color = "grey19",
                     size = 1,
                     add.params = list(color = "red",
                                       fill = "black",
                                       linetype = "dashed",
                                       size = 1),
                     conf.int = F, conf.int.level = 0.95, legend = "bottom",
                     xlab = "IAG % cover",  
                     ylab = "NPG % cover",
                     title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 100)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 90, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color ="red") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

npg_all

# All other perennials

op_all <- ggscatter(trial2.sub, x = "iag_cov", y = "OP", add = "reg.line",
                                      shape = 16,
                                      color = "grey19",
                                      size = 1,
                                      add.params = list(color = "red",
                                                        fill = "black",
                                                        linetype = "dashed",
                                                        size = 1),
                                      conf.int = F, conf.int.level = 0.95, legend = "bottom",
                                      xlab = "IAG % cover",  
                                      ylab = "OP % cover",
                                      title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 115)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 110, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color ="red") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

op_all

# Other annuals

oa_all <- ggscatter(trial2.sub, x = "iag_cov", y = "OA", add = "reg.line",
                                         shape = 16,
                                         color = "grey19",
                                         size = 1,
                                         add.params = list(color = "blue",
                                                           fill = "black",
                                                           linetype = "dashed",
                                                           size = 1),
                                         conf.int = F, conf.int.level = 0.95, legend = "bottom",
                                         xlab = "IAG % cover",  
                                         ylab = "OA % cover",
                                         title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 115)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 110, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color ="blue") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

oa_all

# Richness

rich_all <- ggscatter(trial2.sub, x = "iag_cov", y = "rich", add = "reg.line",
          shape = 16,
          color = "grey19",
          size = 1,
          add.params = list(color = "red",
                            fill = "black",
                            linetype = "dashed",
                            size = 1),
          conf.int = F, conf.int.level = 0.95, legend = "bottom",
          xlab = "IAG % cover",  
          ylab = "Richness",
          title = "(A) All Ecoregions") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 40)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 35, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color = "red") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
theme_classic() 

rich_all

# Prairies

# Shannon

shan_pr <- ggscatter(trial2.sub_pr, x = "iag_cov", y = "Shannon", add = "reg.line",
                      shape = 16,
                      color = "grey19",
                      size = 1,
                      add.params = list(color = "red",
                                        fill = "black",
                                        linetype = "dashed",
                                        size = 1),
                      conf.int = F, conf.int.level = 0.95, legend = "bottom",
                      xlab = "IAG % cover",  
                      ylab = "H'",
                      title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 4)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 3.4, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color = "red") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

shan_pr

# NPG

npg_pr <- ggscatter(trial2.sub_pr, x = "iag_cov", y = "npg_cov", # add = "reg.line",
                     shape = 16,
                     color = "grey19",
                     size = 1,
                     add.params = list(color = "red",
                                       fill = "black",
                                       linetype = "dashed",
                                       size = 1),
                     conf.int = F, conf.int.level = 0.95, legend = "bottom",
                     xlab = "IAG % cover",  
                     ylab = "NPG % cover",
                     title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 100)) +
#  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
#           label.x = 30, label.y = 90, p.accuracy = 0.001, r.accuracy = 0.01,
#           cor.coef.name = "rho", method = "spearman") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

npg_pr

# Other perennials

op_pr <- ggscatter(trial2.sub_pr, x = "iag_cov", y = "OP", # add = "reg.line",
                                      shape = 16,
                                      color = "grey19",
                                      size = 1,
                                      add.params = list(color = "red",
                                                        fill = "black",
                                                        linetype = "dashed",
                                                        size = 1),
                                      conf.int = F, conf.int.level = 0.95, legend = "bottom",
                                      xlab = "IAG % cover",  
                                      ylab = "OP % cover",
                                      title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 115)) +
#  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
#           label.x = 30, label.y = 110, p.accuracy = 0.001, r.accuracy = 0.01,
#           cor.coef.name = "rho", method = "spearman") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

op_pr

# Other annuals

oa_pr <- ggscatter(trial2.sub_pr, x = "iag_cov", y = "OA", add = "reg.line",
                                         shape = 16,
                                         color = "grey19",
                                         size = 1,
                                         add.params = list(color = "red",
                                                           fill = "black",
                                                           linetype = "dashed",
                                                           size = 1),
                                         conf.int = F, conf.int.level = 0.95, legend = "bottom",
                                         xlab = "IAG % cover",  
                                         ylab = "OA % cover",
                                         title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 115)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 110, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color ="red") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

oa_pr

# Richness

rich_pr <- ggscatter(trial2.sub_pr, x = "iag_cov", y = "rich", add = "reg.line",
                      shape = 16,
                      color = "grey19",
                      size = 1,
                      add.params = list(color = "red",
                                        fill = "black",
                                        linetype = "dashed",
                                        size = 1),
                      conf.int = F, conf.int.level = 0.95, legend = "bottom",
                      xlab = "IAG % cover",  
                      ylab = "Richness",
                      title = "(C) Prairies") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 40)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 35, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color = "red") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

rich_pr

# Westerm Cordillera

# Shannon

shan_wc <- ggscatter(trial2.sub_wc, x = "iag_cov", y = "Shannon", # add = "reg.line",
                     shape = 16,
                     color = "grey19",
                     size = 1,
                     add.params = list(color = "red",
                                       fill = "black",
                                       linetype = "dashed",
                                       size = 1),
                     conf.int = F, conf.int.level = 0.95, legend = "bottom",
                     xlab = "IAG % cover",  
                     ylab = "H'",
                     title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 4)) +
#  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
#           label.x = 30, label.y = 3.4, p.accuracy = 0.001, r.accuracy = 0.01,
#           cor.coef.name = "rho", method = "spearman") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

shan_wc

# NPG

npg_wc <- ggscatter(trial2.sub_wc, x = "iag_cov", y = "npg_cov", add = "reg.line",
                    shape = 16,
                    color = "grey19",
                    size = 1,
                    add.params = list(color = "red",
                                      fill = "black",
                                      linetype = "dashed",
                                      size = 1),
                    conf.int = F, conf.int.level = 0.95, legend = "bottom",
                    xlab = "IAG % cover",  
                    ylab = "NPG % cover",
                    title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 100)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 90, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color ="red") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

npg_wc

# Other perennials

op_wc <- ggscatter(trial2.sub_wc, x = "iag_cov", y = "OP", add = "reg.line",
                                     shape = 16,
                                     color = "grey19",
                                     size = 1,
                                     add.params = list(color = "red",
                                                       fill = "black",
                                                       linetype = "dashed",
                                                       size = 1),
                                     conf.int = F, conf.int.level = 0.95, legend = "bottom",
                                     xlab = "IAG % cover",  
                                     ylab = "OP % cover",
                                     title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 115)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 110, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color ="red") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

op_wc

# Other annuals

oa_wc <- ggscatter(trial2.sub_wc, x = "iag_cov", y = "OA", add = "reg.line",
                                        shape = 16,
                                        color = "grey19",
                                        size = 1,
                                        add.params = list(color = "blue",
                                                          fill = "black",
                                                          linetype = "dashed",
                                                          size = 1),
                                        conf.int = F, conf.int.level = 0.95, legend = "bottom",
                                        xlab = "IAG % cover",  
                                        ylab = "OA % cover",
                                        title = "") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 115)) +
  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
           label.x = 30, label.y = 110, p.accuracy = 0.001, r.accuracy = 0.01,
           cor.coef.name = "rho", method = "spearman", size = 6, color ="blue") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

oa_wc

# Richness

rich_wc <- ggscatter(trial2.sub_wc, x = "iag_cov", y = "rich", # add = "reg.line",
                     shape = 16,
                     color = "grey19",
                     size = 1,
                     add.params = list(color = "red",
                                       fill = "black",
                                       linetype = "dashed",
                                       size = 1),
                     conf.int = F, conf.int.level = 0.95, legend = "bottom",
                     xlab = "IAG % cover",  
                     ylab = "Richness",
                     title = "(D) Western Cordillera") +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 40)) +
#  stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")),
#           label.x = 30, label.y = 35, p.accuracy = 0.001, r.accuracy = 0.01,
#           cor.coef.name = "rho", method = "spearman") +
  font("title", size = 22) +
  font("xlab", size = 18) +
  font("ylab", size = 18) +
  font("xy.text", size = 14)
  theme_classic() 

rich_wc

# Pane all, resolution 1500X1000

pane_all <- cowplot::plot_grid(rich_all + theme(legend.position="none"),
                               shan_all + rremove("xlab") + theme(legend.position="none"),
                               npg_all + rremove("xlab") + theme(legend.position="none"),
                               op_all + rremove("xlab") + theme(legend.position="none"),
                               oa_all + theme(legend.position="none") + rremove("xlab"),
                               rich_cd + theme(legend.position="none"),
                               shan_cd + rremove("xlab") + theme(legend.position="none"),
                               npg_cd + rremove("xlab") + theme(legend.position="none"),
                               op_cd + rremove("xlab") + theme(legend.position="none"),
                               oa_cd + theme(legend.position="none") + rremove("xlab"),
                               rich_pr + theme(legend.position="none"),
                               shan_pr + rremove("xlab") + theme(legend.position="none"),
                               npg_pr + rremove("xlab") + theme(legend.position="none"),
                               op_pr + rremove("xlab") + theme(legend.position="none"),
                               oa_pr + theme(legend.position="none") + rremove("xlab"),
                               rich_wc + theme(legend.position="none"),
                               shan_wc + rremove("xlab") + theme(legend.position="none"),
                               npg_wc + rremove("xlab") + theme(legend.position="none"),
                               op_wc + rremove("xlab") + theme(legend.position="none"),
                               oa_wc + theme(legend.position="none") + rremove("xlab"),
                               align = "hv",
                               cols = 5,
                               rows = 4)

pane_all
