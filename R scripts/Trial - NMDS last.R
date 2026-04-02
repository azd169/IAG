library(vegan)
library(tidyverse)
library(car)
library(ggfortify)
library(ggrepel)
library(ggsci)
library(goeveg)
library(stringr)
library(ggordiplots)
library(labdsv)

# Data

NMDS_all1b <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/NMDS_all.csv",
                       header = T)

env_all1c <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/trial2.csv",
                       header = T)

fgroups <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/fgroups.csv",
                    header = T)

aspect <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/Trial2.aspect.csv",
                   header = T)

NMDS_all1 <- NMDS_all1b %>%
  dplyr::rename(BRAR = iag_Bromus.arvensis,
                BRTE = iag_Bromus.tectorum,
                TACA = iag_Taeniatherum.caput.medusae,
                VEDU = iag_Ventenata.dubia) %>%
  dplyr::select(-contains(c(".spp"))) # Removing genus only entries

fgroups1 <- fgroups %>%
  dplyr::mutate(OP = npf_cov + nps_cov + ipg_cov + ipf_cov + ips_cov) %>%
  dplyr::mutate(OA = naf_cov + nag_cov + iaf_cov) %>%
  dplyr::rename(Genus = gen_cov) %>%
  dplyr::rename(NPG = npg_cov) %>%
  dplyr::rename(IAG = iag_cov) %>%
  dplyr::select(-c("naf_cov",
                   "nag_cov",
                   "npf_cov",
                   "nps_cov",
                   "ips_cov",
                   "ipf_cov",
                   "ipg_cov",
                   "iaf_cov"))

# Concordance

all(NMDS_all1$Plot == env_all1c$Plot) # Same order
all(env_all1c$Plot == fgroups1$Plot) # Same order

fgroups1a <- dplyr::select(fgroups1, -c("Plot"))
env_all1bb <- cbind(env_all1c, fgroups1a, aspect)

env_all1b <- env_all1bb %>%
 dplyr::select(-c(66))

# Environmental variable screening

env_all1a <- env_all1b %>%
  dplyr::mutate(BD = BD0cm + BD5cm + BD15cm + BD30cm,
                SOC = SOC0cm + SOC5cm + SOC15cm + SOC30cm,
                pH = pH0cm + pH5cm + pH15cm + pH30cm,
                N = N0cm + N5cm + N15cm + N30cm,
                Clay = Clay0cm + Clay5cm + Clay15cm + Clay30cm,
                Sand = Sand0cm + Sand5cm + Sand15cm + Sand30cm,
                North_Slope = Northness * Slope) %>%
  dplyr::select(-contains(c("0cm", "5cm", "15cm", "30cm", "60cm", "100cm", "200cm"))) %>%
  dplyr::select(-c("Aspect", "rich", "Shannon", "Lat",
                   "Lon", "State", "Aridity", "Elevation", "North_Slope",
                   "IAG", "OA", "OP", "Genus", "NPG")) %>%
  dplyr::rename(Litter = litter,
                Bare_rock = bare_rock)

#regional Datasets

NMDS_data <- cbind(NMDS_all1, env_all1a$Region) %>%
  dplyr::rename(Region = "env_all1a$Region") %>%
  dplyr::relocate(Region, .after = Plot)

NMDS_cd <- subset(NMDS_data, Region %in% c("Cold Deserts")) %>% # Cold Deserts
  dplyr::select(-c("Plot", "Region")) # Removing Plot and Region columns

NMDS_wc <- subset(NMDS_data, Region %in% c("Western Cordillera")) %>% # Western Cordillera
  dplyr::select(-c("Plot", "Region")) # Removing Plot and Region columns

NMDS_pr <- subset(NMDS_data, Region %in% c("West and South Central Semiarid Prairies")) %>% # Prairies
  dplyr::select(-c("Plot", "Region")) # Removing Plot and Region columns
  
NMDS_all <- NMDS_data %>% # All Regions
  dplyr::select(-c("Plot", "Region"))  # Removing Plot and Region columns
  
# Drop some unnecessary columns

env_cd <- subset(env_all1a, Region %in% c("Cold Deserts")) %>% # Cold Deserts
  dplyr::select(-c("Plot", "Region")) 

env_wc <- subset(env_all1a, Region %in% c("Western Cordillera")) %>% # Western Cordillera
  dplyr::select(-c("Plot", "Region")) 

env_pr <- subset(env_all1a, Region %in% c("West and South Central Semiarid Prairies")) %>% # Prairies
  dplyr::select(-c("Plot", "Region")) 

env_all <- env_all1a %>% # All Regions
  dplyr::select(-c("Plot", "Region")) 

# NMDS

set.seed(12345)

# DCA to check the length of the 1st axis (linear ord if < 4, non-linear if > 4 )

decorana(NMDS_all)
decorana(NMDS_cd)
decorana(NMDS_pr)
decorana(NMDS_wc)

# Scree plot: stress > 0.2 poor, <0.2 fair, <0.1 good, < 0.05 excellent (Clarke 1993)

dimcheckMDS(NMDS_all, distance = "bray", k = 10) # From the screeplot go with 7 dimensions - All Regions
dimcheckMDS(NMDS_cd, distance = "bray", k = 10) # From the screeplot go with 7 dimensions - Cold Deserts
dimcheckMDS(NMDS_pr, distance = "bray", k = 10) # From the screeplot go with 7 dimensions - Prairies
dimcheckMDS(NMDS_wc, distance = "bray", k = 10) # From the screeplot go with 7 dimensions - Western Cordillera

NMDSalleco <- metaMDS(NMDS_all, # All Regions
                      autotransform = T, # Performs sqrt transformation and/or Wisconsin double standardization
                      distance = "bray", # Dissimilarity index
                      k = 7, # Number of dimensions
                      trymax = 999, # Max n. of random starts in search of stable solution
                      trace = T, # Traces the function
                      wascores = T, # Calculates species scores
                      expand = T, # Expand weighted averages of species in wascores
                      pc = T, # Rotates to principal components
                      center = T, # Centers the configuration
                      tidy = T) # Returns ggplot2 compatible scores

stressplot(NMDSalleco) # Stress plot

NMDScdeco <- metaMDS(NMDS_cd, # Cold Deserts
                      autotransform = T, # Performs sqrt transformation and/or Wisconsin double standardization
                      distance = "bray", # Dissimilarity index
                      k = 7, # Number of dimensions
                      trymax = 999, # Max n. of random starts in search of stable solution
                      trace = T, # Traces the function
                      wascores = T, # Calculates species scores
                      expand = T, # Expand weighted averages of species in wascores
                      pc = T, # Rotates to principal components
                      center = T, # Centers the configuration
                      tidy = T) # Returns ggplot2 compatible scores

stressplot(NMDScdeco) # Stress plot

NMDSpreco <- metaMDS(NMDS_pr, # Prairies
                     autotransform = T, # Performs sqrt transformation and/or Wisconsin double standardization
                     distance = "bray", # Dissimilarity index
                     k = 7, # Number of dimensions
                     trymax = 999, # Max n. of random starts in search of stable solution
                     trace = T, # Traces the function
                     wascores = T, # Calculates species scores
                     expand = T, # Expand weighted averages of species in wascores
                     pc = T, # Rotates to principal components
                     center = T, # Centers the configuration
                     tidy = T) # Returns ggplot2 compatible scores

stressplot(NMDSpreco) # Stress plot

NMDSwceco <- metaMDS(NMDS_wc, # Western Cordillera
                     autotransform = T, # Performs sqrt transformation and/or Wisconsin double standardization
                     distance = "bray", # Dissimilarity index
                     k = 7, # Number of dimensions
                     trymax = 999, # Max n. of random starts in search of stable solution
                     trace = T, # Traces the function
                     wascores = T, # Calculates species scores
                     expand = T, # Expand weighted averages of species in wascores
                     pc = T, # Rotates to principal components
                     center = T, # Centers the configuration
                     tidy = T) # Returns ggplot2 compatible scores

stressplot(NMDSwceco) # Stress plot

# Environmental vectors 

# All Regions

vec_all_eco <- envfit(NMDSalleco, # Ordination
                      env_all, # Environmental variables matrix
                      permutations = 999,
                      scaling = "species",
                      p.max = 0.05,
                      choices = c(1:2)) # Axes to plotted

vec_all_eco

# Cold Deserts

vec_cd_eco <- envfit(NMDScdeco, # Ordination
                      env_cd, # Environmental variables matrix
                      permutations = 999,
                      scaling = "species",
                      p.max = 0.05,
                      choices = c(1:2)) # Axes to plotted

vec_cd_eco

# Prairies

vec_pr_eco <- envfit(NMDSpreco, # Ordination
                     env_pr, # Environmental variables matrix
                     permutations = 999,
                     scaling = "species",
                     p.max = 0.05,
                     choices = c(1:2)) # Axes to plotted

vec_pr_eco

# Western Cordillera

vec_wc_eco <- envfit(NMDSwceco, # Ordination
                     env_wc, # Environmental variables matrix
                     permutations = 999,
                     scaling = "species",
                     p.max = 0.05,
                     choices = c(1:2)) # Axes to plotted

vec_wc_eco

# Species dataframe

# All Regions

NMDSall_sp <- data.frame(NMDS1 = NMDSalleco$species[,1], 
                         NMDS2 = NMDSalleco$species[,2])
NMDSall_sp <- cbind(NMDSall_sp, Species = rownames((NMDSall_sp)))
NMDSall_sp <- na.omit(NMDSall_sp)

# Cold Deserts

NMDScd_sp <- data.frame(NMDS1 = NMDScdeco$species[,1],
                         NMDS2 = NMDScdeco$species[,2])
NMDScd_sp <- cbind(NMDScd_sp, Species = rownames((NMDScd_sp)))
NMDScd_sp <- na.omit(NMDScd_sp)

# Prairies

NMDSpr_sp <- data.frame(NMDS1 = NMDSpreco$species[,1],
                        NMDS2 = NMDSpreco$species[,2])
NMDSpr_sp <- cbind(NMDSpr_sp, Species = rownames((NMDSpr_sp)))
NMDSpr_sp <- na.omit(NMDSpr_sp)

# Western Cordillera

NMDSwc_sp <- data.frame(NMDS1 = NMDSwceco$species[,1],
                        NMDS2 = NMDSwceco$species[,2])
NMDSwc_sp <- cbind(NMDSwc_sp, Species = rownames((NMDSwc_sp)))
NMDSwc_sp <- na.omit(NMDSwc_sp)

# Environmental vectors dataframe

# All Regions

NMDSall_vec1 <- as.data.frame(vec_all_eco$vectors$arrows)
NMDSall_vec1 <- cbind(NMDSall_vec1, env.variables = rownames((NMDSall_vec1)))
NMDSall_vec1 <- cbind(NMDSall_vec1, pval = vec_all_eco$vectors$pvals)
NMDSall_vec <- subset(NMDSall_vec1, pval <= 0.05)

# Cold Deserts

NMDScd_vec1 <- as.data.frame(vec_cd_eco$vectors$arrows)
NMDScd_vec1 <- cbind(NMDScd_vec1, env.variables = rownames((NMDScd_vec1)))
NMDScd_vec1 <- cbind(NMDScd_vec1, pval = vec_cd_eco$vectors$pvals)
NMDScd_vec <- subset(NMDScd_vec1, pval <= 0.05)

# Prairies

NMDSpr_vec1 <- as.data.frame(vec_pr_eco$vectors$arrows)
NMDSpr_vec1 <- cbind(NMDSpr_vec1, env.variables = rownames((NMDSpr_vec1)))
NMDSpr_vec1 <- cbind(NMDSpr_vec1, pval = vec_pr_eco$vectors$pvals)
NMDSpr_vec <- subset(NMDSpr_vec1, pval <= 0.05)

# Western Cordillera

NMDSwc_vec1 <- as.data.frame(vec_wc_eco$vectors$arrows)
NMDSwc_vec1 <- cbind(NMDSwc_vec1, env.variables = rownames((NMDSwc_vec1)))
NMDSwc_vec1 <- cbind(NMDSwc_vec1, pval = vec_wc_eco$vectors$pvals)
NMDSwc_vec <- subset(NMDSwc_vec1, pval <= 0.05)

# Ordination plot

# All Regions

plot_nmds_all_sp <- ggplot(data = NMDSall_sp, aes(x = NMDS1, y = NMDS2)) + 
  geom_text_repel(data = subset(NMDSall_sp, Species == "BRAR"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDSall_sp, Species == "BRTE"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDSall_sp, Species == "TACA"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDSall_sp, Species == "VEDU"),
                  aes(label = Species), size = 4) +
  geom_point(data = subset(NMDSall_sp, Species == "BRAR"),
             color = "black", size = 2.5, alpha = 0.8, shape = 15) +
  geom_point(data = subset(NMDSall_sp, Species == "BRTE"),
             color = "black", size = 2.5, alpha = 0.8, shape = 17) +
  geom_point(data = subset(NMDSall_sp, Species == "TACA"),
             color = "black", size = 2.5, alpha = 0.8, shape = 23, fill = "black") +
  geom_point(data = subset(NMDSall_sp, Species == "VEDU"),
             color = "black", size = 2.5, alpha = 0.8, shape = 19) +
  theme(axis.title = element_text(size = 10, face = "bold", color = "grey30"), 
        panel.background = element_blank(), panel.border = element_rect(fill = NA, color = "grey30"), 
        legend.key = element_blank(), 
        legend.title = element_text(size = 10, face = "bold", color = "grey30"), 
        legend.text = element_text(size = 9, color = "grey30")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  geom_segment(data = NMDSall_vec,
               aes(x = 0, xend = NMDS1, y = 0, yend = NMDS2),
               arrow = arrow(length = unit(0.25, "cm")), color = "blue", lwd = 0.3) +
  geom_text_repel(data = NMDSall_vec, aes(x = NMDS1, y = NMDS2, label = env.variables),
                  cex = 3, direction = "both", segment.size = 0.25, color = "black") + 
  labs(title = "(A) All Ecoregions")

plot_nmds_all_sp

# Cold Deserts

plot_nmds_cd_sp <- ggplot(data = NMDScd_sp, aes(x = NMDS1, y = NMDS2)) + 
  geom_text_repel(data = subset(NMDScd_sp, Species == "BRAR"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDScd_sp, Species == "BRTE"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDScd_sp, Species == "TACA"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDScd_sp, Species == "VEDU"),
                  aes(label = Species), size = 4) +
  geom_point(data = subset(NMDScd_sp, Species == "BRAR"),
             color = "black", size = 2.5, alpha = 0.8, shape = 15) +
  geom_point(data = subset(NMDScd_sp, Species == "BRTE"),
             color = "black", size = 2.5, alpha = 0.8, shape = 17) +
  geom_point(data = subset(NMDScd_sp, Species == "TACA"),
             color = "black", size = 2.5, alpha = 0.8, shape = 23, fill = "black") +
  geom_point(data = subset(NMDScd_sp, Species == "VEDU"),
             color = "black", size = 2.5, alpha = 0.8, shape = 19) +
  theme(axis.title = element_text(size = 10, face = "bold", color = "grey30"), 
        panel.background = element_blank(), panel.border = element_rect(fill = NA, color = "grey30"), 
        legend.key = element_blank(), 
        legend.title = element_text(size = 10, face = "bold", color = "grey30"), 
        legend.text = element_text(size = 9, color = "grey30")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  geom_segment(data = NMDScd_vec,
               aes(x = 0, xend = NMDS1, y = 0, yend = NMDS2),
               arrow = arrow(length = unit(0.25, "cm")), color = "blue", lwd = 0.3) +
  geom_text_repel(data = NMDScd_vec, aes(x = NMDS1, y = NMDS2, label = env.variables),
                  cex = 3, direction = "both", segment.size = 0.25, color = "black") + 
  labs(title = "(B) Cold Deserts")

plot_nmds_cd_sp

# Prairies

plot_nmds_pr_sp <- ggplot(data = NMDSpr_sp, aes(x = NMDS1, y = NMDS2)) + 
  geom_text_repel(data = subset(NMDSpr_sp, Species == "BRAR"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDSpr_sp, Species == "BRTE"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDSpr_sp, Species == "TACA"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDSpr_sp, Species == "VEDU"),
                  aes(label = Species), size = 4) +
  geom_point(data = subset(NMDSpr_sp, Species == "BRAR"),
             color = "black", size = 2.5, alpha = 0.8, shape = 15) +
  geom_point(data = subset(NMDSpr_sp, Species == "BRTE"),
             color = "black", size = 2.5, alpha = 0.8, shape = 17) +
  geom_point(data = subset(NMDSpr_sp, Species == "TACA"),
             color = "black", size = 2.5, alpha = 0.8, shape = 23, fill = "black") +
  geom_point(data = subset(NMDSpr_sp, Species == "VEDU"),
             color = "black", size = 2.5, alpha = 0.8, shape = 19) +
  theme(axis.title = element_text(size = 10, face = "bold", color = "grey30"), 
        panel.background = element_blank(), panel.border = element_rect(fill = NA, color = "grey30"), 
        legend.key = element_blank(), 
        legend.title = element_text(size = 10, face = "bold", color = "grey30"), 
        legend.text = element_text(size = 9, color = "grey30")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  geom_segment(data = NMDSpr_vec,
               aes(x = 0, xend = NMDS1, y = 0, yend = NMDS2),
               arrow = arrow(length = unit(0.25, "cm")), color = "blue", lwd = 0.3) +
  geom_text_repel(data = NMDSpr_vec, aes(x = NMDS1, y = NMDS2, label = env.variables),
                  cex = 3, direction = "both", segment.size = 0.25, color = "black") + 
  labs(title = "(C) Prairies")

plot_nmds_pr_sp

# Western Cordillera

plot_nmds_wc_sp <- ggplot(data = NMDSwc_sp, aes(x = NMDS1, y = NMDS2)) + 
  geom_text_repel(data = subset(NMDSwc_sp, Species == "BRAR"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDSwc_sp, Species == "BRTE"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDSwc_sp, Species == "TACA"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDSwc_sp, Species == "VEDU"),
                  aes(label = Species), size = 4) +
  geom_point(data = subset(NMDSwc_sp, Species == "BRAR"),
             color = "black", size = 2.5, alpha = 0.8, shape = 15) +
  geom_point(data = subset(NMDSwc_sp, Species == "BRTE"),
             color = "black", size = 2.5, alpha = 0.8, shape = 17) +
  geom_point(data = subset(NMDSwc_sp, Species == "TACA"),
             color = "black", size = 2.5, alpha = 0.8, shape = 23, fill = "black") +
  geom_point(data = subset(NMDSwc_sp, Species == "VEDU"),
             color = "black", size = 2.5, alpha = 0.8, shape = 19) +
  theme(axis.title = element_text(size = 10, face = "bold", color = "grey30"), 
        panel.background = element_blank(), panel.border = element_rect(fill = NA, color = "grey30"), 
        legend.key = element_blank(), 
        legend.title = element_text(size = 10, face = "bold", color = "grey30"), 
        legend.text = element_text(size = 9, color = "grey30")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  geom_segment(data = NMDSwc_vec,
               aes(x = 0, xend = NMDS1, y = 0, yend = NMDS2),
               arrow = arrow(length = unit(0.25, "cm")), color = "blue", lwd = 0.3) +
  geom_text_repel(data = NMDSwc_vec, aes(x = NMDS1, y = NMDS2, label = env.variables),
                  cex = 3, direction = "both", segment.size = 0.25, color = "black") + 
  labs(title = "(D) Western Cordillera")

plot_nmds_wc_sp

pane_nmds <- cowplot::plot_grid(plot_nmds_all_sp,
                                plot_nmds_cd_sp,
                                plot_nmds_pr_sp,
                                plot_nmds_wc_sp,
                                ncol = 2,
                                nrow = 2)

pane_nmds # 1000x700
