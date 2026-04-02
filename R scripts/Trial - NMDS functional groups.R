library(vegan)
library(tidyverse)
library(goeveg)
library(ggrepel)
library(cowplot)

fgroups1 <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/fgroups.csv",
                    header = T)

aspect <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/Trial2.aspect.csv",
                   header = T)

trial2a <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/trial2.csv",
                    header = T)

IAG <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/IAG.csv",
                    header = T)

# Concordance 

all(trial2a$Plot == fgroups1$Plot) # Same order  
all(trial2a$Plot == aspect$Plot)
all(trial2a$Plot == IAG$Plot)

IAG <- select(IAG, -c(Plot))

trial2 <- trial2a %>%
  cbind(aspect)

# Consolidating and removing some unnecessary variables

fgroups2 <- cbind(fgroups1, IAG)

fgroups <- fgroups2 %>%
  dplyr::mutate(OP = npf_cov + nps_cov + ipg_cov + ipf_cov + ips_cov) %>%
  dplyr::mutate(OA = naf_cov + nag_cov + iaf_cov) %>%
  dplyr::rename(Genus = gen_cov) %>%
  dplyr::rename(NPG = npg_cov) %>%
  dplyr::rename(IAG = iag_cov) %>%
  dplyr::select(-c("naf_cov",
                   "nag_cov",
                   #                   "Genus",
                   "npf_cov",
                   "nps_cov",
                   "ips_cov",
                   "ipf_cov",
                   "ipg_cov",
                   "iaf_cov",
                   "Plot"))

fgroups_sp <- fgroups %>% # Functional groups with all IAG species
  select(-c(IAG, Genus))

fgroups_all <- fgroups %>% # IAG as functional group, no single species
  select(-c(ALMY, APIN, BRAR, BRBR5, BRHO2, BRRA2, BRSE, BRST2, BRTE, TACA, VEDU, VUBR, VUMY, Genus))

env1 <- cbind(trial2a, aspect)

env <- env1 %>%
  dplyr::select( 
    -c(Region,
       Plot,
       Lat,
       Lon,
       State,
       Aspect,
       rich,
       Shannon,
       rich_no_iag,
       Shannon_no_iag,
       Aridity)) %>%
  dplyr::rename(Litter = litter,
                Bare_rock = bare_rock) %>%
  dplyr::mutate(BD = BD0cm + BD5cm + BD15cm + BD30cm,
                SOC = SOC0cm + SOC5cm + SOC15cm + SOC30cm,
                pH = pH0cm + pH5cm + pH15cm + pH30cm,
                N = N0cm + N5cm + N15cm + N30cm,
                Clay = Clay0cm + Clay5cm + Clay15cm + Clay30cm,
                Sand = Sand0cm + Sand5cm + Sand15cm + Sand30cm,
                North_Slope = Northness * Slope) %>%
  dplyr::select(-contains(c("0cm", "5cm", "15cm", "30cm", "60cm", "100cm", "200cm", "Aridity", "North_Slope")))

# DCA to check the length of the 1st axis (linear ord if < 4, non-linear if > 4 )

decorana(fgroups_sp) # IAG species
decorana(fgroups_all) # IAG group

# Scree plot: stress > 0.2 poor, <0.2 fair, <0.1 good, < 0.05 excellent (Clarke 1993)

dimcheckMDS(fgroups_sp, distance = "bray", k = 10) # IAG species - 4D
dimcheckMDS(fgroups_all, distance = "bray", k = 4) # IAG group - 3D

# IAG species

NMDS_sp <- metaMDS(fgroups_sp, 
                   autotransform = T, # Performs sqrt transformation and/or Wisconsin double standardization
                   distance = "bray", # Dissimilarity index
                   k = 4, # Number of dimensions
                   trymax = 999, # Max n. of random starts in search of stable solution
                   trace = T, # Traces the function
                   wascores = T, # Calculates species scores
                   expand = T, # Expand weighted averages of species in wascores
                   pc = T, # Rotates to principal components
                   center = T, # Centers the configuration
                   tidy = T) # Returns ggplot2 compatible scores

stressplot(NMDS_sp) # Stress plot

# IAG group

NMDS_all <- metaMDS(fgroups_all, 
                    autotransform = T, # Performs sqrt transformation and/or Wisconsin double standardization
                    distance = "bray", # Dissimilarity index
                    k = 3, # Number of dimensions
                    trymax = 999, # Max n. of random starts in search of stable solution
                    trace = T, # Traces the function
                    wascores = T, # Calculates species scores
                    expand = T, # Expand weighted averages of species in wascores
                    pc = T, # Rotates to principal components
                    center = T, # Centers the configuration
                    tidy = T) # Returns ggplot2 compatible scores

stressplot(NMDS_all) # Stress plot

# Environmental vectors

# IAG species

envf_sp <- envfit(NMDS_sp, # Ordination
                  env, # Environmental variables matrix
                  permutations = 999,
                  scaling = "species",
                  p.max = 0.05,
                  choices = c(1:2)) # Axes to plotted

envf_sp

# IAG group

envf_all <- envfit(NMDS_all, # Ordination
                   env, # Environmental variables matrix
                   permutations = 999,
                   scaling = "species",
                   p.max = 0.05,
                   choices = c(1:2)) # Axes to plotted

envf_all

# Species dataframe

# IAG all

NMDS_sp1 <- data.frame(NMDS1 = NMDS_sp$species[,1], 
                       NMDS2 = NMDS_sp$species[,2])

NMDS_sp1 <- cbind(NMDS_sp1, Species = rownames((NMDS_sp1)))
NMDS_sp1 <- na.omit(NMDS_sp1)

# IAG group

NMDS_gr <- data.frame(NMDS1 = NMDS_all$species[,1], 
                      NMDS2 = NMDS_all$species[,2])

NMDS_gr <- cbind(NMDS_gr, Species = rownames((NMDS_gr)))
NMDS_gr <- na.omit(NMDS_gr)

# Environmental vectors dataframe

# IAG group

NMDS_vec1 <- as.data.frame(envf_all$vectors$arrows)
NMDS_vec1 <- cbind(NMDS_vec1, env.variables = rownames((NMDS_vec1)))
NMDS_vec1 <- cbind(NMDS_vec1, pval = envf_all$vectors$pvals)
NMDS_vec_all <- subset(NMDS_vec1, pval <= 0.05)

# IAG species

NMDS_vec2 <- as.data.frame(envf_sp$vectors$arrows)
NMDS_vec2 <- cbind(NMDS_vec2, env.variables = rownames((NMDS_vec2)))
NMDS_vec2 <- cbind(NMDS_vec2, pval = envf_sp$vectors$pvals)
NMDS_vec_sp <- subset(NMDS_vec2, pval <= 0.05)

# IAG group

plot_nmds_gr <- ggplot(data = NMDS_gr, aes(x = NMDS1, y = NMDS2)) + 
  geom_text_repel(data = subset(NMDS_gr, Species == "IAG"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_gr, Species == "NPG"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_gr, Species == "OA"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_gr, Species == "OP"),
                  aes(label = Species), size = 4) +
  geom_point(data = subset(NMDS_gr, Species == "IAG"),
             color = "black", size = 2.5, alpha = 0.8, shape = 15) +
  geom_point(data = subset(NMDS_gr, Species == "NPG"),
             color = "black", size = 2.5, alpha = 0.8, shape = 17) +
  geom_point(data = subset(NMDS_gr, Species == "OA"),
             color = "black", size = 2.5, alpha = 0.8, shape = 23, fill = "black") +
  geom_point(data = subset(NMDS_gr, Species == "OP"),
             color = "black", size = 2.5, alpha = 0.8, shape = 19) +
  theme(axis.title = element_text(size = 10, face = "bold", color = "grey30"), 
        panel.background = element_blank(), panel.border = element_rect(fill = NA, color = "grey30"), 
        legend.key = element_blank(), 
        legend.title = element_text(size = 10, face = "bold", color = "grey30"), 
        legend.text = element_text(size = 9, color = "grey30")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  geom_segment(data = NMDS_vec_all,
               aes(x = 0, xend = NMDS1, y = 0, yend = NMDS2),
               arrow = arrow(length = unit(0.25, "cm")), color = "blue", lwd = 0.3) +
  geom_text_repel(data = NMDS_vec_all, aes(x = NMDS1, y = NMDS2, label = env.variables),
                  cex = 3, direction = "both", segment.size = 0.25, color = "black") +
  ggtitle("(A) IAG as functional group")

plot_nmds_gr

# IAG species

plot_nmds_sp <- ggplot(data = NMDS_sp1, aes(x = NMDS1, y = NMDS2)) + 
  geom_text_repel(data = subset(NMDS_sp1, Species == "NPG"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "OA"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "OP"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "ALMY"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "APIN"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "BRAR"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "BRBR5"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "BRHO2"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "BRRA2"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "BRSE"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "BRST2"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "BRTE"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "TACA"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "VEDU"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "VUBR"),
                  aes(label = Species), size = 4) +
  geom_text_repel(data = subset(NMDS_sp1, Species == "VUMY"),
                  aes(label = Species), size = 4) +
  geom_point(data = subset(NMDS_sp1, Species == "NPG"),
             color = "black", size = 2.5, alpha = 0.8, shape = 17) +
  geom_point(data = subset(NMDS_sp1, Species == "OA"),
             color = "black", size = 2.5, alpha = 0.8, shape = 23, fill = "black") +
  geom_point(data = subset(NMDS_sp1, Species == "OP"),
             color = "black", size = 2.5, alpha = 0.8, shape = 19) +
  geom_point(data = subset(NMDS_sp1, Species == c("ALMY")),
             color = "black", size = 2.5, alpha = 0.8, shape = 21) +
  geom_point(data = subset(NMDS_sp1, Species == c("APIN")),
             color = "black", size = 2.5, alpha = 0.8, shape = 21) +
  geom_point(data = subset(NMDS_sp1, Species == c("BRAR")),
             color = "black", size = 2.5, alpha = 0.8, shape = 21) +
  geom_point(data = subset(NMDS_sp1, Species == c("BRBR5")),
             color = "black", size = 2.5, alpha = 0.8, shape = 21) +
  geom_point(data = subset(NMDS_sp1, Species == c("BRHO2")),
             color = "black", size = 2.5, alpha = 0.8, shape = 21) +
  geom_point(data = subset(NMDS_sp1, Species == c("BRRA1")),
             color = "black", size = 2.5, alpha = 0.8, shape = 21) +
  geom_point(data = subset(NMDS_sp1, Species == c("BRSE")),
             color = "black", size = 2.5, alpha = 0.8, shape = 21) +
  geom_point(data = subset(NMDS_sp1, Species == c("BRST2")),
             color = "black", size = 2.5, alpha = 0.8, shape = 21) +
  geom_point(data = subset(NMDS_sp1, Species == c("BRTE")),
             color = "black", size = 2.5, alpha = 0.8, shape = 21) +
  geom_point(data = subset(NMDS_sp1, Species == c("TACA")),
             color = "black", size = 2.5, alpha = 0.8, shape = 21) +
  geom_point(data = subset(NMDS_sp1, Species == c("VEDU")),
             color = "black", size = 2.5, alpha = 0.8, shape = 21) +
  geom_point(data = subset(NMDS_sp1, Species == c("VUBR")),
             color = "black", size = 2.5, alpha = 0.8, shape = 21) +
  geom_point(data = subset(NMDS_sp1, Species == c("VUMY")),
             color = "black", size = 2.5, alpha = 0.8, shape = 21) +
  theme(axis.title = element_text(size = 10, face = "bold", color = "grey30"), 
        panel.background = element_blank(), panel.border = element_rect(fill = NA, color = "grey30"), 
        legend.key = element_blank(), 
        legend.title = element_text(size = 10, face = "bold", color = "grey30"), 
        legend.text = element_text(size = 9, color = "grey30")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  geom_segment(data = NMDS_vec_sp,
               aes(x = 0, xend = NMDS1, y = 0, yend = NMDS2),
               arrow = arrow(length = unit(0.25, "cm")), color = "blue", lwd = 0.3) +
  geom_text_repel(data = NMDS_vec_sp, aes(x = NMDS1, y = NMDS2, label = env.variables),
                  cex = 3, direction = "both", segment.size = 0.25, color = "black") +
  ggtitle("(B) IAG as single species")

plot_nmds_sp

pane <- cowplot::plot_grid(plot_nmds_gr,
                           plot_nmds_sp,
                           ncol = 1,
                           nrow = 2)

pane
