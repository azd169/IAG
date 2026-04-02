library(lme4)
library(vegan)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(car)
library(ggfortify)
library(ggrepel)
library(ggsci)
library(goeveg)
library(RVAideMemoire)

#remotes::install_github("jfq3/ggordiplots")
#remotes::install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")

library(pairwiseAdonis)
library(stringr)
library(ggordiplots)

#Import the master spreadsheet template
#from work computer
#trial<-read.csv("C:\\Users\\adestef2\\Documents\\Andrea\\R Working Directory\\trial.csv", header=T)

#from personal laptop
trial<-read.csv("C:/Users/andre/OneDrive - LSU AgCenter/Documents/Andrea De Stefano/R working directory/trial.csv",
                header=T)

#Read the same dataset stored in gitHub
#trial<-read.csv("https://raw.githubusercontent.com/azd169/postdoc/main/trial.csv?token=ALQ2BPFQRKQZBRYZ7GEDW73AUKHKQ", header=T)

trial<-as_tibble(trial)

#removing 1st variable X
trial<-trial %>% select(-c(1))

#functional groups cover
#introduced annual forbs
iaf<-trial %>%
  select(starts_with("iaf_")) %>%
  mutate(iaf_cov=rowSums(.))

#introduced perennial forbs
ipf<-trial %>%
  select(starts_with("ipf_")) %>%
  mutate(ipf_cov=rowSums(.))

#introduced annual graminoids
iag<-trial %>%
  select(starts_with("iag_")) %>%
  mutate(iag_cov=rowSums(.))

#introduced perennial graminoids
ipg<-trial %>%
  select(starts_with("ipg_")) %>%
  mutate(ipg_cov=rowSums(.))

#introduced perennial shrubs
ips<-trial %>%
  select(starts_with("ips_")) %>%
  mutate(ips_cov=rowSums(.))

#native annual forbs
naf<-trial %>%
  select(starts_with("naf_")) %>%
  mutate(naf_cov=rowSums(.))

#native perennial forbs
npf<-trial %>%
  select(starts_with("npf_")) %>%
  mutate(npf_cov=rowSums(.))

#native annual graminoids
nag<-trial %>%
  select(starts_with("nag_")) %>%
  mutate(nag_cov=rowSums(.))

#native perennial graminoids
npg<-trial %>%
  select(starts_with("npg_")) %>%
  mutate(npg_cov=rowSums(.))

#native perennial shrubs
nps<-trial %>%
  select(starts_with("nps_")) %>%
  mutate(nps_cov=rowSums(.))

#genus only
gen<-trial %>%
  select(starts_with("gen_")) %>%
  mutate(gen_cov=rowSums(.))

#functional groups database
fg_cov<-bind_cols(iaf_cov=iaf$iaf_cov, 
                  ipf_cov=ipf$ipf_cov,
                  iag_cov=iag$iag_cov,
                  ipg_cov=ipg$ipg_cov,
                  ips_cov=ips$ips_cov,
                  naf_cov=naf$naf_cov,
                  npf_cov=npf$npf_cov,
                  nag_cov=nag$nag_cov,
                  npg_cov=npg$npg_cov,
                  nps_cov=nps$nps_cov,
                  gen_cov=gen$gen_cov)

fg_cov<-fg_cov %>%
  mutate(nat_cov=naf_cov+npf_cov+nag_cov+npg_cov+nps_cov,
         intr_cov=iaf_cov+ipf_cov+iag_cov+ipg_cov+ips_cov)

#incidence dataset
trial_inc<-trial %>%
  select(-c(1:34)) %>%
  mutate(across(c(1:last_col()),~ifelse(.>0,1,0)))

#functional groups incidence
#introduced annual forbs
iaf_inc<-trial_inc %>%
  select(starts_with("iaf_")) %>%
  mutate(iaf_inc=rowSums(.))

#introduced perennial forbs
ipf_inc<-trial_inc %>%
  select(starts_with("ipf_")) %>%
  mutate(ipf_inc=rowSums(.))

#introduced annual graminoids
iag_inc<-trial_inc %>%
  select(starts_with("iag_")) %>%
  mutate(iag_inc=rowSums(.))

#introduced perennial graminoids
ipg_inc<-trial_inc %>%
  select(starts_with("ipg_")) %>%
  mutate(ipg_inc=rowSums(.))

#introduced perennial shrubs
ips_inc<-trial_inc %>%
  select(starts_with("ips_")) %>%
  mutate(ips_inc=rowSums(.))

#native annual forbs
naf_inc<-trial_inc %>%
  select(starts_with("naf_")) %>%
  mutate(naf_inc=rowSums(.))

#native perennial forbs
npf_inc<-trial_inc %>%
  select(starts_with("npf_")) %>%
  mutate(npf_inc=rowSums(.))

#native annual graminoids
nag_inc<-trial_inc %>%
  select(starts_with("nag_")) %>%
  mutate(nag_inc=rowSums(.))

#native perennial graminoids
npg_inc<-trial_inc %>%
  select(starts_with("npg_")) %>%
  mutate(npg_inc=rowSums(.))

#native perennial shrubs
nps_inc<-trial_inc %>%
  select(starts_with("nps_")) %>%
  mutate(nps_inc=rowSums(.))

#genus only
gen_inc<-trial_inc %>%
  select(starts_with("gen_")) %>%
  mutate(gen_inc=rowSums(.))

#functional groups database
fg_inc<-bind_cols(iaf_inc=iaf_inc$iaf_inc, 
                  ipf_inc=ipf_inc$ipf_inc,
                  iag_inc=iag_inc$iag_inc,
                  ipg_inc=ipg_inc$ipg_inc,
                  ips_inc=ips_inc$ips_inc,
                  naf_inc=naf_inc$naf_inc,
                  npf_inc=npf_inc$npf_inc,
                  nag_inc=nag_inc$nag_inc,
                  npg_inc=npg_inc$npg_inc,
                  nps_inc=nps_inc$nps_inc,
                  gen_inc=gen_inc$gen_inc)

fg_inc<-fg_inc %>%
  mutate(nat_inc=naf_inc+npf_inc+nag_inc+npg_inc+nps_inc,
         intr_inc=iaf_inc+ipf_inc+iag_inc+ipg_inc+ips_inc)

fg_data<-cbind(fg_cov, fg_inc)

#Create a species dataset
diversity_trial<-select(trial, -c(1:38)) #Removing unnecessary columns

shannon<-diversity(diversity_trial, "shannon") #Shannon index 
simpson<-diversity(diversity_trial, "simpson") #Simpson index
invsimp<-diversity(diversity_trial, "inv") # Inverse Simpson index
richness<-specnumber(diversity_trial) #number of species formula

shannon<-as_tibble(shannon)
simpson<-as_tibble(simpson)
invsimp<-as_tibble(invsimp)
richness<-as_tibble(richness)

shannon<-rename(shannon, Shannon=value)
simpson<-rename(simpson, Simpson=value)
invsimp<-rename(invsimp, Inv_Simp=value)
richness<-rename(richness, rich=value)

div_ind<-bind_cols(c(richness, shannon, simpson, invsimp))

div_ind=div_ind %>%
  mutate(pielou=Shannon/log(rich)) %>%
  mutate(effective=exp(Shannon))

trial2<-bind_cols(trial,div_ind)
trial2<-as_tibble(trial2)
trial2=trial2 %>% relocate(rich, Shannon, Simpson, Inv_Simp, pielou, effective, .after=target)

trial2<-bind_cols(trial2, fg_data)

trial2<- trial2 %>%
  relocate(iaf_cov, ipf_cov, iag_cov, ipg_cov, ips_cov,
           naf_cov, npf_cov, nag_cov, npg_cov, nps_cov,
           gen_cov, nat_cov, intr_cov,
           iaf_inc, ipf_inc, iag_inc, ipg_inc, ips_inc,
           naf_inc, npf_inc, nag_inc, npg_inc, nps_inc,
           gen_inc, nat_inc, intr_inc,
           .after=bare_rock)

#native dataset
natives_cov<-cbind(nag, naf, npf, npg)

shannon_nat<-diversity(natives_cov, "shannon") #Shannon index

shannon_nat<-as_tibble(shannon_nat)
shannon_nat<-rename(shannon_nat, Shannon_nat=value)

trial2<-bind_cols(trial2, shannon_nat)

#Data
trial2.sub<-subset(trial2, treatment %in% c("ctrl") & collection_date %in% c("one_yr")) %>%
  mutate(Region=recode_factor(Region,
                              "6.2_Western_Cordillera"="Western Cordillera",
                              "9.4_South_Central_Semiarid_Prairies"="West and South Central Semiarid Prairies",
                              "9.3_West_Central_Semiarid_Prairies"="West and South Central Semiarid Prairies",
                              "10.1_Cold_Deserts"="Cold Deserts"))

#natives number
trial2.sub %>%
  mutate(native_inc=naf_inc+npf_inc+nag_inc+npg_inc+nps_inc, .after=rich)

#counting
trial2.sub %>% count(Region) 

#NMDS dataset
NMDS_all1<-trial2.sub %>%
  select(-c(1,3:5,8:70,last_col()))

NMDS_all1<-NMDS_all1[order(NMDS_all1$Region),] #order by Ecoregion
#rownames(NMDS_all) <- 1:nrow(NMDS_all) #re-indexing rows

NMDS_all1<-NMDS_all1 %>%
  rename_at(vars(starts_with("iag_")), 
            funs(str_replace(., "iag_", ""))) %>%
  rename_at(vars(starts_with("ipg_")), 
            funs(str_replace(., "ipg_", ""))) %>%
  rename_at(vars(starts_with("iaf_")), 
            funs(str_replace(., "iaf_", ""))) %>%
  rename_at(vars(starts_with("ipf_")), 
            funs(str_replace(., "ipf_", ""))) %>%
  rename_at(vars(starts_with("nag_")), 
            funs(str_replace(., "nag_", ""))) %>%
  rename_at(vars(starts_with("npg_")), 
            funs(str_replace(., "npg_", ""))) %>%
  rename_at(vars(starts_with("naf_")), 
            funs(str_replace(., "naf_", ""))) %>%
  rename_at(vars(starts_with("npf_")), 
            funs(str_replace(., "npf_", ""))) %>%
  rename_at(vars(starts_with("nps_")), 
            funs(str_replace(., "nps_", ""))) %>%
  rename_at(vars(starts_with("npt_")), 
            funs(str_replace(., "npt_", ""))) %>%
  rename_at(vars(starts_with("gen_")), 
            funs(str_replace(., "gen_", "")))

NMDS_all1 %>%
  select(matches("capu"))

#Cornell Ecology Programs (CEP) 8-letter abbreviations for species and site names
#colnames(NMDS_all1)<-make.cepnames(colnames(NMDS_all1)) 

NMDS_all1<-NMDS_all1 %>%
  rename(BRAR=Bromus.arvensis,
         BRTE=Bromus.tectorum,
         VEDU=Ventenata.dubia,
         TACA=Taeniatherum.caput.medusae)

#NMDS dataset
NMDS_all<-select(NMDS_all1,-c(2,3))

#NMDS environmental vectors
env_all1 <- trial2.sub %>%
  mutate(native_perennials = npf_cov + npg_cov + nps_cov, .after = rich) %>%
  mutate(introduced_perennials = ipf_cov + ipg_cov, .after = rich) %>%
  mutate(all_perennials = npf_cov + npg_cov + nps_cov + ipf_cov + ipg_cov, .after = rich)


env_all1a<-select(env_all1, -c(1, 3:6, 9:11, 18, 30:36,
                                42:45, 48:58, 61:71, 73:last_col()))
#env_all1b<-env_all1a[order(env_all1a$Region),] #order by Ecoregion
#env_all<-select(env_all1a, -c(1))

#renaming some variables
env_all1a <- env_all1a %>%
  rename(Litter = litter,
         Bare_rock = bare_rock,
         Natives = nat_cov,
         Introduced = intr_cov,
         Richness = rich,
         Intr_perennials = introduced_perennials,
         Nat_perennials = native_perennials,
         All_perennials = all_perennials,
         Natives_n = nat_inc)


write.csv(NMDS_all,
          "C:/Users/andre/OneDrive - LSU AgCenter/Documents/Andrea De Stefano/R working directory/NMDS_all.csv",
          row.names = F)

write.csv(env_all1a,
          "C:/Users/andre/OneDrive - LSU AgCenter/Documents/Andrea De Stefano/R working directory/env_all1a.csv",
          row.names = F)

write.csv(trial2.sub,
          "C:/Users/andre/OneDrive - LSU AgCenter/Documents/Andrea De Stefano/R working directory/trial2.sub.csv",
          row.names = F)

# NMDS

set.seed(12345)

# DCA to check the length of the 1st axis (linear ord if < 4, non-linear if > 4 )

decorana(NMDS_all) # DCA 1 = 7.99

# Scree plot: stress > 0.2 poor, 0.1-0.2 fair, 0.05-0.1 good, < 0.05 excellent

dimcheckMDS(NMDS_all,
            distance = "bray",
            k = 20)

NMDSalleco <- metaMDS(NMDS_all,
                      autotransform = T, # Performs sqrt transformation and/or Wisconsin double standardization
                      distance = "bray", # Dissimilarity index
                      k = 5, # Number of dimensions
                      trymax = 999, # Max n. of random starts in search of stable solution
                      trace = T, # Traces the function
                      wascores = T, # Calculates species scores
                      expand = T, # Expand weighted averages of species in wascores
                      pc = T, # Rotates to principal components
                      center = T, # Centers the configuration
                      tidy = T) # Returns ggplot2 compatible scores

stressplot(NMDSalleco) # Stress

NMDSall_data <- data.frame(NMDS1 = NMDSalleco$points[,1],
                     NMDS2 = NMDSalleco$points[,2],
                     group = NMDS_all1$Region,
                     State = NMDS_all1$State)

# Colors
# red #D55E00 (WC), green #009E73 (PR), blue #0072B2 (CD)

plot_nmds_all <- ggplot(data = NMDSall_data, aes(x = NMDS1, y = NMDS2)) + 
  geom_point(data = NMDSall_data, aes(color = group, 
                                      shape = factor(State)), size = 3, alpha = 0.5) +
  theme(axis.title = element_text(size = 10, face = "bold", color = "grey30"), 
        panel.background = element_blank(), panel.border = element_rect(fill = NA, colour = "grey30"), 
        legend.key = element_blank(), 
        legend.title = element_text(size = 10, face = "bold", color = "grey30"), 
        legend.text = element_text(size = 9, color = "grey30")) +
  labs(color = "Region") +
  stat_ellipse(aes(color = group), level = 0.95, type = "norm") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  scale_color_manual(name = "Ecoregion", values = c("#D55E00", "#009E73", "#0072B2")) +
  scale_fill_manual(name = "Ecoregion", values = c("#D55E00", "#009E73", "#0072B2")) +
  scale_shape_manual(name = "State", values = c(15, 16, 17, 18, 3)) +
  theme(legend.position = "bottom")

plot_nmds_all

ordiplot(NMDSalleco, display = "sites")
ordiellipse(NMDSalleco, groups = NMDS_all1$Region, conf = 0.95, label = T, kind = "sd",
            lwd = 2, col = c("blue","orange", "black"))

# Testing: Are the group means (centroids) different relative to the spread of the data?

envfit(NMDSalleco ~ NMDS_all1$Region, choices = c(1:5), permutations = 999, na.rm = TRUE)
pairwise.factorfit(NMDSalleco, NMDS_all1$Region)

# Environmental vectors all ecoregions

vec_all_eco <- envfit(NMDSalleco, # Ordination
                      env_all, # Environmental variables matrix
                      permutations = 999,
                      na.rm = T, # Removes points with NA in ordination scores or environmental variables
                      choices = c(1:2), # Axes to plotted
#                      tidy = T, # # Returns ggplot2 compatible scores
                      alpha = 0.05)


# Species dataframe

NMDSall_sp <- data.frame(NMDS1 = NMDSalleco$species[,1],
                         NMDS2 = NMDSalleco$species[,2])
NMDSall_sp <- cbind(NMDSall_sp, Species = rownames((NMDSall_sp)))
NMDSall_sp <- na.omit(NMDSall_sp)

# vectors dataframe

NMDSall_vec <- as.data.frame(scores(vec_all_eco, display = "vectors"))
NMDSall_vec <- cbind(NMDSall_vec, env.variables = rownames((NMDSall_vec)))
NMDSall_vec <- cbind(NMDSall_vec, pval = vec_all_eco$vectors$pvals)
NMDSall_vec <- subset(NMDSall_vec, pval <= 0.05)

plot_nmds_all_sp <- ggplot(data = NMDSall_sp, aes(x = NMDS1, y = NMDS2)) + 
  geom_point(data = NMDSall_sp, color = "gray50", size = 1, alpha = 0.8, shape = 3) +
  geom_text_repel(data = subset(NMDSall_sp, Species == c("BRAR", "BRTE", "TACA", "VEDU")),
                  aes(label = Species), size = 4) +
#  geom_point(data = subset(NMDSall_sp, Species != c("BRAR", "BRTE", "TACA", "VEDU")),
#             color = "black", shape = 0) +
  geom_point(data = subset(NMDSall_sp, Species == "BRAR"),
             color = "black", size = 2.5, alpha = 0.8, shape = 17) +
  geom_point(data = subset(NMDSall_sp, Species == "BRTE"),
             color = "black", size = 2.5, alpha = 0.8, shape = 17) +
  geom_point(data = subset(NMDSall_sp, Species == "TACA"),
             color = "black", size = 2.5, alpha = 0.8, shape = 17) +
  geom_point(data = subset(NMDSall_sp, Species == "VEDU"),
             color = "black", size = 2.5, alpha = 0.8, shape = 17) +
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

#NMDS Western Cordillera
#WC dataset
NMDS_wc<-subset(NMDS_all1, Region %in% c("Western Cordillera")) %>%
  select(-c(1:2))

NMDSwc<-metaMDS(NMDS_wc, distance="bray", k=5, trymax=9999, trace=TRUE,
                 wascores=TRUE, expand=TRUE, pc=TRUE, center=TRUE)

#environmental vectors
env_wc<-subset(env_all1, Region %in% c("Western Cordillera")) %>%
  select(-c(1))

env_vec_wc<-envfit(NMDSwc, env_wc, permutations=999, na.rm=TRUE)

#species dataframe
NMDSwc_sp<-data.frame(NMDS1=NMDSwc$species[,1],
                       NMDS2=NMDSwc$species[,2])
NMDSwc_sp<-cbind(NMDSwc_sp, Species=rownames((NMDSwc_sp)))
NMDSwc_sp<-na.omit(NMDSwc_sp)

#vectors dataframe
NMDSwc_vec<-as.data.frame(scores(env_vec_wc, display="vectors"))
NMDSwc_vec<-cbind(NMDSwc_vec, env.variables=rownames((NMDSwc_vec)))
NMDSwc_vec<-cbind(NMDSwc_vec, pval=env_vec_wc$vectors$pvals)
NMDSwc_vec<-subset(NMDSwc_vec, pval<=0.05)

#Colors
#red #D55E00 (WC), green #009E73 (PR), blue #0072B2 (CD)

plot_nmds_wc_sp<-ggplot(data=NMDSwc_sp, aes(x=NMDS1,y=NMDS2)) + 
  geom_point(data=NMDSwc_sp, color="#D55E00", size=1, alpha=0.8, shape=3) +
  geom_text_repel(data=subset(NMDSall_sp, Species=="BRAR"), aes(label=Species), size=4) +
  geom_text_repel(data=subset(NMDSall_sp, Species=="BRTE"), aes(label=Species), size=4) +
  geom_text_repel(data=subset(NMDSall_sp, Species=="TACA"), aes(label=Species), size=4) +
  geom_text_repel(data=subset(NMDSall_sp, Species=="VEDU"), aes(label=Species), size=4) +
  geom_point(data=subset(NMDSall_sp, Species=="BRAR"), color="black", size=2.5, alpha=0.8, shape=17) +
  geom_point(data=subset(NMDSall_sp, Species=="BRTE"), color="black", size=2.5, alpha=0.8, shape=17) +
  geom_point(data=subset(NMDSall_sp, Species=="TACA"), color="black", size=2.5, alpha=0.8, shape=17) +
  geom_point(data=subset(NMDSall_sp, Species=="VEDU"), color="black", size=2.5, alpha=0.8, shape=17) +
  theme(axis.title=element_text(size=10, face ="bold", colour="grey30"), 
        panel.background=element_blank(), panel.border=element_rect(fill=NA, colour="grey30"), 
        legend.key=element_blank(), 
        legend.title=element_text(size=10, face="bold", colour="grey30"), 
        legend.text=element_text(size=9, colour="grey30")) +
  geom_hline(yintercept=0, linetype="dashed", color="red") +
  geom_vline(xintercept=0, linetype="dashed", color="red") +
  geom_segment(data=NMDSwc_vec,
               aes(x=0, xend=NMDS1, y=0, yend=NMDS2),
               arrow=arrow(length=unit(0.25, "cm")), color="blue", lwd=0.3) +
  geom_text_repel(data=NMDSwc_vec, aes(x=NMDS1, y=NMDS2, label=env.variables),
                           cex=3, direction="both", segment.size=0.25) + 
  labs(title="(D) Western Cordillera")

plot_nmds_wc_sp

#NMDS Cold Deserts
#CD dataset
NMDS_cd<-subset(NMDS_all1, Region %in% c("Cold Deserts")) %>%
  select(-c(1:2))

NMDScd<-metaMDS(NMDS_cd, distance="bray", k=5, trymax=9999, trace=TRUE,
                wascores=TRUE, expand=TRUE, pc=TRUE, center=TRUE)

#environmental vectors
env_cd<-subset(env_all1, Region %in% c("Cold Deserts")) %>%
  select(-c(1))

env_vec_cd<-envfit(NMDScd, env_cd, permutations=999, na.rm=TRUE)

#species dataframe
NMDScd_sp<-data.frame(NMDS1=NMDScd$species[,1],
                      NMDS2=NMDScd$species[,2])
NMDScd_sp<-cbind(NMDScd_sp, Species=rownames((NMDScd_sp)))
NMDScd_sp<-na.omit(NMDScd_sp)

#vectors dataframe
NMDScd_vec<-as.data.frame(scores(env_vec_cd, display="vectors"))
NMDScd_vec<-cbind(NMDScd_vec, env.variables=rownames((NMDScd_vec)))
NMDScd_vec<-cbind(NMDScd_vec, pval=env_vec_cd$vectors$pvals)
NMDScd_vec<-subset(NMDScd_vec, pval<=0.05)

#Colors
#red #D55E00 (cd), green #009E73 (PR), blue #0072B2 (CD)

plot_nmds_cd_sp<-ggplot(data=NMDScd_sp, aes(x=NMDS1,y=NMDS2)) + 
  geom_point(data=NMDScd_sp, color="#0072B2", size=1, alpha=0.8, shape=3) +
  geom_text_repel(data=subset(NMDSall_sp, Species=="BRAR"), aes(label=Species), size=4) +
  geom_text_repel(data=subset(NMDSall_sp, Species=="BRTE"), aes(label=Species), size=4) +
  geom_text_repel(data=subset(NMDSall_sp, Species=="TACA"), aes(label=Species), size=4) +
  geom_text_repel(data=subset(NMDSall_sp, Species=="VEDU"), aes(label=Species), size=4) +
  geom_point(data=subset(NMDSall_sp, Species=="BRAR"), color="black", size=2.5, alpha=0.8, shape=17) +
  geom_point(data=subset(NMDSall_sp, Species=="BRTE"), color="black", size=2.5, alpha=0.8, shape=17) +
  geom_point(data=subset(NMDSall_sp, Species=="TACA"), color="black", size=2.5, alpha=0.8, shape=17) +
  geom_point(data=subset(NMDSall_sp, Species=="VEDU"), color="black", size=2.5, alpha=0.8, shape=17) +
  theme(axis.title=element_text(size=10, face ="bold", colour="grey30"), 
        panel.background=element_blank(), panel.border=element_rect(fill=NA, colour="grey30"), 
        legend.key=element_blank(), 
        legend.title=element_text(size=10, face="bold", colour="grey30"), 
        legend.text=element_text(size=9, colour="grey30")) +
  geom_hline(yintercept=0, linetype="dashed", color="red") +
  geom_vline(xintercept=0, linetype="dashed", color="red") +
  geom_segment(data=NMDScd_vec,
               aes(x=0, xend=NMDS1, y=0, yend=NMDS2),
               arrow=arrow(length=unit(0.25, "cm")), color="blue", lwd=0.3) +
  ggrepel::geom_text_repel(data=NMDScd_vec, aes(x=NMDS1, y=NMDS2, label=env.variables),
                           cex=3, direction="both", segment.size=0.25) + 
  labs(title="(B) Cold Deserts")

plot_nmds_cd_sp

#NMDS Prairies
#PR dataset
NMDS_pr<-subset(NMDS_all1, Region %in% c("West and South Central Semiarid Prairies")) %>%
  select(-c(1:2))

NMDSpr<-metaMDS(NMDS_pr, distance="bray", k=5, trymax=9999, trace=TRUE,
                wascores=TRUE, expand=TRUE, pc=TRUE, center=TRUE)

#environmental vectors
env_pr<-subset(env_all1, Region %in% c("West and South Central Semiarid Prairies")) %>%
  select(-c(1))

env_vec_pr<-envfit(NMDSpr, env_pr, permutations=999, na.rm=TRUE)

#species dataframe
NMDSpr_sp<-data.frame(NMDS1=NMDSpr$species[,1],
                      NMDS2=NMDSpr$species[,2])
NMDSpr_sp<-cbind(NMDSpr_sp, Species=rownames((NMDSpr_sp)))
NMDSpr_sp<-na.omit(NMDSpr_sp)

#vectors dataframe
NMDSpr_vec<-as.data.frame(scores(env_vec_pr, display="vectors"))
NMDSpr_vec<-cbind(NMDSpr_vec, env.variables=rownames((NMDSpr_vec)))
NMDSpr_vec<-cbind(NMDSpr_vec, pval=env_vec_pr$vectors$pvals)
NMDSpr_vec<-subset(NMDSpr_vec, pval<=0.05)

#Colors
#red #D55E00 (pr), green #009E73 (PR), blue #0072B2 (pr)

plot_nmds_pr_sp<-ggplot(data=NMDSpr_sp, aes(x=NMDS1,y=NMDS2)) + 
  geom_point(data=NMDSpr_sp, color="#009E73", size=1, alpha=0.8, shape=3) +
  geom_text_repel(data=subset(NMDSall_sp, Species=="BRAR"), aes(label=Species), size=4) +
  geom_text_repel(data=subset(NMDSall_sp, Species=="BRTE"), aes(label=Species), size=4) +
  geom_text_repel(data=subset(NMDSall_sp, Species=="TACA"), aes(label=Species), size=4) +
  geom_text_repel(data=subset(NMDSall_sp, Species=="VEDU"), aes(label=Species), size=4) +
  geom_point(data=subset(NMDSall_sp, Species=="BRAR"), color="black", size=2.5, alpha=0.8, shape=17) +
  geom_point(data=subset(NMDSall_sp, Species=="BRTE"), color="black", size=2.5, alpha=0.8, shape=17) +
  geom_point(data=subset(NMDSall_sp, Species=="TACA"), color="black", size=2.5, alpha=0.8, shape=17) +
  geom_point(data=subset(NMDSall_sp, Species=="VEDU"), color="black", size=2.5, alpha=0.8, shape=17) +
  theme(axis.title=element_text(size=10, face ="bold", colour="grey30"), 
        panel.background=element_blank(), panel.border=element_rect(fill=NA, colour="grey30"), 
        legend.key=element_blank(), 
        legend.title=element_text(size=10, face="bold", colour="grey30"), 
        legend.text=element_text(size=9, colour="grey30")) +
  geom_hline(yintercept=0, linetype="dashed", color="red") +
  geom_vline(xintercept=0, linetype="dashed", color="red") +
  geom_segment(data=NMDSpr_vec,
               aes(x=0, xend=NMDS1, y=0, yend=NMDS2),
               arrow=arrow(length=unit(0.25, "cm")), color="blue", lwd=0.3) +
  geom_text_repel(data=NMDSpr_vec, aes(x=NMDS1, y=NMDS2, label=env.variables),
                           cex=3, direction="both", segment.size=0.25) + 
  labs(title="(C) West and South Central Semiarid Prairies")

plot_nmds_pr_sp

plots<-list(plot_nmds_all_sp + rremove("xlab") + rremove("ylab"),
            plot_nmds_cd_sp + rremove("xlab") + rremove("ylab"),
            plot_nmds_pr_sp ,
            plot_nmds_wc_sp + rremove("xlab") + rremove("ylab"))

#pane
pane_sp<-ggarrange(plotlist=plots, 
                   ncol=2, nrow=2)

library(cowplot)
cowplot::plot_grid(plotlist=plots[1:4], nrow=2, align="hv")

#PERMANOVA
#PERMANOVA lets you statistically determine if the centroid of the cluster of samples for the group 1 differ from 
#the centroid of samples for the group 2, and so on. Note that PERMANOVA is not done on the output of a ordination
#technique but rather on the underlying distance matrices
#H0: the centroids of the groups, as defined in the space of the chosen resemblance measure, are equivalent for all groups
#H1: at least 1 centroid differs frome the others.
#H0: There are no differences in the species composition in samples form different groups or treatments". 

NMDS_all1$State <- as.factor(NMDS_all1$State)

#overall test
adonis2(NMDS_all~Region, data=NMDS_all1, permutations=999, method="bray", by=NULL)

dist <- vegdist(NMDS_all, method = "bray")

#betadisper tests homogeneity of dispersion among groups, multivariate analogue to Levene's test
dispersion_cover<-betadisper(dist, group=NMDS_all1$Region) 


permutest(dispersion_cover, pairwise=TRUE)  #permutest tests homogeneity of dispersion among groups

labs <- paste("Dimension", 1:4, "(", 
              round(100*dispersion_cover$eig / sum(dispersion_cover$eig), 2), "%)")

plot(dispersion_cover, hull=F, ellipse=T, main = "", pch = 15:17,
     xlab=labs[1], ylab=labs[2], label = F) ##sd ellipse

text(dispersion_cover)

post.hoc_cover<-pairwise.adonis(NMDS_all1[,3:644], NMDS_all1$Region,
                              sim.function="vegdist", sim.method="bray",
                              p.adjust.m="fdr", reduce=NULL, perm=999)


data(dune)
data(dune.env)

plot_nmds_all

plot_nmds_all1 <- plot_nmds_all +
  annotate("text", x = -1.5, y = -1.5, size=3, hjust = 0,
           label = "Overall PERMANOVA F = 15.7, p-value = 0.001\nPairwise PERMANOVA:\n - Western Cordillera vs West and South Central Semiarid Prairies p-value = 0.001\n - Western Cordillera vs Cold Deserts p-value = 0.001\n - West and South Central Semiarid Prairies vs Cold Deserts p-value = 0.001"
           )

#DCCA

#species dataframe

spe <- NMDS_all
spe_log <- log1p(spe)
env <- env_all

decorana (spe_log) # Check length of axis 1

CCA0 <- cca(spe ~ 1, data = env)
CCA1 <- cca(spe ~ ., data = env)
anova(CCA1, permutation = 999)

adjR2 <- RsquareAdj(CCA1)$adj.r.squared

ordiR2step(CCA0, scope = formula(CCA1), direction = "both",
           R2scope = adjR2, permutations = 999)

