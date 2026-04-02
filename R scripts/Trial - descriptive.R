library(vegan)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(car)
library(ggfortify)
library(ggrepel)
library(ggsci)

#Import the master spreadsheet template
#from work computer
#trial<-read.csv("C:\\Users\\adestef2\\Documents\\Andrea\\R Working Directory\\trial.csv", header = TRUE)

#from personal laptop
trial<-read.csv("C:\\Users\\andre\\Documents\\R Working Directory\\trial.csv", header=T)

#Read the same dataset stored in gitHub
#trial<-read.csv("https://raw.githubusercontent.com/azd169/postdoc/main/trial.csv?token=ALQ2BPFQRKQZBRYZ7GEDW73AUKHKQ",header=TRUE)

trial<-trial %>% select(-c(1))
trial<-as_tibble(trial)

trial2.sub<-subset(trial, treatment %in% c("ctrl") & collection_date %in% c("one_yr")) %>%
  mutate(Region=recode_factor(Region,
                              "6.2_Western_Cordillera"="Western Cordillera",
                              "9.4_South_Central_Semiarid_Prairies"="West and South Central Semiarid Prairies",
                              "9.3_West_Central_Semiarid_Prairies"="West and South Central Semiarid Prairies",
                              "10.1_Cold_Deserts"="Cold Deserts"))

#sites by State
trial2.sub %>%
  group_by(State) %>%
  count(State)

#sites by Ecoregion
trial2.sub %>%
  group_by(Region) %>%
  count(Region)

#cover averages
trial2.sub %>%
  #group_by(State) %>%
  summarise(mean(iag_Bromus.japonicus),
            mean(iag_Bromus.tectorum),
            mean(iag_Ventenata.dubia),
            mean(iag_Taeniatherum.caput.medusae))

trial2.sub %>%
  group_by(Region) %>%
  summarise(mean(iag_Bromus.japonicus),
            mean(iag_Bromus.tectorum),
            mean(iag_Ventenata.dubia),
            mean(iag_Taeniatherum.caput.medusae))

mean(trial2.sub$iag_Bromus.japonicus)


env_summ_mean<-trial2.sub %>%
  group_by(Region) %>%
  summarise_at(c("Elevation", "Slope", "MAP", "MAT", "T_min", "T_max",
                 "pH", "Clay", "Sand", "SOM", "BD", "W_supp", "Silt", "CEC", "CaCO3", "EC",
                 "Lat", "Lon"), mean, na.rm = TRUE)

env_summ_min<-trial2.sub %>%
  group_by(Region) %>%
  summarise_at(c("Elevation", "Slope", "MAP", "MAT", "T_min", "T_max",
                 "pH", "Clay", "Sand", "SOC", "BD", "W_supp"), min, na.rm = TRUE)

env_summ_max<-trial2.sub %>%
  group_by(Region) %>%
  summarise_at(c("Elevation", "Slope", "MAP", "MAT", "T_min", "T_max",
                 "pH", "Clay", "Sand", "SOC", "BD", "W_supp"), max, na.rm = TRUE)

iag_cov<-trial2.sub %>%
  select(starts_with("iag_")) %>%
  mutate(iag_cov=rowSums(.))

#incidence data
iag_inc<-iag_cov %>%
  mutate(across(c(1:last_col()),~ifelse(.>0,1,0)))

regions<-trial2.sub %>%
  select(-c(1:6,8:last_col()))

iag_inc2<-cbind(regions, iag_inc)

iag_tot<-iag_inc2 %>%
  group_by(Region) %>%
  summarise_all(sum)

#count of obs units by region

ntot<-iag_inc2 %>%
  group_by(Region) %>%
  count(Region)

iag_tot1<-cbind(iag_tot, ntot)
            
#sites by State
trial2.sub %>%
  group_by(State) %>%
  count(State)            

iaf_cov<-trial2.sub %>%
  select(starts_with("iaf_"))

ipf_cov<-trial2.sub %>%
  select(starts_with("ipf_"))  

naf_cov<-trial2.sub %>%
  select(starts_with("naf_"))

npf_cov<-trial2.sub %>%
  select(starts_with("npf_")) 

iag_cov<-trial2.sub %>%
  select(starts_with("iag_"))

ipg_cov<-trial2.sub %>%
  select(starts_with("ipg_"))

nag_cov<-trial2.sub %>%
  select(starts_with("nag_"))

npg_cov<-trial2.sub %>%
  select(starts_with("npg_"))

ips_cov<-trial2.sub %>%
  select(starts_with("ips_"))

nps_cov<-trial2.sub %>%
  select(starts_with("nps_"))
