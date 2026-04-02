library(lme4)
library(vegan)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(car)
library(ggfortify)
library(ggrepel)
library(ggsci)
library(lsmeans)
library(GGally)

#Import the master spreadsheet template
#from work computer
#trial<-read.csv("C:\\Users\\adestef2\\Documents\\Andrea\\R Working Directory\\trial.csv", header = TRUE)

#from personal laptop
trial<-read.csv("C:\\Users\\andre\\Documents\\R Working Directory\\trial.csv" ,header = TRUE)

#Read the same dataset stored in gitHub
#trial<-read.csv("https://raw.githubusercontent.com/azd169/postdoc/main/trial.csv?token=ALQ2BPFQRKQZBRYZ7GEDW73AUKHKQ",header=TRUE)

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
diversity_trial<-select(trial, -c(1:33)) #Removing unnecessary columns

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

#Scatter plots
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

#only functional groups -datasets
trial2.sub_fg<-trial2.sub %>%
  select(c("iag_cov", "ipg_cov", "iaf_cov", "ipf_cov",
           "npg_cov", "naf_cov", "npf_cov", "nps_cov",
           "Region"))

trial2.sub_fg_cd<-subset(trial2.sub, Region %in% c("Cold Deserts")) %>%
  select(c("iag_cov", "ipg_cov", "iaf_cov", "ipf_cov",
           "npg_cov", "naf_cov", "npf_cov", "nps_cov"))

trial2.sub_fg_wc<-subset(trial2.sub, Region %in% c("Western Cordillera")) %>%
  select(c("iag_cov", "ipg_cov", "iaf_cov", "ipf_cov",
           "npg_cov", "naf_cov", "npf_cov", "nps_cov"))

trial2.sub_fg_pr<-subset(trial2.sub, Region %in% c("West and South Central Semiarid Prairies")) %>%
  select(c("iag_cov", "ipg_cov", "iaf_cov", "ipf_cov",
           "npg_cov", "naf_cov", "npf_cov", "nps_cov"))

#Linear correlations between iag and other functional groups
ggpairs(trial2.sub_fg, 
        columns=1:8,
        title="All Ecoregions",
        diag=list(continuous="bar"),
        lower=list(continuous=wrap("smooth", alpha = 0.3, size=0.5))) +
  theme(axis.line=element_line(color="black", size=0.5),
        panel.grid.major=element_blank())

ggpairs(trial2.sub_fg_cd, 
        columns=1:8,
        title="Cold Deserts",
        diag=list(continuous="bar"),
        lower=list(continuous=wrap("smooth", alpha = 0.3, size=0.5))) +
  theme(axis.line=element_line(color="black", size=0.5),
        panel.grid.major=element_blank())

ggpairs(trial2.sub_fg_wc, 
        columns=1:8,
        title="Western Cordillera",
        diag=list(continuous="bar"),
        lower=list(continuous=wrap("smooth", alpha = 0.3, size=0.5))) +
  theme(axis.line=element_line(color="black", size=0.5),
        panel.grid.major=element_blank())

ggpairs(trial2.sub_fg_pr, 
        columns=1:8,
        title="Prairies",
        diag=list(continuous="bar"),
        lower=list(continuous=wrap("smooth", alpha = 0.3, size=0.5))) +
  theme(axis.line=element_line(color="black", size=0.5),
        panel.grid.major=element_blank())

#Data transformation
#log
trial2.sub_fg_log<-trial2.sub_fg %>%
  mutate(iag_cov_log=log(iag_cov+1),
         ipg_cov_log=log(ipg_cov+1),
         iaf_cov_log=log(iaf_cov+1),
         ipf_cov_log=log(ipf_cov+1),
         npg_cov_log=log(npg_cov+1),
         naf_cov_log=log(naf_cov+1),
         npf_cov_log=log(npf_cov+1),
         nps_cov_log=log(nps_cov+1))

ggpairs(trial2.sub_fg_log, 
        columns=10:17,
        title="All Ecoregions",
        diag=list(continuous="bar"),
        lower=list(continuous=wrap("smooth", alpha = 0.3, size=0.5))) +
  theme(axis.line=element_line(color="black", size=0.5),
        panel.grid.major=element_blank())

#regression assumptions
npg_model<-lm(npg_cov~iag_cov, data=trial2.sub)
shannon_model<-lm(Shannon~iag_cov, data=trial2.sub)
rich_model<-lm(rich~iag_cov, data=trial2.sub)
nat_rich_model<-lm(nat_inc~iag_cov, data=trial2.sub)

shannon_model_full<-lm(Shannon~iag_cov+ipg_cov+iaf_cov+ipf_cov+npg_cov+nag_cov+naf_cov+npf_cov+nps_cov+
                         Elevation+Slope+MAT+MAP+T_min+T_max+SOC+BD+pH+Clay+Sand+W_supp, data=trial2.sub)
rich_model_full<-lm(rich~iag_cov+ipg_cov+iaf_cov+ipf_cov+npg_cov+nag_cov+naf_cov+npf_cov+nps_cov+
                         Elevation+Slope+MAT+MAP+T_min+T_max+SOC+BD+pH+Clay+Sand+W_supp, data=trial2.sub)
nat_rich_model_full<-lm(nat_inc~iag_cov+ipg_cov+iaf_cov+ipf_cov+npg_cov+nag_cov+naf_cov+npf_cov+nps_cov+
                      Elevation+Slope+MAT+MAP+T_min+T_max+SOC+BD+pH+Clay+Sand+W_supp, data=trial2.sub)
npg_model_full<-lm(npg_cov~iag_cov+ipg_cov+iaf_cov+ipf_cov+nag_cov+naf_cov+npf_cov+nps_cov+
                         Elevation+Slope+MAT+MAP+T_min+T_max+SOC+BD+pH+Clay+Sand+W_supp, data=trial2.sub)

#Linearity: Residuals vs fitted. Residuals will show no fitted pattern. The line should be approximately horizontal at zero
#Normality of residuals: QQ-plot. The points should fall approximately along this reference line
#Homogeneity of variance: Scale-location. Horizontal line with equally spread points. Solution: log/square root transformation of y
#Outliers and high leverage points: Residuals vs. leverage

autoplot(npg_model)
autoplot(shannon_model)
autoplot(rich_model)
autoplot(nat_rich_model)
autoplot(shannon_model_full)
autoplot(rich_model_full)
autoplot(nat_rich_model_full)
autoplot(npg_model_full)

npg_model_full_log<-lm(log(npg_cov+1)~iag_cov+ipg_cov+iaf_cov+ipf_cov+nag_cov+naf_cov+npf_cov+nps_cov+
                     Elevation+Slope+MAT+MAP+T_min+T_max+SOC+BD+pH+Clay+Sand+W_supp, data=trial2.sub)

npg_model_full_sqrt<-lm(sqrt(npg_cov)~iag_cov+ipg_cov+iaf_cov+ipf_cov+nag_cov+naf_cov+npf_cov+nps_cov+
                         Elevation+Slope+MAT+MAP+T_min+T_max+SOC+BD+pH+Clay+Sand+W_supp, data=trial2.sub)

autoplot(npg_model_full_log)
autoplot(npg_model_full_sqrt)