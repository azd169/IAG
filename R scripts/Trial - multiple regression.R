library(lme4)
library(vegan)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(car)
library(ggfortify)
library(ggrepel)
library(ggsci)
library(lsmeans)
library(olsrr)
library(My.stepwise)
library(Metrics)

#Import the master spreadsheet template
#from work computer
#trial<-read.csv("C:\\Users\\adestef2\\Documents\\Andrea\\R Working Directory\\trial.csv", header=T)

#from personal laptop
trial<-read.csv("C:/Users/andre/OneDrive - LSU AgCenter/Documents/Andrea De Stefano/R working directory/trial.csv", header=T)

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

#Scatter plots
#Data
trial2.sub<-subset(trial2, treatment %in% c("ctrl") & collection_date %in% c("one_yr")) %>%
  mutate(Region=recode_factor(Region,
                              "6.2_Western_Cordillera"="Western Cordillera",
                              "9.4_South_Central_Semiarid_Prairies"="West and South Central Semiarid Prairies",
                              "9.3_West_Central_Semiarid_Prairies"="West and South Central Semiarid Prairies",
                              "10.1_Cold_Deserts"="Cold Deserts"))

#natives number
trial2.sub <- trial2.sub %>%
  mutate(native_inc=naf_inc+npf_inc+nag_inc+npg_inc+nps_inc, .after=rich)

#regression dataset
trial2.sub_reg<-trial2.sub %>%
  select(c("Elevation","Slope","MAP","MAT","T_min","T_max",
           "W_stor", "Texture", "Depth", "Silt", "Sand", "pH", "SOM", "EC", "BD", "Clay", "CEC", "CaCO3", "W_supp",
           "iag_cov", "ipg_cov", "iaf_cov", "ipf_cov", 
           "npg_cov","nps_cov", "naf_cov","nag_cov",
           "litter","bare_rock", "rich", "Shannon", "native_inc"))

#general models

mod_iag<-lm(iag_cov~.-iag_cov -rich -Shannon -native_inc -Texture, data=trial2.sub_reg)
summary(mod_iag)

mod_npg<-lm(npg_cov~.-npg_cov -rich -Shannon -native_inc -Texture, data=trial2.sub_reg)
summary(mod_npg)

mod_Shannon<-lm(Shannon~. -rich -Shannon -native_inc -Texture, data=trial2.sub_reg)
summary(mod_Shannon)

mod_rich<-lm(rich~. -rich -Shannon -native_inc -Texture, data=trial2.sub_reg)
summary(mod_rich)

mod_nat_inc<-lm(native_inc~. -rich -Shannon -native_inc -Texture, data=trial2.sub_reg)
summary(mod_nat_inc)

#Assumptions
par(mfrow = c(2, 2))

plot(mod_Shannon) #Shannon ok

plot(mod_rich) #Rich is non linear and heteroscedastic. transform
mod_rich_sqrt<-lm(sqrt(rich)~. -rich -Shannon -native_inc -Texture, data=trial2.sub_reg) #sqrt transformation
plot(mod_rich_sqrt) #sqrt rich ok

plot(mod_nat_inc) #nat_inc is non linear and heteroscedastic. transform
mod_nat_inc_sqrt<-lm(sqrt(native_inc)~. -rich -Shannon -native_inc -Texture, data=trial2.sub_reg) #sqrt transformation
plot(mod_nat_inc_sqrt) #nat_inc ok

plot(mod_npg) #npg is non linear and heteroscedastic. transform
mod_npg_sqrt<-lm(sqrt(npg_cov)~. -rich -Shannon -native_inc -Texture, data=trial2.sub_reg) #sqrt transformation
plot(mod_npg_sqrt) #sqrt rich ok

plot(mod_iag) #iag is non linear and heteroscedastic. transform
mod_iag_sqrt<-lm(sqrt(iag_cov)~. -rich -Shannon -native_inc -Texture, data=trial2.sub_reg) #sqrt transformation
plot(mod_iag_sqrt) #sqrt rich ok

#outliers
#Cook's distance and influential points

#Shannon
cooksd_Shannon<-cooks.distance(mod_Shannon)
plot(cooksd_Shannon, pch="*", cex=2, main="Influential Obs by Cooks distance") # plot cook's distance
abline(h = 4*mean(cooksd_Shannon, na.rm=T), col="red")  # add cutoff line
text(x=1:length(cooksd_Shannon)+1, y=cooksd_Shannon, labels=ifelse(cooksd_Shannon>4*mean(cooksd_Shannon, na.rm=T),
                                                                   names(cooksd_Shannon),""), col="red")  # add labels
influential_Shannon<-as.numeric(names(cooksd_Shannon)[(cooksd_Shannon > 4*mean(cooksd_Shannon, na.rm=T))])  # influential row numbers
trial2.sub_screen_Shannon<-trial2.sub[-influential_Shannon, ]

#richness
cooksd_rich<-cooks.distance(mod_rich_sqrt)
plot(cooksd_rich, pch="*", cex=2, main="Influential Obs by Cooks distance") # plot cook's distance
abline(h = 4*mean(cooksd_rich, na.rm=T), col="red")  # add cutoff line
text(x=1:length(cooksd_rich)+1, y=cooksd_rich, labels=ifelse(cooksd_rich>4*mean(cooksd_rich, na.rm=T),
                                                                   names(cooksd_rich),""), col="red")  # add labels
influential_rich<-as.numeric(names(cooksd_rich)[(cooksd_rich > 4*mean(cooksd_rich, na.rm=T))])  # influential row numbers
trial2.sub_screen_rich<-trial2.sub[-influential_rich, ]

#npg
cooksd_npg<-cooks.distance(mod_npg_sqrt)
plot(cooksd_npg, pch="*", cex=2, main="Influential Obs by Cooks distance") # plot cook's distance
abline(h = 4*mean(cooksd_npg, na.rm=T), col="red")  # add cutoff line
text(x=1:length(cooksd_npg)+1, y=cooksd_npg, labels=ifelse(cooksd_npg>4*mean(cooksd_npg, na.rm=T),
                                                             names(cooksd_npg),""), col="red")  # add labels
influential_npg<-as.numeric(names(cooksd_npg)[(cooksd_npg > 4*mean(cooksd_npg, na.rm=T))])  # influential row numbers
trial2.sub_screen_npg<-trial2.sub[-influential_npg, ]

#iag
cooksd_iag<-cooks.distance(mod_iag_sqrt)
plot(cooksd_iag, pch="*", cex=2, main="Influential Obs by Cooks distance") # plot cook's distance
abline(h = 4*mean(cooksd_iag, na.rm=T), col="red")  # add cutoff line
text(x=1:length(cooksd_iag)+1, y=cooksd_iag, labels=ifelse(cooksd_iag>4*mean(cooksd_iag, na.rm=T),
                                                           names(cooksd_iag),""), col="red")  # add labels
influential_iag<-as.numeric(names(cooksd_iag)[(cooksd_iag > 4*mean(cooksd_iag, na.rm=T))])  # influential row numbers
trial2.sub_screen_iag<-trial2.sub[-influential_iag, ]

#Natives number
cooksd_nat_inc<-cooks.distance(mod_nat_inc_sqrt)
plot(cooksd_nat_inc, pch="*", cex=2, main="Influential Obs by Cooks distance") # plot cook's distance
abline(h = 4*mean(cooksd_nat_inc, na.rm=T), col="red")  # add cutoff line
text(x=1:length(cooksd_nat_inc)+1, y=cooksd_nat_inc, labels=ifelse(cooksd_nat_inc>4*mean(cooksd_nat_inc, na.rm=T),
                                                                   names(cooksd_nat_inc),""), col="red")  # add labels
influential_nat_inc<-as.numeric(names(cooksd_nat_inc)[(cooksd_nat_inc > 4*mean(cooksd_nat_inc, na.rm=T))])  # influential row numbers
trial2.sub_screen_nat_inc<-trial2.sub[-influential_nat_inc, ]

#Regional datasets
#Shannon
trial2.sub_Shannon_cd<-subset(trial2.sub_screen_Shannon, Region %in% c("Cold Deserts")) 
trial2.sub_Shannon_wc<-subset(trial2.sub_screen_Shannon, Region %in% c("Western Cordillera"))
trial2.sub_Shannon_pr<-subset(trial2.sub_screen_Shannon, Region %in% c("West and South Central Semiarid Prairies"))

#richness
trial2.sub_rich_cd<-subset(trial2.sub_screen_rich, Region %in% c("Cold Deserts")) 
trial2.sub_rich_wc<-subset(trial2.sub_screen_rich, Region %in% c("Western Cordillera"))
trial2.sub_rich_pr<-subset(trial2.sub_screen_rich, Region %in% c("West and South Central Semiarid Prairies"))

#npg
trial2.sub_npg_cd<-subset(trial2.sub_screen_npg, Region %in% c("Cold Deserts")) 
trial2.sub_npg_wc<-subset(trial2.sub_screen_npg, Region %in% c("Western Cordillera"))
trial2.sub_npg_pr<-subset(trial2.sub_screen_npg, Region %in% c("West and South Central Semiarid Prairies"))

#iag
trial2.sub_iag_cd<-subset(trial2.sub_screen_iag, Region %in% c("Cold Deserts")) 
trial2.sub_iag_wc<-subset(trial2.sub_screen_iag, Region %in% c("Western Cordillera"))
trial2.sub_iag_pr<-subset(trial2.sub_screen_iag, Region %in% c("West and South Central Semiarid Prairies"))

#Natives number
trial2.sub_nat_inc_cd<-subset(trial2.sub_screen_nat_inc, Region %in% c("Cold Deserts")) 
trial2.sub_nat_inc_wc<-subset(trial2.sub_screen_nat_inc, Region %in% c("Western Cordillera"))
trial2.sub_nat_inc_pr<-subset(trial2.sub_screen_nat_inc, Region %in% c("West and South Central Semiarid Prairies"))

#Regression models
#Shannon Index
var_list<-c("Elevation","Slope","MAP","MAT","T_min","T_max",
           "W_stor", "Depth", "Silt", "Sand", "pH", "SOM", "EC", "BD", "Clay", "CEC", "CaCO3", "W_supp",
           "iag_cov", "ipg_cov", "iaf_cov", "ipf_cov", "ips_cov",
           "nag_cov", "npg_cov", "naf_cov", "npf_cov", "nps_cov",
           "litter","bare_rock")

My.stepwise.lm(Y="Shannon", variable.list=var_list, data=trial2.sub_screen_Shannon, sle=0.05, sls=0.05) #Overall
My.stepwise.lm(Y="Shannon", variable.list=var_list, data=trial2.sub_Shannon_cd, sle=0.05, sls=0.05) #Cold Deserts
My.stepwise.lm(Y="Shannon", variable.list=var_list, data=trial2.sub_Shannon_wc, sle=0.05, sls=0.05) #Western Cordillera
My.stepwise.lm(Y="Shannon", variable.list=var_list, data=trial2.sub_Shannon_pr, sle=0.05, sls=0.05) #Prairies

#Richness
My.stepwise.lm(Y="sqrt(rich)", variable.list=var_list, data=trial2.sub_screen_rich, sle=0.05, sls=0.05) #Overall
My.stepwise.lm(Y="sqrt(rich)", variable.list=var_list, data=trial2.sub_rich_cd, sle=0.05, sls=0.05) #Cold Deserts
My.stepwise.lm(Y="sqrt(rich)", variable.list=var_list, data=trial2.sub_rich_wc, sle=0.05, sls=0.05) #Western Cordillera

#addressing multicollinearity
rich_mod_wc<-lm(sqrt(rich) ~ CaCO3 + T_max + SOM + Silt + T_min + MAP + nag_cov + iaf_cov + litter + iag_cov + 
                     ipg_cov + npg_cov+ W_supp + Slope,
                   data=trial2.sub_rich_wc)

summary(rich_mod_wc)

My.stepwise.lm(Y="sqrt(rich)", variable.list=var_list, data=trial2.sub_rich_pr, sle=0.05, sls=0.05) #Prairies

#NPG
var_list1<-c("Elevation","Slope","MAP","MAT","T_min","T_max",
             "W_stor", "Depth", "Silt", "Sand", "pH", "SOM", "EC", "BD", "Clay", "CEC", "CaCO3", "W_supp",
             "iag_cov", "ipg_cov", "iaf_cov", "ipf_cov", "ips_cov",
             "nag_cov", "naf_cov", "npf_cov", "nps_cov",
             "litter","bare_rock")

My.stepwise.lm(Y="sqrt(npg_cov)", variable.list=var_list1, data=trial2.sub_screen_npg, sle=0.05, sls=0.05) #Overall
My.stepwise.lm(Y="sqrt(npg_cov)", variable.list=var_list1, data=trial2.sub_npg_cd, sle=0.05, sls=0.05) #Cold Deserts
My.stepwise.lm(Y="sqrt(npg_cov)", variable.list=var_list1, data=trial2.sub_npg_wc, sle=0.05, sls=0.05) #Western Cordillera
My.stepwise.lm(Y="sqrt(npg_cov)", variable.list=var_list1, data=trial2.sub_npg_pr, sle=0.05, sls=0.05) #Prairies

#native species number
My.stepwise.lm(Y="sqrt(nat_inc)", variable.list=var_list, data=trial2.sub_screen_nat_inc, sle=0.05, sls=0.05) #Overall
My.stepwise.lm(Y="sqrt(nat_inc)", variable.list=var_list, data=trial2.sub_nat_inc_cd, sle=0.05, sls=0.05) #Cold Deserts
My.stepwise.lm(Y="sqrt(nat_inc)", variable.list=var_list, data=trial2.sub_nat_inc_wc, sle=0.05, sls=0.05) #Western Cordillera
My.stepwise.lm(Y="sqrt(nat_inc)", variable.list=var_list, data=trial2.sub_nat_inc_pr, sle=0.05, sls=0.05) #Prairies

#IAG - PLOT TWIST!
var_list2<-c("Elevation","Slope","MAP","MAT","T_min","T_max",
            "W_stor", "Depth", "Silt", "Sand", "pH", "SOM", "EC", "BD", "Clay", "CEC", "CaCO3", "W_supp",
            "ipg_cov", "iaf_cov", "ipf_cov", "ips_cov",
            "nag_cov", "npg_cov", "naf_cov", "npf_cov", "nps_cov",
            "litter","bare_rock")

My.stepwise.lm(Y="sqrt(iag_cov)", variable.list=var_list2, data=trial2.sub_screen_iag, sle=0.05, sls=0.05) #Overall
My.stepwise.lm(Y="sqrt(iag_cov)", variable.list=var_list2, data=trial2.sub_iag_cd, sle=0.05, sls=0.05) #Cold Deserts
My.stepwise.lm(Y="sqrt(iag_cov)", variable.list=var_list2, data=trial2.sub_iag_wc, sle=0.05, sls=0.05) #Western Cordillera
My.stepwise.lm(Y="sqrt(iag_cov)", variable.list=var_list2, data=trial2.sub_iag_pr, sle=0.05, sls=0.05) #Prairies


