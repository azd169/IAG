library(vegan)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(car)
library(ggfortify)
library(ggrepel)

#Import the master spreadsheet template
#from work computer
#trial<-read.csv("C:\\Users\\adestef2\\Documents\\Andrea\\R Working Directory\\trial.csv", header=TRUE)

#from personal laptop
trial<-read.csv("C:\\Users\\andre\\Documents\\R Working Directory\\trial.csv", header=TRUE)

#Read the same dataset stored in gitHub
#trial<-read.csv("https://raw.githubusercontent.com/azd169/postdoc/main/trial.csv?token=ALQ2BPFQRKQZBRYZ7GEDW73AUKHKQ",
                #header=TRUE)

trial<-as_tibble(trial)

#removing 1st variable X
trial<-trial %>% select(-c(1))

#Data
trial2.sub<-subset(trial, treatment %in% c("ctrl") & collection_date %in% c("one_yr")) %>%
  mutate(Region=recode_factor(Region,
                              "6.2_Western_Cordillera"="Western Cordillera",
                              "9.4_South_Central_Semiarid_Prairies"="West and South Central Semiarid Prairies",
                              "9.3_West_Central_Semiarid_Prairies"="West and South Central Semiarid Prairies",
                              "10.1_Cold_Deserts"="Cold Deserts"))
#all Ecoregions
all_eco<-trial2.sub %>% select(-c(1:33))

mod_all<-radfit(all_eco[1,], family=Gamma)
mod_all
plot(mod_all, main="All Ecoregions")

preempt_all<-rad.preempt(all_eco[1,], family=Gamma)
plot(preempt_all, main="All Ecoregions")

all_species_y<-c(preempt_all$y)
all_species_y<-as.data.frame(all_species_y)

all_species_y<-all_species_y %>%
  cbind(Species=rownames(all_species_y)) %>%
  as_tibble(all_species_y) %>%
  rename(Abundance=all_species_y) %>%
  mutate(Rank=1:10) %>%
  mutate(Species=recode_factor(Species,
                               "iag_Bromus.tectorum"="Bromus tectorum",
                               "ipf_Cardaria.draba"="Cardaria draba",
                               "iag_Bromus.japonicus"="Bromus japonicus",
                               "iag_Ventenata.dubia"="Ventenata dubia",
                               "iag_Taeniatherum.caput.medusae"="Taeniatherum caput-medusae",
                               "gen_Chrysothamnus.spp"="Chrysothamnus spp.",
                               "naf_Epilobium.brachycarpum"="Epilobium brachycarpum",
                               "iaf_Erodium.cicutarium"="Erodium cicutarium",
                               "naf_Descurainia.pinnata"="Descurainia pinnata",
                               "npg_Hordeum.jubatum"="Hordeum jubatum"))

#Preempt model coefficients
alpha_all<-as.numeric(preempt_all$coefficients)
J_all<-sum(all_species_y[,"Abundance"])
preempt_fun_all<-function(x) (J_all*alpha_all*(1-alpha_all)^(x-1))

plot_pre_all<-ggscatter(all_species_y, y="Abundance", x="Rank", title="All Ecoregions",
                        xlim=c(0, 10), ylim=c(0, 15)) +
  scale_x_continuous(n.breaks=10) +
  geom_function(fun=preempt_fun_all, color="red", size=.8, linetype="dashed") +
  geom_label_repel(aes(label=Species), size=3)

plot_pre_all

#Western Cordillera
west_cord<-trial2.sub %>% 
  subset(Region %in% c("Western Cordillera")) %>%        
  select(-c(1:33))

mod_wc<-radfit(west_cord[1,], family=Gamma)
mod_wc
plot(mod_wc, main="Western Cordillera")

preempt_wc<-rad.preempt(west_cord[1,], family=Gamma)
plot(preempt_wc, main="Western Cordillera")

wc_species_y<-c(preempt_wc$y)
wc_species_y<-as.data.frame(wc_species_y)

wc_species_y<-wc_species_y %>%
  cbind(Species=rownames(wc_species_y)) %>%
  as_tibble(wc_species_y) %>%
  rename(Abundance=wc_species_y) %>%
  mutate(Rank=1:10) %>%
  mutate(Species=recode_factor(Species,
                               "iag_Bromus.tectorum"="Bromus tectorum",
                               "ipf_Cardaria.draba"="Cardaria draba",
                               "iag_Bromus.japonicus"="Bromus japonicus",
                               "iag_Ventenata.dubia"="Ventenata dubia",
                               "iag_Taeniatherum.caput.medusae"="Taeniatherum caput-medusae",
                               "gen_Chrysothamnus.spp"="Chrysothamnus spp.",
                               "naf_Epilobium.brachycarpum"="Epilobium brachycarpum",
                               "iaf_Erodium.cicutarium"="Erodium cicutarium",
                               "naf_Descurainia.pinnata"="Descurainia pinnata",
                               "npg_Hordeum.jubatum"="Hordeum jubatum"))

#Preempt model coefficients
alpha_wc<-as.numeric(preempt_wc$coefficients)
J_wc<-sum(wc_species_y[,"Abundance"])
preempt_fun_wc<-function(x) (J_wc*alpha_wc*(1-alpha_wc)^(x-1))

plot_pre_wc<-ggscatter(wc_species_y, y="Abundance", x="Rank", title="Western Cordillera",
                        xlim=c(0, 10), ylim=c(0, 15)) +
  scale_x_continuous(n.breaks=10) +
  geom_function(fun=preempt_fun_wc, color="red", size=.8, linetype="dashed") +
  geom_label_repel(aes(label=Species), size=3)

plot_pre_wc

#Cold Deserts
cold_des<-trial2.sub %>% 
  subset(Region %in% c("Cold Deserts")) %>%        
  select(-c(1:33))

mod_cd<-radfit(cold_des[1,], family=Gamma)
mod_cd
plot(mod_cd, main="Cold Deserts")

preempt_cd<-rad.preempt(cold_des[1,], family=Gamma)
plot(preempt_cd, main="Cold Deserts")

cd_species_y<-c(preempt_cd$y)
cd_species_y<-as.data.frame(cd_species_y)

cd_species_y<-cd_species_y %>%
  cbind(Species=rownames(cd_species_y)) %>%
  as_tibble(cd_species_y) %>%
  rename(Abundance=cd_species_y) %>%
  mutate(Rank=1:4) %>%
  mutate(Species=recode_factor(Species,
                               "iag_Bromus.japonicus"="Bromus japonicus",
                               "iag_Ventenata.dubia"="Ventenata dubia",
                               "iag_Taeniatherum.caput.medusae"="Taeniatherum caput-medusae",
                               "ipg_Poa.bulbosa"="Poa bulbosa"
                               ))

#Preempt model coefficients
alpha_cd<-as.numeric(preempt_cd$coefficients)
J_cd<-sum(cd_species_y[,"Abundance"])
preempt_fun_cd<-function(x) (J_cd*alpha_cd*(1-alpha_cd)^(x-1))

plot_pre_cd<-ggscatter(cd_species_y, y="Abundance", x="Rank", title="Cold Deserts",
                       xlim=c(0, 4), ylim=c(0, 60)) +
  scale_x_continuous(n.breaks=4) +
  geom_function(fun=preempt_fun_cd, color="red", size=.8, linetype="dashed") +
  geom_label_repel(aes(label=Species), size=3)

plot_pre_cd

#Prairies
wsc_prairies<-trial2.sub %>% 
  subset(Region %in% c("West and South Central Semiarid Prairies")) %>%        
  select(-c(1:33))

mod_wscpr<-radfit(wsc_prairies[1,], family=Gamma)
mod_wscpr
plot(mod_wscpr, main="West and South Central Semiarid Prairies")

preempt_wscpr<-rad.preempt(wsc_prairies[1,], family=Gamma)
plot(preempt_wscpr, main="West and South Central Semiarid Prairies")

wscpr_species_y<-c(preempt_wscpr$y)
wscpr_species_y<-as.data.frame(wscpr_species_y)

wscpr_species_y<-wscpr_species_y %>%
  cbind(Species=rownames(wscpr_species_y)) %>%
  as_tibble(wscpr_species_y) %>%
  rename(Abundance=wscpr_species_y) %>%
  mutate(Rank=1:15) %>%
  mutate(Species=recode_factor(Species,
                               "iag_Bromus.japonicus"="Bromus japonicus",
                               "iag_Ventenata.dubia"="Ventenata dubia",
                               "iag_Bromus.tectorum"="Bromus tectorum",
                               "npg_Pascopyrum.smithii"="Pascopyrum smithii",
                               "npf_Symphyotrichum.ericoides"="Symphyotrichum ericoides",
                               "npf_Pediomelum.argophyllum"="Pediomelum argophyllum",
                               "ipf_Sphaeralcea.coccinea"="Sphaeralcea coccinea",
                               "ipf_Achillea.millefolium"="Achillea millefolium",
                               "ipf_Tragopogon.dubius"="Tragopogon dubius",
                               "gen_Erigeron.spp"="Erigeron spp.",
                               "gen_Bromus.spp"="Bromus spp.",
                               "iaf_Stellaria.media"="Stellaria media",
                               "iaf_Alyssum.desertorum"="Alyssum desertorum",
                               "gen_Arenaria.spp"="Arenaria spp.",
                               "iaf_Melilotus.indicus"="Melilotus indicus"
                               ))

#Preempt model coefficients
alpha_wscpr<-as.numeric(preempt_wscpr$coefficients)
J_wscpr<-sum(wscpr_species_y[,"Abundance"])
preempt_fun_wscpr<-function(x) (J_wscpr*alpha_wscpr*(1-alpha_wscpr)^(x-1))

plot_pre_wscpr<-ggscatter(wscpr_species_y, y="Abundance", x="Rank", title="West and South Central Semiarid Prairies",
                       xlim=c(0, 15), ylim=c(0, 35)) +
  scale_x_continuous(n.breaks=15) +
  geom_function(fun=preempt_fun_wscpr, color="red", size=.8, linetype="dashed") +
  geom_label_repel(aes(label=Species), size=3)

plot_pre_wscpr

pane_preempt<-ggarrange(plot_pre_all,
                        plot_pre_wc,
                        plot_pre_cd,
                        plot_pre_wscpr,
                        ncol=2,nrow=2,
                        legend="bottom", align="hv", common.legend=T)