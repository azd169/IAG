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
library(pairwiseAdonis)

#Import the master spreadsheet template
#from work computer
trial<-read.csv("C:\\Users\\adestef2\\Documents\\Andrea\\R Working Directory\\trial.csv", header = TRUE)
incidence<-read.csv("C:\\Users\\adestef2\\Documents\\Andrea\\R Working Directory\\incidence.csv", header = TRUE)

#from personal laptop
#trial<-read.csv("C:\\Users\\andre\\Documents\\R Working Directory\\trial.csv" ,header = TRUE)

#Read the same dataset stored in gitHub
#trial<-read.csv("https://raw.githubusercontent.com/azd169/postdoc/main/trial.csv?token=ALQ2BPFQRKQZBRYZ7GEDW73AUKHKQ",header=TRUE)

trial<-as_tibble(trial)

#Create a species dataset for diversity indices
diversity_trial<-select(trial, -c(1:48)) #Removing unnecessary columns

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
trial2=trial2 %>% relocate(rich, Shannon, Simpson, Inv_Simp, pielou, effective, .after=quality)

#Data
trial2.sub<-subset(trial2, treatment %in% c("ctrl") & collection_date %in% c("one_yr"))

#Kruskall-Wallis test

trial2.sub %>%
  group_by(quality) %>%
  get_summary_stats(rich, type="common")

kruskal_test(rich~quality, data=trial2.sub)
wilcox_test(rich~quality, p.adjust.method="bonferroni", data=trial2.sub)

ggboxplot(trial2.sub, x="quality", y="rich", 
          color="quality", palette=c("#00AFBB", "#E7B800", "#FC4E07"),
          order=c("No", "Low", "High"),
          ylab="N. of species", xlab="")

kruskal_test(rich~nat_cov, data=trial2.sub)
wilcox_test(rich~nat_cov, p.adjust.method="bonferroni", data=trial2.sub)

ggboxplot(trial2.sub, x="quality", y="nat_cov",
          color="quality", palette=c("#00AFBB", "#E7B800", "#FC4E07"),
          order=c("No", "Low", "High"),
          ylab="Native species percent cover", xlab="")
