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
library(geosphere)

#Import the master spreadsheet template
#from work computer
trial<-read.csv("C:\\Users\\adestef2\\Documents\\Andrea\\R Working Directory\\trial.csv", header = TRUE)

#from personal laptop
#trial<-read.csv("C:\\Users\\andre\\Documents\\R Working Directory\\trial.csv" ,header = TRUE)

#Read the same dataset stored in gitHub
#trial<-read.csv("https://raw.githubusercontent.com/azd169/postdoc/main/trial.csv?token=ALQ2BPFQRKQZBRYZ7GEDW73AUKHKQ",header=TRUE)

trial<-as_tibble(trial)

#Create a species dataset for diversity indices
diversity_trial<-select(trial, -c(1:43)) #Removing unnecessary columns

#incidence data
incidence<-trial %>%
  subset(treatment %in% c("ctrl") & collection_date %in% c("one_yr")) %>%
  select(-c(1:25,27:43)) %>%
  mutate(across(c(2:385),~ifelse(.>0,1,0)))

NMDS_incidence<-incidence[order(incidence$quality),] #order by quality
rownames(NMDS_incidence) <- 1:nrow(incidence) #re-indexing rows
NMDS1_incidence<-select(NMDS_incidence,-c(1))

#diversity indices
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

#NMDS environmental vectors
env2020<-subset(trial2, treatment %in% c("ctrl") & collection_date %in% c("one_yr"))
env2020<-select(env2020,-c(1:4,19:26,48:last_col()))

#NMDS
set.seed(12345)

#Screeplot
n = 8
stress <- vector(length = n)
for (i in 1:n)
  stress[i] <- metaMDS(NMDS1_incidence,trymax=100,k=i)$stress

names(stress) <- paste0(1:n, "Dim")
par(mar=c(5,5,2,2),cex=0.8,las=2)
plot(stress,ylab="Stress",xlab ="Dimensions",
     ylim=c(0,0.30),main='Stress vs. Dimensions',las=0)
abline(h=0.1,col="red",lwd=1,lty=3)
lines(stress)

NMDS2020_incidence<-metaMDS(NMDS1_incidence,distance="bray",k=6,trymax=100,trace=TRUE,
                  wascores=TRUE,expand=TRUE,pc=TRUE,center=TRUE)

colnames(NMDS1_incidence)<-make.cepnames(colnames(NMDS1_incidence))

NMDS_data_incidence<-data.frame(NMDS1=NMDS2020_incidence$points[,1],
                                NMDS2=NMDS2020_incidence$points[,2],group=NMDS_incidence$quality)


stressplot(NMDS2020_incidence)

env<-envfit(NMDS2020_incidence, env2020, permutations=999, na.rm=TRUE)
env.scores<-as.data.frame(scores(env, "vectors"))
env.scores.topo<-env.scores %>% slice(c(2:4))
env.scores.soil<-env.scores %>% slice(c(8,9,12:14))
env.scores.div<-env.scores %>% slice(c(15,19))
env.scores.veg<-env.scores %>% slice(c(22,24,27))

mult<-2

plot_nmds_topo_inc<-ggplot(data=NMDS_data_incidence, aes(x=NMDS1,y=NMDS2)) + 
  geom_point(data=NMDS_data_incidence, aes(colour=group), size=3, alpha=0.5) +
  theme(axis.title=element_text(size=10, face ="bold", colour="grey30"), 
        panel.background=element_blank(), panel.border=element_rect(fill=NA, colour="grey30"), 
        legend.key=element_blank(), 
        legend.title=element_text(size=10, face="bold", colour="grey30"), 
        legend.text=element_text(size=9, colour="grey30")) +
  labs(colour = "Site") +
  stat_ellipse(aes(colour=group)) +
  geom_hline(yintercept=0, linetype="dashed", color="grey40") +
  geom_vline(xintercept=0, linetype="dashed", color="grey40") +
  geom_segment(data=env.scores.topo,
               aes(x= 0, xend=mult*NMDS1, y=0, yend=mult*NMDS2),
               arrow=arrow(length=unit(0.25,"cm")), color="black", size=1, alpha=0.8) +
  geom_text_repel(data=env.scores.topo, aes(x=NMDS1, y=NMDS2), label=row.names(env.scores.topo),
                  colour="grey30", fontface="bold")

plot_nmds_topo_inc

plot_nmds_soil_inc<-ggplot(data=NMDS_data_incidence, aes(x=NMDS1,y=NMDS2)) + 
  geom_point(data=NMDS_data_incidence, aes(colour=group), size=3, alpha=0.5) +
  theme(axis.title=element_text(size=10, face ="bold", colour="grey30"), 
        panel.background=element_blank(), panel.border=element_rect(fill=NA, colour="grey30"), 
        legend.key=element_blank(), 
        legend.title=element_text(size=10, face="bold", colour="grey30"), 
        legend.text=element_text(size=9, colour="grey30")) +
  labs(colour = "Site") +
  stat_ellipse(aes(colour=group)) +
  geom_hline(yintercept=0, linetype="dashed", color="grey40") +
  geom_vline(xintercept=0, linetype="dashed", color="grey40") +
  geom_segment(data=env.scores.soil,
               aes(x= 0, xend=mult*NMDS1, y=0, yend=mult*NMDS2),
               arrow=arrow(length=unit(0.25,"cm")), color="black", size=1, alpha=0.8) +
  geom_text_repel(data=env.scores.soil, aes(x=NMDS1, y=NMDS2), label=row.names(env.scores.soil),
                  colour="grey30", fontface="bold")

plot_nmds_soil_inc

plot_nmds_div_inc<-ggplot(data=NMDS_data_incidence, aes(x=NMDS1,y=NMDS2)) + 
  geom_point(data=NMDS_data_incidence, aes(colour=group), size=3, alpha=0.5) +
  theme(axis.title=element_text(size=10, face ="bold", colour="grey30"), 
        panel.background=element_blank(), panel.border=element_rect(fill=NA, colour="grey30"), 
        legend.key=element_blank(), 
        legend.title=element_text(size=10, face="bold", colour="grey30"), 
        legend.text=element_text(size=9, colour="grey30")) +
  labs(colour = "Site") +
  stat_ellipse(aes(colour=group)) +
  geom_hline(yintercept=0, linetype="dashed", color="grey40") +
  geom_vline(xintercept=0, linetype="dashed", color="grey40") +
  geom_segment(data=env.scores.div,
               aes(x= 0, xend=mult*NMDS1, y=0, yend=mult*NMDS2),
               arrow=arrow(length=unit(0.25,"cm")), color="black", size=1, alpha=0.8) +
  geom_text_repel(data=env.scores.div, aes(x=NMDS1, y=NMDS2), label=row.names(env.scores.div),
                  colour="grey30", fontface="bold")

plot_nmds_div_inc

plot_nmds_veg_inc<-ggplot(data=NMDS_data_incidence, aes(x=NMDS1,y=NMDS2)) + 
  geom_point(data=NMDS_data_incidence, aes(colour=group), size=3, alpha=0.5) +
  theme(axis.title=element_text(size=10, face ="bold", colour="grey30"), 
        panel.background=element_blank(), panel.border=element_rect(fill=NA, colour="grey30"), 
        legend.key=element_blank(), 
        legend.title=element_text(size=10, face="bold", colour="grey30"), 
        legend.text=element_text(size=9, colour="grey30")) +
  labs(colour = "Site") +
  stat_ellipse(aes(colour=group)) +
  geom_hline(yintercept=0, linetype="dashed", color="grey40") +
  geom_vline(xintercept=0, linetype="dashed", color="grey40") +
  geom_segment(data=env.scores.veg,
               aes(x= 0, xend=mult*NMDS1, y=0, yend=mult*NMDS2),
               arrow=arrow(length=unit(0.25,"cm")), color="black", size=1, alpha=0.8) +
  geom_text_repel(data=env.scores.veg, aes(x=NMDS1, y=NMDS2), label=row.names(env.scores.veg),
                  colour="grey30", fontface="bold")

plot_nmds_veg_inc

#NMDS introduced annual grasses and environmental vectors


#PERMANOVA
#PERMANOVA lets you statistically determine if the centroid of the cluster of samples for the group 1 differ from 
#the centroid of samples for the group 2, and so on. Note that PERMANOVA is not done on the output of a ordination
#technique but rather on the underlying distance matrices
#H0: the centroids of the groups, as defined in the space of the chosen resemblance measure, are equivalent for all groups
#H1: at least 1 centroid differs frome the others.
#H0: There are no differences in the species composition in samples form different groups or treatments". 

NMDS1.dist_inc<-vegdist(NMDS1_incidence, method="bray")

#default test by terms
NMDS1.div_inc<-adonis2(NMDS1_incidence~quality, data=NMDS_incidence, method="bray",
                   permutations=999)

#overall test
adonis2(NMDS1_incidence~quality, data=NMDS_incidence, method="bray", permutations=999, by=NULL)


#betadisper tests homogeneity of dispersion among groups, multivariate analogue to Levene's test
dispersion_inc<-betadisper(NMDS1.dist_inc, group=NMDS_incidence$quality) 
permutest(dispersion_inc, pairwise=TRUE)  #permutest tests homogeneity of dispersion among groups
plot(dispersion_inc, hull=FALSE, ellipse=TRUE) ##sd ellipse


post.hoc_inc<-pairwise.adonis(NMDS_incidence[,2:385], NMDS_incidence$quality,
                          sim.function = 'vegdist', sim.method = 'bray',
                          p.adjust.m ='fdr',reduce=NULL,perm=999)

#Mantel test
#topographic dataset
env.topo<-select(env2020,-c(4,5,7:last_col()))
env.clim<-select(env2020, -c(1:3,6:last_col()))
env.soil<-select(env2020, -c(1:6,15:last_col()))

dist.topo<-distm(env.topo, fun = distHaversine)
dist.clim<-dist(env.clim, method="euclidean")
dist.soil<-dist(env.soil, method="euclidean")

incidence_topo=mantel(NMDS1.dist_inc, dist.topo, method="spearman", permutations=999, na.rm=TRUE)
incidence_clim<-mantel(NMDS1.dist_inc, dist.clim, method="spearman", permutations=999, na.rm=TRUE)
incidence_soil<-mantel(NMDS1.dist_inc, dist.soil, method="spearman", permutations=999, na.rm=TRUE)

inc.vec<-as.vector(NMDS1.dist_inc)
soil.vec<-as.vector(dist.soil)
clim.vec<-as.vector(dist.clim)

sc_data<-data.frame(inc.vec, soil.vec, clim.vec)

plot(clim.vec, inc.vec)
