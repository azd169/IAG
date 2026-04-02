library(aomisc)
library(lme4)
library(vegan)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(car)
library(lmerTest)
library(onewaytests)
library(FSA)
library(rcompanion)
library(Hmisc)
library(corrplot)
library(nlme)
library(multcompView)
library(emmeans)
library(devtools)
library(ggfortify)
library(ggrepel)
library(ggsci)
library(readxl)
library(MASS)

install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis") #Install pairwiseAdonis from git

library(pairwiseAdonis)

#Import the master spreadsheet template
#from work computer
trial<-read.csv("C:\\Users\\adestef2\\Documents\\Andrea\\R Working Directory\\trial.csv",header = TRUE)

#from personal laptop
trial<-read.csv("C:\\Users\\andre\\Documents\\R Working Directory\\trial.csv",header = TRUE)

#Read the same dataset stored in gitHub
#trial<-read.csv("https://raw.githubusercontent.com/azd169/postdoc/main/trial.csv?token=ALQ2BPFQRKQZBRYZ7GEDW73AUKHKQ",header=TRUE)

trial<-as_tibble(trial)

#Create a species dataset for diversity indices
diversity_trial<-select(trial,-c(1:51)) #Removing unnecessary columns

shannon<-diversity(diversity_trial,index = "shannon") #Shannon index 
simpson<-diversity(diversity_trial,"simpson") #Simpson index
invsimp<-diversity(diversity_trial,"inv") # Inverse Simpson index

shannon<-as_tibble(shannon)
simpson<-as_tibble(simpson)
invsimp<-as_tibble(invsimp)

shannon<-rename(shannon,Shannon=value)
simpson<-rename(simpson,Simpson=value)
invsimp<-rename(invsimp,Inv_Simp=value)

div_ind<-bind_cols(c(shannon,simpson,invsimp))

trial2<-bind_cols(trial,div_ind)
trial2<-trial2 %>%
  relocate(Shannon, Simpson, Inv_Simp, .after=rich)

#Scatter plots
#Data
trial2.sub<-subset(trial2, treatment %in% c("ctrl") & collection_date %in% c("one_yr") & vegmethod %in% c("quadrat"))

#Shannon
sh_mod<-lm(Shannon~annualg_cov, data=trial2.sub)

cooksd_sh<-cooks.distance(sh_mod)

sample_size <- nrow(trial2.sub)
plot(cooksd_sh, pch="*", cex=2, main="Influential Obs by Cooks distance")  # plot cook's distance
abline(h = 4/sample_size, col="red")  # add cutoff line
text(x=1:length(cooksd_sh)+1, y=cooksd_sh, labels=ifelse(cooksd_sh>4/sample_size, names(cooksd_sh),""), col="red")  # add labels

influential_sh<-as.numeric(names(cooksd_sh)[(cooksd_sh > (4/sample_size))])
trial2.sub_screen_sh<-trial2.sub[-influential_sh, ]

shan_agcov<-ggscatter(trial2.sub_screen_sh, x="annualg_cov",y="Shannon",add="reg.line", color="state", shape="state",
                     add.params=list(color="blue", fill="lightgray"),
                     conf.int=T, conf.int.level=0.95,
                     xlab="Introduced annual graminoid cover (%)", 
                     ylab="Shannon index") +
  stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~")),
           label.x=5, label.y=3, p.accuracy = 0.001, r.accuracy = 0.01) +
  stat_regline_equation(label.x=5, label.y=3.1)


#Native perennial grasses coverage
npg_mod<-lm(pereng_cov~annualg_cov, data=trial2.sub)

cooksd_npg<-cooks.distance(npg_mod)

sample_size <- nrow(trial2.sub)
plot(cooksd_npg, pch="*", cex=2, main="Influential Obs by Cooks distance")  # plot cook's distance
abline(h = 4/sample_size, col="red")  # add cutoff line
text(x=1:length(cooksd_npg)+1, y=cooksd_npg, labels=ifelse(cooksd_npg>4/sample_size, names(cooksd_npg),""), col="red")  # add labels

influential_npg<-as.numeric(names(cooksd_npg)[(cooksd_npg > (4/sample_size))])
trial2.sub_screen_npg<-trial2.sub[-influential_npg, ]

pg_ag_cov<-ggscatter(trial2.sub_screen_npg, x="annualg_cov",y="pereng_cov",add="reg.line", color="state", shape="state",
                    add.params=list(color="blue", fill="lightgray"),
                    conf.int=T, conf.int.level=0.95,
                    xlab="Introduced annual gramninoid cover (%)", 
                    ylab="Native perennial graminoid cover (%)") +
  stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~")),
           label.x=5, label.y=65, p.accuracy = 0.001, r.accuracy = 0.01) +
  stat_regline_equation(label.x=5, label.y=67)

#richness
rich_mod<-lm(rich~annualg_cov, data=trial2.sub)

cooksd_rich<-cooks.distance(rich_mod)

sample_size <- nrow(trial2.sub)
plot(cooksd_rich, pch="*", cex=2, main="Influential Obs by Cooks distance")  # plot cook's distance
abline(h = 4/sample_size, col="red")  # add cutoff line
text(x=1:length(cooksd_rich)+1, y=cooksd_rich, labels=ifelse(cooksd_rich>4/sample_size, names(cooksd_rich),""), col="red")  # add labels

influential_rich<-as.numeric(names(cooksd_rich)[(cooksd_rich > (4/sample_size))])
trial2.sub_screen_rich<-trial2.sub[-influential_rich, ]

rich_ag_cov<-ggscatter(trial2.sub_screen_rich, x="annualg_cov",y="rich",add="reg.line", color="state", shape="state",
                     add.params=list(color="blue", fill="lightgray"),
                     conf.int=T, conf.int.level=0.95,
                     xlab="Introduced annual graminoid cover (%)", 
                     ylab="N. of species") +
  stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~")),
           label.x=5, label.y=25, p.accuracy = 0.001, r.accuracy = 0.01) +
  stat_regline_equation(label.x=5, label.y=26)

#shrubs
shrub_cov<-ggscatter(trial2.sub, x="annualg_cov",y="shrubs",add="reg.line",
                     add.params=list(color="blue", fill="lightgray"),
                     conf.int=T, conf.int.level=0.95,
                     xlab="Introduced annual graminoid cover (%)", 
                     ylab="Native shrub cover (%)") +
  stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~")),
           label.x=5, label.y=45, p.accuracy = 0.001, r.accuracy = 0.01) +
  stat_regline_equation(label.x=5, label.y=47)

#native perennial forbs
npf_cov<-ggscatter(trial2.sub, x="annualg_cov",y="npf_cov",add="reg.line",
                     add.params=list(color="blue", fill="lightgray"),
                     conf.int=T, conf.int.level=0.95,
                     xlab="Introduced annual gramninoid cover (%)", 
                     ylab="Native shrub cover (%)") +
  stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~")),
           label.x=5, label.y=45, p.accuracy = 0.001, r.accuracy = 0.01) +
  stat_regline_equation(label.x=5, label.y=47)


#ANOVA
#assumptions
ggqqplot(trial2.sub, "rich", facet.by = "quality")
model_rich<-lm(rich~quality, data=trial2.sub)
plot(model_rich, 1)
shapiro_test(residuals(model_rich))
levene_test(rich~quality, data=trial2.sub)
hist(trial2.sub$rich)

library(moments)
skewness(trial2.sub$rich)
trial2.sub$rich_log<-log(trial2.sub$rich)
hist(trial2.sub$rich_log)
levene_test(rich_log~quality, data=trial2.sub)

skewness(trial2.sub$Shannon)
hist(trial2.sub$Shannon)
trial2.sub$rich_log<-log(trial2.sub$rich)
hist(trial2.sub$rich_log)
levene_test(Shannon~quality, data=trial2.sub)

skewness(trial2.sub$pereng_cov)
hist(trial2.sub$pereng_cov)
trial2.sub$rich_log<-log(trial2.sub$rich)
hist(trial2.sub$rich_log)
levene_test(pereng_cov~quality, data=trial2.sub)
trial2.sub$perengc_log<-log(trial2.sub$pereng_cov)
hist(trial2.sub$perengc_log)

Out_rich<-trial2.sub %>%
  group_by(quality, state) %>%
  identify_outliers(rich)

#anova rich
chk_rich_aov<-anova_test(data=trial2.sub, dv=rich, between=c(quality,state), type=3)

trial2.sub<-as.data.frame(trial2.sub)
trial2.sub %>%
  group_by(state) %>%
  anova_test(rich~quality)

chk_rich_tuk<-trial2.sub %>%
  tukey_hsd(rich~quality) %>%
  add_xy_position(x="quality")

chk_rich_tuk<-chk_rich_tuk %>% add_xy_position(x="quality")

ggboxplot(trial2.sub, x="quality", y ="rich", color="quality",
          xlab=F,
          ylab="N. of species",
          legend="bottom") +
  #guides(color=guide_legend("Quality"),shape=guide_legend("Quality")) +
  #scale_color_manual(labels=c("Quadrats", "LPI canopy", "LPI basal"),
  #                   values=c("#D55E00", "#117733", "#0072B2")) +
  font("ylab", size=12) +
  font("y.text", size = 10) +
  stat_pvalue_manual(chk_rich_tuk, hide.ns=T) +
  rremove("x.text")

rich_summary<-trial2.sub %>%
  group_by(state,quality) %>%
  dplyr::summarize(rich_mean = mean(rich),   
            rich_se = sd(rich)/sqrt(n()),
            n_samples = n())

#anova shannon
chk_Shannon_aov<-anova_test(data=trial2.sub, dv=Shannon, between=c(quality,state), type=3)

trial2.sub<-as.data.frame(trial2.sub)
trial2.sub %>%
  group_by(state) %>%
  anova_test(Shannon~quality)

chk_Shannon_tuk<-trial2.sub %>%
  tukey_hsd(Shannon~quality) %>%
  add_xy_position(x="quality")

ggboxplot(trial2.sub, x="quality", y ="Shannon", color="quality",
          xlab=F,
          ylab="N. of species",
          legend="bottom") +
  #guides(color=guide_legend("Quality"),shape=guide_legend("Quality")) +
  #scale_color_manual(labels=c("Quadrats", "LPI canopy", "LPI basal"),
  #                   values=c("#D55E00", "#117733", "#0072B2")) +
  font("ylab", size=12) +
  font("y.text", size = 10) +
  stat_pvalue_manual(chk_Shannon_tuk, hide.ns=T) +
  rremove("x.text")

Shannon_summary<-trial2.sub %>%
  group_by(state,quality) %>%
  dplyr::summarize(Shannon_mean = mean(Shannon),   
                   Shannon_se = sd(Shannon)/sqrt(n()),
                   n_samples = n())

#anova native perennial grasses on check
chk_pereng_cov_aov<-anova_test(data=trial2.sub, dv=pereng_cov, between=c(quality,state), type=3)

trial2.sub<-as.data.frame(trial2.sub)
trial2.sub %>%
  group_by(state) %>%
  anova_test(pereng_cov~quality)

chk_pereng_cov_tuk<-trial2.sub %>%
  tukey_hsd(pereng_cov~quality) %>%
  add_xy_position(x="quality")

ggboxplot(trial2.sub, x="quality", y ="pereng_cov", color="quality",
          xlab=F,
          ylab="N. of species",
          legend="bottom") +
  #guides(color=guide_legend("Quality"),shape=guide_legend("Quality")) +
  #scale_color_manual(labels=c("Quadrats", "LPI canopy", "LPI basal"),
  #                   values=c("#D55E00", "#117733", "#0072B2")) +
  font("ylab", size=12) +
  font("y.text", size = 10) +
  stat_pvalue_manual(chk_pereng_cov_tuk, hide.ns=T) +
  rremove("x.text")

pereng_cov_summary<-trial2.sub %>%
  group_by(state,quality) %>%
  dplyr::summarize(pereng_cov_mean = mean(pereng_cov),   
                   pereng_cov_se = sd(pereng_cov)/sqrt(n()),
                   n_samples = n())

#anova shrubs on check
chk_shrubs_aov1<-anova_test(data=trial2.sub, dv=shrubs, between=c(quality), type=1)
chk_shrubs_aov2<-anova_test(data=trial2.sub, dv=shrubs, between=c(quality), type=2)
chk_shrubs_aov3<-anova_test(data=trial2.sub, dv=shrubs, between=c(quality), type=3)

get_anova_table(chk_npg_aov)

chk_shrubs_tuk<-trial2.sub %>%
  tukey_hsd(shrubs~quality)

table(trial2.sub$quality)

chk_shrubs_tuk<-chk_shrubs_tuk %>% add_xy_position(x="quality")

ggboxplot(trial2.sub, x="quality", y ="shrubs", color="quality",
          xlab=F,
          ylab="Native shrub cover (%)",
          legend="bottom") +
  #guides(color=guide_legend("Quality"),shape=guide_legend("Quality")) +
  #scale_color_manual(labels=c("Quadrats", "LPI canopy", "LPI basal"),
  #                   values=c("#D55E00", "#117733", "#0072B2")) +
  font("ylab", size=12) +
  font("y.text", size = 10) +
  stat_pvalue_manual(chk_npg_tuk, hide.ns=T) +
  rremove("x.text")

#NMDS data set
#Removing unnecessary columns
#and leaving species, collection date, and treatments
set.seed(12345)
trialNMDS<-subset(trial2, treatment %in% c("ctrl") & collection_date %in% c("one_yr") & vegmethod %in% c("quadrat"))

env2020<-subset(trial2, treatment %in% c("ctrl") & collection_date %in% c("one_yr") & vegmethod %in% c("quadrat"))

trialNMDS<-select(trialNMDS,-c(1:31,33:55)) 
trialNMDS

env2020<-select(env2020,-c(1:4,18:32,54:last_col()))

NMDS<-trialNMDS[order(trialNMDS$quality),] #order by quality

rownames(NMDS) <- 1:nrow(NMDS) #re-indexing rows

NMDS1<-select(NMDS,-c(1))

#Screeplot
n = 8
stress <- vector(length = n)
for (i in 1:n)
  stress[i] <- metaMDS(NMDS1,trymax=100,k=i)$stress

names(stress) <- paste0(1:n, "Dim")
par(mar=c(5,5,2,2),cex=0.8,las=2)
plot(stress,ylab="Stress",xlab ="Dimensions",
     ylim=c(0,0.30),main='Stress vs. Dimensions',las=0)
abline(h=0.1,col="red",lwd=1,lty=3)
lines(stress)

NMDS2020<-metaMDS(NMDS1,distance="bray",k=7,trymax=100,trace=TRUE,
                  wascores=TRUE,expand=TRUE,pc=TRUE,center=TRUE)

colnames(NMDS1)<-make.cepnames(colnames(NMDS1))

sppwant <- c("Bromjapo", "Bromtect", "Taenmedu", "Ventdubi")
sel <- names(NMDS1) %in% sppwant

vec.topo<-envfit(NMDS2020~lat+lon+aspect,env2020,permutations=999)
vec.soil<-envfit(NMDS2020~top_gravel+top_clay+sub_gravel+sub_sand+sub_silt+sub_clay,env2020,permutations=999)
vec.veg<-envfit(NMDS2020~litter+annualg_cov+sage_cov,env2020,permutations=999)

ordiplot(NMDS2020, display="species")
#orditorp(NMDS2020, display="species", col="blue", air=0.01, scaling=scl, select=sel)
ordilabel(NMDS2020, display='sp', select=sel, col="blue", cex=1)
abline(h=0, lty="dotted")
abline(v=0, lty="dotted")
plot(vec.topo, col="black", cex=1.5, arrow.mul=2)
plot(vec.soil, col="black", cex=1.5, arrow.mul=2)
plot(vec.veg, col="black", cex=1.5, arrow.mul=2)

NMDS_data<-data.frame(NMDS1=NMDS2020$points[,1], NMDS2=NMDS2020$points[,2],group=NMDS$quality)

env<-envfit(NMDS2020, env2020, permutations=9999, na.rm=TRUE)
env.scores<-as.data.frame(scores(env, "vectors"))
env.scores.topo<-env.scores %>% slice(c(1,2,4))
env.scores.soil<-env.scores %>% slice(c(6,9:13))
env.scores.veg<-env.scores %>% slice(c(14,21,22))

mult<-2

plot_nmds_topo<-ggplot(data=NMDS_data, aes(x=NMDS1,y=NMDS2)) + 
  geom_point(data=NMDS_data, aes(colour=group), size=3, alpha=0.5) +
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


mult<-2
plot_nmds_soil<-ggplot(data=NMDS_data, aes(x=NMDS1,y=NMDS2)) + 
           geom_point(data=NMDS_data, aes(colour=group), size=3, alpha=0.5) +
           theme(axis.title=element_text(size=10, face ="bold", colour="grey30"), 
                 panel.background=element_blank(), panel.border=element_rect(fill=NA, colour="grey30"), 
                 legend.key=element_blank(), 
                 legend.title=element_text(size=10, face="bold", colour="grey30"), 
                 legend.text=element_text(size=9, colour="grey30")) +
           labs(colour = "Site") +
           geom_segment(data=env.scores.soil,
                        aes(x= 0, xend=mult*NMDS1, y=0, yend=mult*NMDS2),
                        arrow=arrow(length=unit(0.25,"cm")), color="black", size=1, alpha=0.8) +
           geom_text_repel(data=env.scores.soil, aes(x=NMDS1, y=NMDS2), label=row.names(env.scores.soil),
                           colour="grey30", fontface="bold") +
           stat_ellipse(aes(colour=group)) +
           geom_hline(yintercept=0, linetype="dashed", color="grey40") +
           geom_vline(xintercept=0, linetype="dashed", color="grey40")

plot_nmds_veg<-ggplot(data=NMDS_data, aes(x=NMDS1,y=NMDS2)) + 
  geom_point(data=NMDS_data, aes(colour=group), size=3, alpha=0.5) +
  theme(axis.title=element_text(size=10, face ="bold", colour="grey30"), 
        panel.background=element_blank(), panel.border=element_rect(fill=NA, colour="grey30"), 
        legend.key=element_blank(), 
        legend.title=element_text(size=10, face="bold", colour="grey30"), 
        legend.text=element_text(size=9, colour="grey30")) +
  labs(colour = "Site") +
  geom_segment(data=env.scores.veg,
               aes(x= 0, xend=mult*NMDS1, y=0, yend=mult*NMDS2),
               arrow=arrow(length=unit(0.25,"cm")), color="black", size=1, alpha=0.8) +
  geom_text_repel(data=env.scores.veg, aes(x=NMDS1, y=NMDS2), label=row.names(env.scores.veg),
                  colour="grey30", fontface="bold") +
  stat_ellipse(aes(colour=group)) +
  geom_hline(yintercept=0, linetype="dashed", color="grey40") +
  geom_vline(xintercept=0, linetype="dashed", color="grey40")

ggarrange(plot_nmds1,
          plot_nmds2,
          plot_nmds3,
          plot_nmds4, ncol=2, nrow=2, common.legend=TRUE, legend="top")

#PERMANOVA
NMDS1.dist<-vegdist(NMDS1, method="bray")
NMDS1.div<-adonis2(NMDS1~quality, data=NMDS, method="bray",
                   permutations=9999)

dispersion<-betadisper(NMDS1.dist, group=NMDS$quality) #betadisper tests homogeneity of dispersion among groups
permutest(dispersion, pairwise=TRUE)  #permutest tests homogeneity of dispersion among groups
plot(dispersion, hull=FALSE, ellipse=TRUE) ##sd ellipse


post.hoc<-pairwise.adonis(NMDS[,2:315], NMDS$quality,
                          sim.function = 'vegdist', sim.method = 'bray',
                          p.adjust.m ='fdr',reduce=NULL,perm=999)

#accumulation curves
trial_acc<-subset(trial2, collection_date %in% c("one_yr") & treatment %in% c("ctrl"))
trial_acc<-select(trial_acc,-c(1:40))

spacc_ctrl<-specaccum(trial_acc, method="random", permutations=9999, conditioned=TRUE)

spacc_data<-data.frame(spacc_ctrl$sites,spacc_ctrl$richness,spacc_ctrl$sd)
colnames(spacc_data) <- c("sites","richness","sd") 
spacc_data$LWR<- with(spacc_data, richness-2*sd)
spacc_data$UPR<- with(spacc_data, richness+2*sd)

library(ggplot2)
library(ggsci)
library(readxl)

BioR.theme <- theme(
  panel.background = element_blank(),
  panel.border = element_blank(),
  panel.grid = element_blank(),
  axis.line = element_line("gray25"),
  text = element_text(size = 12),
  axis.text = element_text(size = 10, colour = "gray25"),
  axis.title = element_text(size = 14, colour = "gray25"),
  legend.title = element_text(size = 14),
  legend.text = element_text(size = 14),
  legend.key = element_blank())

spacc_plt<-ggplot(data=spacc_data,aes(x=sites,y=richness)) + 
  scale_x_continuous(expand=c(0, 1), sec.axis = dup_axis(labels=NULL, name=NULL)) +
  scale_y_continuous(sec.axis = dup_axis(labels=NULL, name=NULL)) +
  geom_line(color="red", size=1.3) +
  geom_point(color="red",shape="circle", size=3) +
  geom_ribbon(aes(ymin=LWR, ymax=UPR,colour="red"), fill=after_scale(alpha(0.3)), 
              show.legend=FALSE) +
  BioR.theme +
  scale_colour_npg() +
  labs(x = "Quadrats", y="Species n.", colour="red", shape = "circle")
  
  
