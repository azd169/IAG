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
library(cowplot)

#Import the master spreadsheet template
#from work computer
#trial<-read.csv("C:\\Users\\adestef2\\Documents\\Andrea\\R Working Directory\\trial.csv", header=T)

#from personal laptop
trial <- read.csv("C:/Users/ADeStefano/OneDrive - LSU AgCenter/Documents/Andrea De Stefano/R working directory/trial.csv",
                header = T,
                check.names = T)

#Read the same dataset stored in gitHub
#trial<-read.csv("https://raw.githubusercontent.com/azd169/postdoc/main/trial.csv?token=ALQ2BPFQRKQZBRYZ7GEDW73AUKHKQ", header=T)

trial <- as_tibble(trial, .name_repair = "universal")

#removing 1st variable X
trial <- trial %>%
  select(-c(1))

#functional groups cover
#introduced annual forbs
iaf <- trial %>%
  select(starts_with("iaf_")) %>%
  mutate(iaf_cov = rowSums(.))
 
#introduced perennial forbs
ipf <- trial %>%
  select(starts_with("ipf_")) %>%
  mutate(ipf_cov = rowSums(.))

#introduced annual graminoids
iag <- trial %>%
  select(starts_with("iag_")) %>%
  mutate(iag_cov = rowSums(.))

#introduced perennial graminoids
ipg <- trial %>%
  select(starts_with("ipg_")) %>%
  mutate(ipg_cov = rowSums(.))

#introduced perennial shrubs
ips <- trial %>%
  select(starts_with("ips_")) %>%
  mutate(ips_cov = rowSums(.))

#native annual forbs
naf <- trial %>%
  select(starts_with("naf_")) %>%
  mutate(naf_cov = rowSums(.))

#native perennial forbs
npf <- trial %>%
  select(starts_with("npf_")) %>%
  mutate(npf_cov = rowSums(.))

#native annual graminoids
nag <- trial %>%
  select(starts_with("nag_")) %>%
  mutate(nag_cov = rowSums(.))

#native perennial graminoids
npg <- trial %>%
  select(starts_with("npg_")) %>%
  mutate(npg_cov = rowSums(.))

#native perennial shrubs
nps <- trial %>%
  select(starts_with("nps_")) %>%
  mutate(nps_cov = rowSums(.))

#genus only
gen <- trial %>%
  select(starts_with("gen_")) %>%
  mutate(gen_cov = rowSums(.))

#functional groups database
fg_cov <- bind_cols(iaf_cov = iaf$iaf_cov, 
                    ipf_cov = ipf$ipf_cov,
                    iag_cov = iag$iag_cov,
                    ipg_cov = ipg$ipg_cov,
                    ips_cov = ips$ips_cov,
                    naf_cov = naf$naf_cov,
                    npf_cov = npf$npf_cov,
                    nag_cov = nag$nag_cov,
                    npg_cov = npg$npg_cov,
                    nps_cov = nps$nps_cov,
                    gen_cov = gen$gen_cov)

fg_cov <- fg_cov %>%
  mutate(nat_cov = naf_cov + npf_cov + nag_cov + npg_cov + nps_cov,
         intr_cov = iaf_cov + ipf_cov + iag_cov + ipg_cov + ips_cov)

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

#No IAG dataset
no_iag_cov<-cbind(nag, naf, npf, npg, nps,
                  iaf, ipf, ipg, ips)

shannon_no_iag <- diversity(no_iag_cov, "shannon") #Shannon index
rich_no_iag <- specnumber(no_iag_cov)

shannon_no_iag <-as_tibble(shannon_no_iag)
shannon_no_iag<-rename(shannon_no_iag, Shannon_no_iag=value)

rich_no_iag <- as_tibble(rich_no_iag)
rich_no_iag<-rename(rich_no_iag, rich_no_iag=value)

trial2<-bind_cols(trial2, shannon_no_iag, rich_no_iag)

#Scatter plots
#Data
trial2.sub<-subset(trial2, treatment %in% c("ctrl") & collection_date %in% c("one_yr")) %>%
  mutate(Region=recode_factor(Region,
                       "6.2_Western_Cordillera"="Western Cordillera",
                       "9.4_South_Central_Semiarid_Prairies"="West and South Central Semiarid Prairies",
                       "9.3_West_Central_Semiarid_Prairies"="West and South Central Semiarid Prairies",
                       "10.1_Cold_Deserts"="Cold Deserts"))

write.csv(trial2.sub, "trial2.sub1.csv",
          row.names=FALSE)

#natives number
trial2.sub %>%
  mutate(native_inc=naf_inc+npf_inc+nag_inc+npg_inc+nps_inc, .after=rich)

#counting
trial2.sub %>% count(Region)

#Diversity Indices
#Shannon
sh_mod<-lm(Shannon~iag_cov, data=trial2.sub)
cooksd_sh<-cooks.distance(sh_mod)

sample_size <- nrow(trial2.sub)
plot(cooksd_sh, pch="*", cex=2, main="Influential Obs by Cooks distance")  # plot cook's distance
abline(h = 4/sample_size, col="red")  # add cutoff line
text(x=1:length(cooksd_sh)+1, y=cooksd_sh, labels=ifelse(cooksd_sh>4/sample_size, names(cooksd_sh),""), col="red")  # add labels

influential_sh<-as.numeric(names(cooksd_sh)[(cooksd_sh > (4/sample_size))])
trial2.sub_screen_sh<-trial2.sub[-influential_sh, ]

#overall
shan_all<-ggscatter(trial2.sub_screen_sh, x="iag_cov", y="Shannon", add="reg.line", shape="State", color="Region",
                    add.params=list(color="black", fill="gray44"),
                    conf.int=F, conf.int.level=0.95,legend="bottom",
                    xlab="IAG % cover",  
                    ylab="H'",
                    title="Shannon index"
                    ) +
        scale_x_continuous(limits=c(0, 100)) +
        scale_y_continuous(limits=c(0, 4)) +
        stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
                 label.x=35, label.y=3.8, p.accuracy=0.001, r.accuracy=0.01) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

shan_all

#colors: 
#alternative pane: red #D55E00, green #009E73, blue #0072B2
#Regional subsets
trial2.sub_screen_sh_cd<-subset(trial2.sub_screen_sh, Region %in% c("Cold Deserts"))
trial2.sub_screen_sh_wc<-subset(trial2.sub_screen_sh, Region %in% c("Western Cordillera"))
trial2.sub_screen_sh_pr<-subset(trial2.sub_screen_sh, Region %in% c("West and South Central Semiarid Prairies")) 

#Cold deserts
shan_cd<-ggscatter(trial2.sub_screen_sh_cd, x="iag_cov", y="Shannon", add="reg.line", shape="State", color="Region",
                    add.params=list(color="black", fill="gray44"),
                    conf.int=F, conf.int.level=0.95,legend="bottom",
                    xlab="IAG % cover",  
                    ylab="H'",
                    title="Shannon index"
                   ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 4)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=3.8, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("##0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

shan_cd

#western cordillera
shan_wc<-ggscatter(trial2.sub_screen_sh_wc, x="iag_cov", y="Shannon", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="H'",
                   title="Shannon index"
                   ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 4)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=3.8, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

shan_wc

#Prairies
shan_pr<-ggscatter(trial2.sub_screen_sh_pr, x="iag_cov", y="Shannon", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="H'",
                   title="Shannon index"
                   ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 4)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=3.8, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#009E73")) +
  scale_fill_manual(name="Ecoregion", values=c("#009E73")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

shan_pr

#Richness
rich_mod<-lm(rich~iag_cov, data=trial2.sub)
cooksd_rich<-cooks.distance(rich_mod)

sample_size <- nrow(trial2.sub)
plot(cooksd_rich, pch="*", cex=2, main="Influential Obs by Cooks distance")  # plot cook's distance
abline(h = 4/sample_size, col="red")  # add cutoff line
text(x=1:length(cooksd_rich)+1, y=cooksd_rich, labels=ifelse(cooksd_rich>4/sample_size, names(cooksd_rich),""), col="red")  # add labels

influential_rich<-as.numeric(names(cooksd_rich)[(cooksd_rich > (4/sample_size))])
trial2.sub_screen_rich<-trial2.sub[-influential_rich, ]

#overall
rich_all<-ggscatter(trial2.sub_screen_rich, x="iag_cov", y="rich",add="reg.line", shape="State", color="Region",
                    add.params=list(color="black", fill="gray44"),
                    conf.int=F, conf.int.level=0.95,legend="bottom",
                    xlab="IAG % cover",  
                    ylab="Species n.",
                    title="Species richness"
                    ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=28, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

rich_all

#colors: 
#alternative pane: red #D55E00, green #009E73, blue #0072B2
#Regional subsets
trial2.sub_screen_rich_cd<-subset(trial2.sub_screen_rich, Region %in% c("Cold Deserts"))
trial2.sub_screen_rich_wc<-subset(trial2.sub_screen_rich, Region %in% c("Western Cordillera"))
trial2.sub_screen_rich_pr<-subset(trial2.sub_screen_rich, Region %in% c("West and South Central Semiarid Prairies")) 

#rich CD
rich_cd<-ggscatter(trial2.sub_screen_rich_cd, x="iag_cov", y="rich", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="Species n.",
                   title="Species richness"
                   ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 40)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=32, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("##0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

rich_cd

#rich WC
rich_wc<-ggscatter(trial2.sub_screen_rich_wc, x="iag_cov", y="rich", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="Species n.",
                   title="Species richness"
                   ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 40)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=32, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

rich_wc

#rich PR
rich_pr<-ggscatter(trial2.sub_screen_rich_pr, x="iag_cov", y="rich", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="Species n.",
                   title="Species richness"
                   ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 40)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=32, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#009E73")) +
  scale_fill_manual(name="Ecoregion", values=c("#009E73")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

rich_pr

#Native species
nat_inc_mod<-lm(nat_inc~iag_cov, data=trial2.sub)
cooksd_nat_inc<-cooks.distance(nat_inc_mod)

sample_size <- nrow(trial2.sub)
plot(cooksd_nat_inc, pch="*", cex=2, main="Influential Obs by Cooks distance")  # plot cook's distance
abline(h = 4/sample_size, col="red")  # add cutoff line
text(x=1:length(cooksd_nat_inc)+1, y=cooksd_nat_inc, labels=ifelse(cooksd_nat_inc>4/sample_size, names(cooksd_nat_inc),""), col="red")  # add labels

influential_nat_inc<-as.numeric(names(cooksd_nat_inc)[(cooksd_nat_inc > (4/sample_size))])
trial2.sub_screen_nat_inc<-trial2.sub[-influential_nat_inc, ]

#overall
nat_inc_all<-ggscatter(trial2.sub_screen_nat_inc, x="iag_cov", y="nat_inc",add="reg.line", shape="State", color="Region",
                    add.params=list(color="black", fill="gray44"),
                    conf.int=F, conf.int.level=0.95,legend="bottom",
                    xlab="IAG % cover",  
                    ylab="Native species n.",
                    title="Native species richness"
                    ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=28, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

nat_inc_all

#colors: 
#alternative pane: red #D55E00, green #009E73, blue #0072B2
#Regional subsets
trial2.sub_screen_nat_inc_cd<-subset(trial2.sub_screen_nat_inc, Region %in% c("Cold Deserts"))
trial2.sub_screen_nat_inc_wc<-subset(trial2.sub_screen_nat_inc, Region %in% c("Western Cordillera"))
trial2.sub_screen_nat_inc_pr<-subset(trial2.sub_screen_nat_inc, Region %in% c("West and South Central Semiarid Prairies")) 

#CD
nat_inc_cd<-ggscatter(trial2.sub_screen_nat_inc_cd, x="iag_cov", y="nat_inc", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="Native species n.",
                   title="Native species richness"
                   ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=22, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("##0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

nat_inc_cd

#WC
nat_inc_wc<-ggscatter(trial2.sub_screen_nat_inc_wc, x="iag_cov", y="nat_inc", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="Native species n.",
                   title="Native species richness"
                   ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=22, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

nat_inc_wc

#rich PR
nat_inc_pr<-ggscatter(trial2.sub_screen_nat_inc_pr, x="iag_cov", y="nat_inc", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="Native species n.",
                   title="Native species richness"
                   ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=22, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#009E73")) +
  scale_fill_manual(name="Ecoregion", values=c("#009E73")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

nat_inc_pr

#native perennial graminoids
npg_mod<-lm(npg_cov~iag_cov, data=trial2.sub)
cooksd_npg<-cooks.distance(npg_mod)

sample_size <- nrow(trial2.sub)
plot(cooksd_npg, pch="*", cex=2, main="Influential Obs by Cooks distance")  # plot cook's distance
abline(h = 4/sample_size, col="red")  # add cutoff line
text(x=1:length(cooksd_npg)+1, y=cooksd_npg, labels=ifelse(cooksd_npg>4/sample_size, names(cooksd_npg),""), col="red")  # add labels

influential_npg<-as.numeric(names(cooksd_npg)[(cooksd_npg > (4/sample_size))])
trial2.sub_screen_npg<-trial2.sub[-influential_npg, ]

#overall
npg_all<-ggscatter(trial2.sub_screen_npg, x="iag_cov", y="npg_cov", add="reg.line", shape="State", color="Region",
                        add.params=list(color="black", fill="gray44"),
                        conf.int=F, conf.int.level=0.95,legend="bottom",
                        xlab="IAG % cover",  
                        ylab="NPG % cover",
                        title="NPG % cover"
                   ) +
  scale_x_continuous(limits=c(0, 105)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=55, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

npg_all

#colors: 
#alternative pane: red #D55E00, green #009E73, blue #0072B2
#Regional subsets
trial2.sub_screen_npg_cd<-subset(trial2.sub_screen_npg, Region %in% c("Cold Deserts"))
trial2.sub_screen_npg_wc<-subset(trial2.sub_screen_npg, Region %in% c("Western Cordillera"))
trial2.sub_screen_npg_pr<-subset(trial2.sub_screen_npg, Region %in% c("West and South Central Semiarid Prairies")) 

#npg CD
npg_cd<-ggscatter(trial2.sub_screen_npg_cd, x="iag_cov", y="npg_cov", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="NPG % cover",
                  title="NPG % cover"
) +
  scale_x_continuous(limits=c(0, 105)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=55, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("##0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

npg_cd

#npg WC
npg_wc<-ggscatter(trial2.sub_screen_rich_wc, x="iag_cov", y="npg_cov", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="NPG % cover",
                  title="NPG % cover"
) +
  scale_x_continuous(limits=c(0, 105)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=55, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

npg_wc

#npg PR
npg_pr<-ggscatter(trial2.sub_screen_npg_pr, x="iag_cov", y="npg_cov", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="Native perennial graminoid % cover",
                  title="NPG % cover"
) +
  scale_x_continuous(limits=c(0, 105)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=55, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#009E73")) +
  scale_fill_manual(name="Ecoregion", values=c("#009E73")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

npg_pr

#Native shrubs
shrub_mod<-lm(nps_cov~iag_cov, data=trial2.sub)
cooksd_shrub<-cooks.distance(shrub_mod)

sample_size <- nrow(trial2.sub)
plot(cooksd_shrub, pch="*", cex=2, main="Influential Obs by Cooks distance")  # plot cook's distance
abline(h = 4/sample_size, col="red")  # add cutoff line
text(x=1:length(cooksd_shrub)+1, y=cooksd_shrub, labels=ifelse(cooksd_shrub>4/sample_size,
                                                               names(cooksd_shrub),""), col="red")  # add labels

influential_shrub<-as.numeric(names(cooksd_shrub)[(cooksd_shrub > (4/sample_size))])
trial2.sub_screen_shrub<-trial2.sub[-influential_shrub, ]

#overall
shrub_all<-ggscatter(trial2.sub_screen_shrub, x="iag_cov", y="nps_cov", add="reg.line", shape="State", color="Region",
                    add.params=list(color="black", fill="gray44"),
                    conf.int=F, conf.int.level=0.95,legend="bottom",
                    xlab="IAG % cover",  
                    ylab="NS % cover",
                    title="NS % cover"
                    ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=55, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

shrub_all

#colors: 
#alternative pane: red #D55E00, green #009E73, blue #0072B2
#Regional subsets
trial2.sub_screen_shrub_cd<-subset(trial2.sub_screen_shrub, Region %in% c("Cold Deserts"))
trial2.sub_screen_shrub_wc<-subset(trial2.sub_screen_shrub, Region %in% c("Western Cordillera"))
trial2.sub_screen_shrub_pr<-subset(trial2.sub_screen_shrub, Region %in% c("West and South Central Semiarid Prairies")) 

#Cold deserts
shrub_cd<-ggscatter(trial2.sub_screen_shrub_cd, x="iag_cov", y="nps_cov", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="NS % cover",
                   title="NS % cover"
                   ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=55, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("##0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

shrub_cd

#western Cordillera
shrub_wc<-ggscatter(trial2.sub_screen_shrub_wc, x="iag_cov", y="nps_cov", add="reg.line", shape="State", color="Region",
                    add.params=list(color="black", fill="gray44"),
                    conf.int=F, conf.int.level=0.95,legend="bottom",
                    xlab="IAG % cover",  
                    ylab="NS % cover",
                    title="NS % cover"
                    ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=55, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

shrub_wc

#Prairies
shrub_pr<-ggscatter(trial2.sub_screen_shrub_pr, x="iag_cov", y="nps_cov", add="reg.line", shape="State", color="Region",
                    add.params=list(color="black", fill="gray44"),
                    conf.int=F, conf.int.level=0.95,legend="bottom",
                    xlab="IAG % cover",  
                    ylab="NS % cover",
                    title="NS % cover"
                    ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=55, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#009E73")) +
  scale_fill_manual(name="Ecoregion", values=c("#009E73")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

shrub_pr

#introduced perennial forbs
ipf_mod<-lm(ipf_cov~iag_cov, data=trial2.sub)
cooksd_ipf<-cooks.distance(ipf_mod)

sample_size <- nrow(trial2.sub)
plot(cooksd_ipf, pch="*", cex=2, main="Influential Obs by Cooks distance")  # plot cook's distance
abline(h = 4/sample_size, col="red")  # add cutoff line
text(x=1:length(cooksd_ipf)+1, y=cooksd_ipf, labels=ifelse(cooksd_ipf>4/sample_size,
                                                               names(cooksd_ipf),""), col="red")  # add labels

influential_ipf<-as.numeric(names(cooksd_ipf)[(cooksd_ipf > (4/sample_size))])
trial2.sub_screen_ipf<-trial2.sub[-influential_ipf, ]

#overall
ipf_all<-ggscatter(trial2.sub_screen_ipf, x="iag_cov", y="ipf_cov", add="reg.line", shape="State", color="Region",
                     add.params=list(color="black", fill="gray44"),
                     conf.int=F, conf.int.level=0.95,legend="bottom",
                     xlab="IAG % cover",  
                     ylab="IPF % cover",
                     title="IPF % cover"
                     ) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

ipf_all

#colors: 
#alternative pane: red #D55E00, green #009E73, blue #0072B2
#Regional subsets
trial2.sub_screen_ipf_cd<-subset(trial2.sub_screen_ipf, Region %in% c("Cold Deserts"))
trial2.sub_screen_ipf_wc<-subset(trial2.sub_screen_ipf, Region %in% c("Western Cordillera"))
trial2.sub_screen_ipf_pr<-subset(trial2.sub_screen_ipf, Region %in% c("West and South Central Semiarid Prairies")) 

#Cold deserts
ipf_cd<-ggscatter(trial2.sub_screen_ipf_cd, x="iag_cov", y="ipf_cov", add="reg.line", shape="State", color="Region",
                    add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="IPF % cover",
                  title="IPF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("##0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

ipf_cd

#western Cordillera
ipf_wc<-ggscatter(trial2.sub_screen_ipf_wc, x="iag_cov", y="ipf_cov", add="reg.line", shape="State", color="Region",
                    add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="IPF % cover",
                  title="IPF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

ipf_wc

#Prairies
ipf_pr<-ggscatter(trial2.sub_screen_ipf_pr, x="iag_cov", y="ipf_cov", add="reg.line", shape="State", color="Region",
                    add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="IPF % cover",
                  title="IPF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#009E73")) +
  scale_fill_manual(name="Ecoregion", values=c("#009E73")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

ipf_pr

#native annual forbs
naf_mod<-lm(naf_cov~iag_cov, data=trial2.sub)
cooksd_naf<-cooks.distance(naf_mod)

sample_size <- nrow(trial2.sub)
plot(cooksd_naf, pch="*", cex=2, main="Influential Obs by Cooks distance")  # plot cook's distance
abline(h = 4/sample_size, col="red")  # add cutoff line
text(x=1:length(cooksd_naf)+1, y=cooksd_naf, labels=ifelse(cooksd_naf>4/sample_size,
                                                           names(cooksd_naf),""), col="red")  # add labels

influential_naf<-as.numeric(names(cooksd_naf)[(cooksd_naf > (4/sample_size))])
trial2.sub_screen_naf<-trial2.sub[-influential_naf, ]

#overall
naf_all<-ggscatter(trial2.sub_screen_naf, x="iag_cov", y="naf_cov", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="NAF % cover",
                   title="NAF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

naf_all

#colors: 
#alternative pane: red #D55E00, green #009E73, blue #0072B2
#Regional subsets
trial2.sub_screen_naf_cd<-subset(trial2.sub_screen_naf, Region %in% c("Cold Deserts"))
trial2.sub_screen_naf_wc<-subset(trial2.sub_screen_naf, Region %in% c("Western Cordillera"))
trial2.sub_screen_naf_pr<-subset(trial2.sub_screen_naf, Region %in% c("West and South Central Semiarid Prairies")) 

#Cold deserts
naf_cd<-ggscatter(trial2.sub_screen_naf_cd, x="iag_cov", y="naf_cov", add="reg.line", shape="State", color="Region",
                  add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="NAF % cover",
                  title="NAF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("##0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

naf_cd

#western Cordillera
naf_wc<-ggscatter(trial2.sub_screen_naf_wc, x="iag_cov", y="naf_cov", add="reg.line", shape="State", color="Region",
                  add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="NAF % cover",
                  title="NAF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

naf_wc

#Prairies
naf_pr<-ggscatter(trial2.sub_screen_naf_pr, x="iag_cov", y="naf_cov", add="reg.line", shape="State", color="Region",
                  add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="NAF % cover",
                  title="NAF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#009E73")) +
  scale_fill_manual(name="Ecoregion", values=c("#009E73")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

naf_pr

#introduced annual forbs
iaf_mod<-lm(iaf_cov~iag_cov, data=trial2.sub)
cooksd_iaf<-cooks.distance(iaf_mod)

sample_size <- nrow(trial2.sub)
plot(cooksd_iaf, pch="*", cex=2, main="Influential Obs by Cooks distance")  # plot cook's distance
abline(h = 4/sample_size, col="red")  # add cutoff line
text(x=1:length(cooksd_iaf)+1, y=cooksd_iaf, labels=ifelse(cooksd_iaf>4/sample_size,
                                                           names(cooksd_iaf),""), col="red")  # add labels

influential_iaf<-as.numeric(names(cooksd_iaf)[(cooksd_iaf > (4/sample_size))])
trial2.sub_screen_iaf<-trial2.sub[-influential_iaf, ]

#overall
iaf_all<-ggscatter(trial2.sub_screen_iaf, x="iag_cov", y="iaf_cov", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="IAF % cover",
                   title="IAF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

iaf_all

#colors: 
#alternative pane: red #D55E00, green #009E73, blue #0072B2
#Regional subsets
trial2.sub_screen_iaf_cd<-subset(trial2.sub_screen_iaf, Region %in% c("Cold Deserts"))
trial2.sub_screen_iaf_wc<-subset(trial2.sub_screen_iaf, Region %in% c("Western Cordillera"))
trial2.sub_screen_iaf_pr<-subset(trial2.sub_screen_iaf, Region %in% c("West and South Central Semiarid Prairies")) 

#Cold deserts
iaf_cd<-ggscatter(trial2.sub_screen_iaf_cd, x="iag_cov", y="iaf_cov", add="reg.line", shape="State", color="Region",
                  add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="IAF % cover",
                  title="IAF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("##0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

iaf_cd

#western Cordillera
iaf_wc<-ggscatter(trial2.sub_screen_iaf_wc, x="iag_cov", y="iaf_cov", add="reg.line", shape="State", color="Region",
                  add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="IAF % cover",
                  title="IAF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

iaf_wc

#Prairies
iaf_pr<-ggscatter(trial2.sub_screen_iaf_pr, x="iag_cov", y="iaf_cov", add="reg.line", shape="State", color="Region",
                  add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="IAF % cover",
                  title="IAF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#009E73")) +
  scale_fill_manual(name="Ecoregion", values=c("#009E73")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

iaf_pr

#Native perennial forbs
npf_mod<-lm(npf_cov~iag_cov, data=trial2.sub)
cooksd_npf<-cooks.distance(npf_mod)

sample_size <- nrow(trial2.sub)
plot(cooksd_npf, pch="*", cex=2, main="Influential Obs by Cooks distance")  # plot cook's distance
abline(h = 4/sample_size, col="red")  # add cutoff line
text(x=1:length(cooksd_npf)+1, y=cooksd_npf, labels=ifelse(cooksd_npf>4/sample_size,
                                                           names(cooksd_npf),""), col="red")  # add labels

influential_npf<-as.numeric(names(cooksd_npf)[(cooksd_npf > (4/sample_size))])
trial2.sub_screen_npf<-trial2.sub[-influential_npf, ]

#overall
npf_all<-ggscatter(trial2.sub_screen_npf, x="iag_cov", y="npf_cov", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="NPF % cover",
                   title="NPF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=55, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

npf_all

#colors: 
#alternative pane: red #D55E00, green #009E73, blue #0072B2
#Regional subsets
trial2.sub_screen_npf_cd<-subset(trial2.sub_screen_npf, Region %in% c("Cold Deserts"))
trial2.sub_screen_npf_wc<-subset(trial2.sub_screen_npf, Region %in% c("Western Cordillera"))
trial2.sub_screen_npf_pr<-subset(trial2.sub_screen_npf, Region %in% c("West and South Central Semiarid Prairies")) 

#Cold deserts
npf_cd<-ggscatter(trial2.sub_screen_npf_cd, x="iag_cov", y="npf_cov", add="reg.line", shape="State", color="Region",
                  add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="NPF % cover",
                  title="NPF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=55, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("##0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

npf_cd

#western Cordillera
npf_wc<-ggscatter(trial2.sub_screen_npf_wc, x="iag_cov", y="npf_cov", add="reg.line", shape="State", color="Region",
                  add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="NPF % cover",
                  title="NPF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=55, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

npf_wc

#Prairies
npf_pr<-ggscatter(trial2.sub_screen_npf_pr, x="iag_cov", y="npf_cov", add="reg.line", shape="State", color="Region",
                  add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="NPF % cover",
                  title="NPF % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 60)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=55, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#009E73")) +
  scale_fill_manual(name="Ecoregion", values=c("#009E73")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

npf_pr

#Introduced perennial graminoids
ipg_mod<-lm(ipg_cov~iag_cov, data=trial2.sub)
cooksd_ipg<-cooks.distance(ipg_mod)

sample_size <- nrow(trial2.sub)
plot(cooksd_ipg, pch="*", cex=2, main="Influential Obs by Cooks distance")  # plot cook's distance
abline(h = 4/sample_size, col="red")  # add cutoff line
text(x=1:length(cooksd_ipg)+1, y=cooksd_ipg, labels=ifelse(cooksd_ipg>4/sample_size,
                                                           names(cooksd_ipg),""), col="red")  # add labels

influential_ipg<-as.numeric(names(cooksd_ipg)[(cooksd_ipg > (4/sample_size))])
trial2.sub_screen_ipg<-trial2.sub[-influential_ipg, ]

#overall
ipg_all<-ggscatter(trial2.sub_screen_ipg, x="iag_cov", y="ipg_cov", add="reg.line", shape="State", color="Region",
                   add.params=list(color="black", fill="gray44"),
                   conf.int=F, conf.int.level=0.95,legend="bottom",
                   xlab="IAG % cover",  
                   ylab="IPG % cover",
                   title="IPG % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00", "#009E73", "#0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

ipg_all

#colors: 
#alternative pane: red #D55E00, green #009E73, blue #0072B2
#Regional subsets
trial2.sub_screen_ipg_cd<-subset(trial2.sub_screen_ipg, Region %in% c("Cold Deserts"))
trial2.sub_screen_ipg_wc<-subset(trial2.sub_screen_ipg, Region %in% c("Western Cordillera"))
trial2.sub_screen_ipg_pr<-subset(trial2.sub_screen_ipg, Region %in% c("West and South Central Semiarid Prairies")) 

#Cold deserts
ipg_cd<-ggscatter(trial2.sub_screen_ipg_cd, x="iag_cov", y="ipg_cov", add="reg.line", shape="State", color="Region",
                  add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="IPG % cover",
                  title="IPG % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#0072B2")) +
  scale_fill_manual(name="Ecoregion", values=c("##0072B2")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

ipg_cd

#western Cordillera
ipg_wc<-ggscatter(trial2.sub_screen_ipg_wc, x="iag_cov", y="ipg_cov", add="reg.line", shape="State", color="Region",
                  add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="IPG % cover",
                  title="IPG % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_fill_manual(name="Ecoregion", values=c("#D55E00")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

ipg_wc

#Prairies
ipg_pr<-ggscatter(trial2.sub_screen_ipg_pr, x="iag_cov", y="ipg_cov", add="reg.line", shape="State", color="Region",
                  add.params=list(color="black", fill="gray44"),
                  conf.int=F, conf.int.level=0.95,legend="bottom",
                  xlab="IAG % cover",  
                  ylab="IPG % cover",
                  title="IPG % cover"
) +
  scale_x_continuous(limits=c(0, 100)) +
  scale_y_continuous(limits=c(0, 30)) +
  stat_cor(aes(label=paste(..r.label.., ..p.label.., sep="~`,`~")),
           label.x=35, label.y=25, p.accuracy=0.001, r.accuracy=0.01, size=4) +
  scale_color_manual(name="Ecoregion", values=c("#009E73")) +
  scale_fill_manual(name="Ecoregion", values=c("#009E73")) +
  scale_shape_manual(name="State", values=c(15, 16, 17, 18, 3)) +
  theme_classic() +
  theme(legend.position="bottom")

ipg_pr


#pane plots
#all ecoregions
pane_all<-ggarrange(rich_all + rremove("xlab"), nat_inc_all + rremove("xlab"), shan_all + rremove("xlab"),
                    npg_all + rremove("xlab"), shrub_all + rremove("xlab"), npf_all + rremove("xlab"),
                    naf_all, 
                    ncol=3, nrow=3,
                    legend="bottom",
                    common.legend=T,
                    allign="hv")

pane_all

#Cold Deserts
pane_cd<-ggarrange(rich_cd + rremove("xlab"), nat_inc_cd + rremove("xlab"), shan_cd + rremove("xlab"),
                    npg_cd + rremove("xlab"), 
                    naf_cd,
                    ncol=2, nrow=3,
                    legend="bottom",
                    common.legend=T,
                    allign="hv")

pane_cd

#Prairies
pane_pr<-ggarrange(rich_pr + rremove("xlab"), nat_inc_pr + rremove("xlab"),
                   shan_pr,
                   naf_pr + rremove("xlab"), 
                   ncol=2, nrow=2,
                   legend="bottom",
                   common.legend=T,
                   allign="hv")

pane_pr

legend_pr <- cowplot::get_legend(nat_inc_pr + 
                                   guides(color = guide_legend(nrow = 1)) +
                                   theme(legend.position = "bottom"))

pane_pr1<-cowplot::plot_grid(rich_pr + rremove("xlab") + theme(legend.position="none"), 
                             nat_inc_pr + rremove("xlab") + theme(legend.position="none"),
                             shan_pr + theme(legend.position="none"),
                             naf_pr + rremove("xlab") + theme(legend.position="none"),
                             nrow = 2,
                             ncol = 2,
                             align="hv")

pane_pr1

plot_grid(pane_pr1, legend_pr, ncol = 1, rel_heights = c(1, .1))

#Western Cordillera
pane_wc<-ggarrange(nat_inc_wc + rremove("xlab"),
                   shan_wc + rremove("xlab"),
                   npg_wc + rremove("xlab"),
                   shrub_wc + rremove("xlab"),
                   npf_wc + rremove("xlab"),
                   naf_wc + rremove("xlab"),
                   ncol=3,
                 #  nrow=3,
                   legend="bottom",
                   common.legend=T,
                   allign="hv")

pane_wc

legend_wc <- cowplot::get_legend(nat_inc_wc + 
                                   guides(color = guide_legend(nrow = 1)) +
                                   theme(legend.position = "bottom"))

pane_wc1<-cowplot::plot_grid(nat_inc_wc + rremove("xlab") + theme(legend.position="none"),
                             shan_wc + rremove("xlab") + theme(legend.position="none"),
                             npg_wc + rremove("xlab") + theme(legend.position="none"),
                             shrub_wc + theme(legend.position="none"), # + rremove("xlab"),
                             npf_wc + rremove("xlab") + theme(legend.position="none"),
                             naf_wc + rremove("xlab") + theme(legend.position="none"),
                             align="hv"
                            )

pane_wc1

plot_grid(pane_wc1, legend_wc, ncol = 1, rel_heights = c(1, .1))

