library(dplyr)

#load master
#trial_master<-read.csv("C:\\Users\\andre\\Documents\\R Working Directory\\trial_master.csv", header=TRUE)

#load new
#CG_PP<-read.csv("C:\\Users\\andre\\Documents\\R Working Directory\\CG_PP.csv", header=TRUE) #Canyon Grass and Palouse Prairie

#merging
#trial_master1<-merge(trial_master, CG_PP,
                     #by.x="PLOT", 
                     #by.y="Code",
#                     all.x=T,
#                     all.y=T)

#replacing missing values with 0
#trial_master1[is.na(trial_master1)] = 0

#writing csv
#write.csv(trial_master1, "C:\\Users\\andre\\Documents\\R working directory\\trial.csv", row.names=TRUE)

#new one, start here
trial_master<-read.csv("C:\\Users\\andre\\Documents\\R Working Directory\\trial.csv", header=TRUE)

trial_master<-select(trial_master, -c(1))

#load new
new_set<-read.csv("C:\\Users\\andre\\Documents\\R Working Directory\\preacher.csv", header=TRUE) #new dataset here

#merging
trial_master1<-merge(trial_master, new_set,
                     #by.x="PLOT", 
                     #by.y="Code",
                     all.x=T,
                     all.y=T)

#replacing missing values with 0
trial_master1[is.na(trial_master1)] = 0

write.csv(trial_master1, "C:\\Users\\andre\\Documents\\R working directory\\trial.csv", row.names=TRUE)


