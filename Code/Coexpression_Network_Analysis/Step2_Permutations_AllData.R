#------------------------------------------------------------------------------
## Thomas CRS All Data
#------------------------------------------------------------------------------
library(readr)
library(tidyverse)
library(dplyr)
library(reshape2)

## Set the working directory where the data is

setwd("~/Desktop/Data/R Data/Thomas Data/All Data/")

## Load in behavioural data set

alldata <- read_csv("~/Desktop/Data/Thomas Data/R Data/All Data/Gene Co-Expression Analysis/Behavioural Data/AllData_ThomasCRS_Behaviour.csv")

View(alldata)

## Load in permutation output datasets

load("~/Desktop/Data/Thomas Data/R Data/All Data/Gene Co-Expression Analysis/Cluster Permutation Data/full_con_Network_construction.rData")
load("~/Desktop/Data/Thomas Data/R Data/All Data/Gene Co-Expression Analysis/Cluster Permutation Data/full_wk1_Network_construction.rData")
load("~/Desktop/Data/Thomas Data/R Data/All Data/Gene Co-Expression Analysis/Cluster Permutation Data/full_wk2_Network_construction.rData")
load("~/Desktop/Data/Thomas Data/R Data/All Data/Gene Co-Expression Analysis/Cluster Permutation Data/full_wk3_Network_construction.rData")
load("~/Desktop/Data/Thomas Data/R Data/All Data/Gene Co-Expression Analysis/Cluster Permutation Data/full_wk4_Network_construction.rData")
load("~/Desktop/Data/Thomas Data/R Data/All Data/Gene Co-Expression Analysis/Cluster Permutation Data/full_wk5_Network_construction.rData")

## Order the CRS Duration as a factor

alldata <- alldata %>%
  mutate(CRSDuration = factor(CRSDuration,
                        levels = c("Cntrl","wk1","wk2","wk3","wk4","wk5")))

## Get rid of empty rows at the end of the dataframe

alldata <- alldata[1:94,]
#View(alldata)

## Extract eigenvalues from list dataframes

full_MEs <- bind_rows(full_con_MEs$eigengenes,full_wk1_MEs$eigengenes,
                      full_wk2_MEs$eigengenes,full_wk3_MEs$eigengenes,
                      full_wk4_MEs$eigengenes,full_wk5_MEs$eigengenes)

## Make the ID rownames into a character column so that we can inner)_join by the common ID

full_MEs <- rownames_to_column(full_MEs, var = "ID")
#View(full_MEs)

## Inner join the two dataframes to make full table

full.table <- inner_join(alldata, full_MEs, by = "ID")
#View(full.table)


## Subset dataframe so that we only have the stuff we need (in this case the No CS Z-Score)

full.table.new <- full.table %>%
  select(ID, CRSDuration, NoCSZScore, MEturquoise, MEblue,MEbrown)

#View(full.table.new)

## Put into longform for plotting correlations

full.table.new.melt <- melt(full.table.new, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))

ggplot(full.table.new.melt, aes(x=value, y=NoCSZScore))+
         geom_point() + geom_smooth(method="lm") +
         facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")

## Perform Pearson's correlations between module eigenvalues and behaviour z-scores (without coat state)

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(full.table,CRSDuration=="Cntrl")$NoCSZScore,subset(full.table,CRSDuration=="Cntrl")$MEturquoise)
#corrs.con.MEblue<-cor.test(subset(full.table,CRSDuration=="Cntrl")$NoCSZScore,subset(full.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(full.table,CRSDuration=="Cntrl")$NoCSZScore,subset(full.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk1")$NoCSZScore,subset(full.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(full.table,CRSDuration=="wk1")$NoCSZScore,subset(full.table,CRSDuration=="wk1")$MEblue)
#corrs.wk1.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk1")$NoCSZScore,subset(full.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk2")$NoCSZScore,subset(full.table,CRSDuration=="wk2")$MEturquoise)
corrs.wk2.MEblue<-cor.test(subset(full.table,CRSDuration=="wk2")$NoCSZScore,subset(full.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk2")$NoCSZScore,subset(full.table,CRSDuration=="wk2")$MEbrown)

## Week3
corrs.wk3.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk3")$NoCSZScore,subset(full.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(full.table,CRSDuration=="wk3")$NoCSZScore,subset(full.table,CRSDuration=="wk3")$MEblue)
corrs.wk3.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk3")$NoCSZScore,subset(full.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk4")$NoCSZScore,subset(full.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(full.table,CRSDuration=="wk4")$NoCSZScore,subset(full.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk4")$NoCSZScore,subset(full.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk5")$NoCSZScore,subset(full.table,CRSDuration=="wk5")$MEturquoise)
#corrs.wk5.MEblue<-cor.test(subset(full.table,CRSDuration=="wk5")$NoCSZScore,subset(full.table,CRSDuration=="wk5")$MEblue)
#corrs.wk5.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk5")$NoCSZScore,subset(full.table,CRSDuration=="wk5")$MEbrown)


## Control results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)

## Week 2 Results
corrs.wk2.MEturquoise.results <- c(corrs.wk2.MEturquoise$estimate, corrs.wk2.MEturquoise$p.value)
corrs.wk2.MEblue.results <- c(corrs.wk2.MEblue$estimate, corrs.wk2.MEblue$p.value)

## Week 3 Results
corrs.wk3.MEturquoise.results <- c(corrs.wk3.MEturquoise$estimate, corrs.wk3.MEturquoise$p.value)
corrs.wk3.MEblue.results <- c(corrs.wk3.MEblue$estimate, corrs.wk3.MEblue$p.value)
corrs.wk3.MEbrown.results <- c(corrs.wk3.MEbrown$estimate, corrs.wk3.MEbrown$p.value)

## Week 4 Results
corrs.wk4.MEturquoise.results <- c(corrs.wk4.MEturquoise$estimate, corrs.wk4.MEturquoise$p.value)
corrs.wk4.MEblue.results <- c(corrs.wk4.MEblue$estimate, corrs.wk4.MEblue$p.value)

## Week 5 Results
corrs.wk5.MEturquoise.results <- c(corrs.wk5.MEturquoise$estimate, corrs.wk5.MEturquoise$p.value)

## Build a dataframe for the correlation results
df.alldata <- data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.alldata<-rbind(df.alldata,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.alldata<-rbind(df.alldata,"7"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.alldata<-rbind(df.alldata,"8"=list("wk2","MEblue",corrs.wk2.MEblue$estimate,corrs.wk2.MEblue$p.value))
df.alldata<-rbind(df.alldata,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.alldata<-rbind(df.alldata,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))

## Input brown modules across weeks
df.alldata<-rbind(df.alldata,"11"=list("wk3","MEbrown",corrs.wk3.MEbrown$estimate,corrs.wk3.MEbrown$p.value))

colnames(df.alldata)<-c("CRS Duration","Module","r","p value")

View(df.alldata)

##-----------------------------------------------------------------------------
## Pearson's correlations between module eigenvalues and behaviour z-scores (WITH coat state)
##-----------------------------------------------------------------------------

## Subset dataframe so that we only have the stuff we need

#View(full.table)

full.table.CS.ZScore <- full.table %>%
  select(ID, CRSDuration, TotZScore, MEturquoise, MEblue, MEbrown)

#View(full.table.CS.ZScore)

## Put into longform for plotting correlations

full.table.CS.ZScore.melt <- melt(full.table.CS.ZScore, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))

ggplot(full.table.CS.ZScore.melt, aes(x=value, y=TotZScore))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Calculate the correlations between MEs and Z Score including CS

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(full.table,CRSDuration=="Cntrl")$TotZScore,subset(full.table,CRSDuration=="Cntrl")$MEturquoise)
#corrs.con.MEblue<-cor.test(subset(full.table,CRSDuration=="Cntrl")$TotZScore,subset(full.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(full.table,CRSDuration=="Cntrl")$TotZScore,subset(full.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk1")$TotZScore,subset(full.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(full.table,CRSDuration=="wk1")$TotZScore,subset(full.table,CRSDuration=="wk1")$MEblue)
#corrs.wk1.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk1")$TotZScore,subset(full.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk2")$TotZScore,subset(full.table,CRSDuration=="wk2")$MEturquoise)
corrs.wk2.MEblue<-cor.test(subset(full.table,CRSDuration=="wk2")$TotZScore,subset(full.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk2")$TotZScore,subset(full.table,CRSDuration=="wk2")$MEbrown)

## Week3
corrs.wk3.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk3")$TotZScore,subset(full.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(full.table,CRSDuration=="wk3")$TotZScore,subset(full.table,CRSDuration=="wk3")$MEblue)
corrs.wk3.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk3")$TotZScore,subset(full.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk4")$TotZScore,subset(full.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(full.table,CRSDuration=="wk4")$TotZScore,subset(full.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk4")$TotZScore,subset(full.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk5")$TotZScore,subset(full.table,CRSDuration=="wk5")$MEturquoise)
#corrs.wk5.MEblue<-cor.test(subset(full.table,CRSDuration=="wk5")$TotZScore,subset(full.table,CRSDuration=="wk5")$MEblue)
#corrs.wk5.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk5")$TotZScore,subset(full.table,CRSDuration=="wk5")$MEbrown)


## Control results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)

## Week 2 Results
corrs.wk2.MEturquoise.results <- c(corrs.wk2.MEturquoise$estimate, corrs.wk2.MEturquoise$p.value)
corrs.wk2.MEblue.results <- c(corrs.wk2.MEblue$estimate, corrs.wk2.MEblue$p.value)

## Week 3 Results
corrs.wk3.MEturquoise.results <- c(corrs.wk3.MEturquoise$estimate, corrs.wk3.MEturquoise$p.value)
corrs.wk3.MEblue.results <- c(corrs.wk3.MEblue$estimate, corrs.wk3.MEblue$p.value)
corrs.wk3.MEbrown.results <- c(corrs.wk3.MEbrown$estimate, corrs.wk3.MEbrown$p.value)

## Week 4 Results
corrs.wk4.MEturquoise.results <- c(corrs.wk4.MEturquoise$estimate, corrs.wk4.MEturquoise$p.value)
corrs.wk4.MEblue.results <- c(corrs.wk4.MEblue$estimate, corrs.wk4.MEblue$p.value)

## Week 5 Results
corrs.wk5.MEturquoise.results <- c(corrs.wk5.MEturquoise$estimate, corrs.wk5.MEturquoise$p.value)

## Build a dataframe for the correlation results
df.alldata <- data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.alldata<-rbind(df.alldata,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.alldata<-rbind(df.alldata,"7"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.alldata<-rbind(df.alldata,"8"=list("wk2","MEblue",corrs.wk2.MEblue$estimate,corrs.wk2.MEblue$p.value))
df.alldata<-rbind(df.alldata,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.alldata<-rbind(df.alldata,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))

## Input brown modules across weeks
df.alldata<-rbind(df.alldata,"11"=list("wk3","MEbrown",corrs.wk3.MEbrown$estimate,corrs.wk3.MEbrown$p.value))

colnames(df.alldata)<-c("CRS Duration","Module","r","p value")

View(df.alldata)

##-----------------------------------------------------------------------------
## Pearson's correlations between module eigenvalues and sucrose preference test
##-----------------------------------------------------------------------------

## Subset dataframe so that we only have the stuff we need

#View(full.table)

full.table.sucrose <- full.table %>%
  select(ID, CRSDuration, Sucrose, MEturquoise, MEblue, MEbrown)

#View(full.table.CS.ZScore)

## Put into longform for plotting correlations

full.table.sucrose.melt <- melt(full.table.sucrose, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))

ggplot(full.table.sucrose.melt, aes(x=value, y=Sucrose))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Calculate the correlations between MEs and Sucrose Preference Test

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(full.table,CRSDuration=="Cntrl")$Sucrose,subset(full.table,CRSDuration=="Cntrl")$MEturquoise)
#corrs.con.MEblue<-cor.test(subset(full.table,CRSDuration=="Cntrl")$Sucrose,subset(full.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(full.table,CRSDuration=="Cntrl")$Sucrose,subset(full.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk1")$Sucrose,subset(full.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(full.table,CRSDuration=="wk1")$Sucrose,subset(full.table,CRSDuration=="wk1")$MEblue)
#corrs.wk1.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk1")$Sucrose,subset(full.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk2")$Sucrose,subset(full.table,CRSDuration=="wk2")$MEturquoise)
corrs.wk2.MEblue<-cor.test(subset(full.table,CRSDuration=="wk2")$Sucrose,subset(full.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk2")$Sucrose,subset(full.table,CRSDuration=="wk2")$MEbrown)

## Week3
corrs.wk3.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk3")$Sucrose,subset(full.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(full.table,CRSDuration=="wk3")$Sucrose,subset(full.table,CRSDuration=="wk3")$MEblue)
corrs.wk3.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk3")$Sucrose,subset(full.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk4")$Sucrose,subset(full.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(full.table,CRSDuration=="wk4")$Sucrose,subset(full.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk4")$Sucrose,subset(full.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk5")$Sucrose,subset(full.table,CRSDuration=="wk5")$MEturquoise)
#corrs.wk5.MEblue<-cor.test(subset(full.table,CRSDuration=="wk5")$Sucrose,subset(full.table,CRSDuration=="wk5")$MEblue)
#corrs.wk5.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk5")$Sucrose,subset(full.table,CRSDuration=="wk5")$MEbrown)


## Control results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)

## Week 2 Results
corrs.wk2.MEturquoise.results <- c(corrs.wk2.MEturquoise$estimate, corrs.wk2.MEturquoise$p.value)
corrs.wk2.MEblue.results <- c(corrs.wk2.MEblue$estimate, corrs.wk2.MEblue$p.value)

## Week 3 Results
corrs.wk3.MEturquoise.results <- c(corrs.wk3.MEturquoise$estimate, corrs.wk3.MEturquoise$p.value)
corrs.wk3.MEblue.results <- c(corrs.wk3.MEblue$estimate, corrs.wk3.MEblue$p.value)
corrs.wk3.MEbrown.results <- c(corrs.wk3.MEbrown$estimate, corrs.wk3.MEbrown$p.value)

## Week 4 Results
corrs.wk4.MEturquoise.results <- c(corrs.wk4.MEturquoise$estimate, corrs.wk4.MEturquoise$p.value)
corrs.wk4.MEblue.results <- c(corrs.wk4.MEblue$estimate, corrs.wk4.MEblue$p.value)

## Week 5 Results
corrs.wk5.MEturquoise.results <- c(corrs.wk5.MEturquoise$estimate, corrs.wk5.MEturquoise$p.value)

## Build a dataframe for the correlation results
df.alldata <- data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.alldata<-rbind(df.alldata,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.alldata<-rbind(df.alldata,"7"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.alldata<-rbind(df.alldata,"8"=list("wk2","MEblue",corrs.wk2.MEblue$estimate,corrs.wk2.MEblue$p.value))
df.alldata<-rbind(df.alldata,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.alldata<-rbind(df.alldata,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))

## Input brown modules across weeks
df.alldata<-rbind(df.alldata,"11"=list("wk3","MEbrown",corrs.wk3.MEbrown$estimate,corrs.wk3.MEbrown$p.value))

colnames(df.alldata)<-c("CRS Duration","Module","r","p value")

View(df.alldata)


##-----------------------------------------------------------------------------
## Pearson's correlations between module eigenvalues and Residual Avoidance Shelter Zone time
##-----------------------------------------------------------------------------

## Subset dataframe so that we only have the stuff we need

full.table.ResAvoSZ <- full.table %>%
  select(ID, CRSDuration, `ResAvo SZ`, MEturquoise, MEblue, MEbrown)

#View(full.table.CS.ZScore)

## Put into longform for plotting correlations

full.table.CS.ZScore.melt <- melt(full.table.ResAvoSZ, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))

ggplot(full.table.CS.ZScore.melt, aes(x=value, y=`ResAvo SZ`))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Calculate the correlations between MEs and Z Score including CS

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(full.table,CRSDuration=="Cntrl")$`ResAvo SZ`,subset(full.table,CRSDuration=="Cntrl")$MEturquoise)
#corrs.con.MEblue<-cor.test(subset(full.table,CRSDuration=="Cntrl")$`ResAvo SZ`,subset(full.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(full.table,CRSDuration=="Cntrl")$`ResAvo SZ`,subset(full.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk1")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(full.table,CRSDuration=="wk1")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk1")$MEblue)
#corrs.wk1.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk1")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk2")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk2")$MEturquoise)
corrs.wk2.MEblue<-cor.test(subset(full.table,CRSDuration=="wk2")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk2")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk2")$MEbrown)

## Week3
corrs.wk3.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk3")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(full.table,CRSDuration=="wk3")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk3")$MEblue)
corrs.wk3.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk3")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk4")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(full.table,CRSDuration=="wk4")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk4")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk5")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk5")$MEturquoise)
#corrs.wk5.MEblue<-cor.test(subset(full.table,CRSDuration=="wk5")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk5")$MEblue)
#corrs.wk5.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk5")$`ResAvo SZ`,subset(full.table,CRSDuration=="wk5")$MEbrown)


## Control results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)

## Week 2 Results
corrs.wk2.MEturquoise.results <- c(corrs.wk2.MEturquoise$estimate, corrs.wk2.MEturquoise$p.value)
corrs.wk2.MEblue.results <- c(corrs.wk2.MEblue$estimate, corrs.wk2.MEblue$p.value)

## Week 3 Results
corrs.wk3.MEturquoise.results <- c(corrs.wk3.MEturquoise$estimate, corrs.wk3.MEturquoise$p.value)
corrs.wk3.MEblue.results <- c(corrs.wk3.MEblue$estimate, corrs.wk3.MEblue$p.value)
corrs.wk3.MEbrown.results <- c(corrs.wk3.MEbrown$estimate, corrs.wk3.MEbrown$p.value)

## Week 4 Results
corrs.wk4.MEturquoise.results <- c(corrs.wk4.MEturquoise$estimate, corrs.wk4.MEturquoise$p.value)
corrs.wk4.MEblue.results <- c(corrs.wk4.MEblue$estimate, corrs.wk4.MEblue$p.value)

## Week 5 Results
corrs.wk5.MEturquoise.results <- c(corrs.wk5.MEturquoise$estimate, corrs.wk5.MEturquoise$p.value)

## Build a dataframe for the correlation results
df.alldata <- data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.alldata<-rbind(df.alldata,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.alldata<-rbind(df.alldata,"7"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.alldata<-rbind(df.alldata,"8"=list("wk2","MEblue",corrs.wk2.MEblue$estimate,corrs.wk2.MEblue$p.value))
df.alldata<-rbind(df.alldata,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.alldata<-rbind(df.alldata,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))

## Input brown modules across weeks
df.alldata<-rbind(df.alldata,"11"=list("wk3","MEbrown",corrs.wk3.MEbrown$estimate,corrs.wk3.MEbrown$p.value))

colnames(df.alldata)<-c("CRS Duration","Module","r","p value")

View(df.alldata)


##-----------------------------------------------------------------------------
## Pearson's correlations between module eigenvalues and Residual Avoidance  Food Zone time
##-----------------------------------------------------------------------------

## Subset dataframe so that we only have the stuff we need

#View(full.table)

full.table.CS.ZScore <- full.table %>%
  select(ID, CRSDuration, ResAvoFZ, MEturquoise, MEblue, MEbrown)

#View(full.table.CS.ZScore)

## Put into longform for plotting correlations

full.table.CS.ZScore.melt <- melt(full.table.CS.ZScore, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))

ggplot(full.table.CS.ZScore.melt, aes(x=value, y=ResAvoFZ))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Calculate the correlations between MEs and Residual Avoidance (Food Zone)

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(full.table,CRSDuration=="Cntrl")$ResAvoFZ,subset(full.table,CRSDuration=="Cntrl")$MEturquoise)
#corrs.con.MEblue<-cor.test(subset(full.table,CRSDuration=="Cntrl")$ResAvoFZ,subset(full.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(full.table,CRSDuration=="Cntrl")$ResAvoFZ,subset(full.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk1")$ResAvoFZ,subset(full.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(full.table,CRSDuration=="wk1")$ResAvoFZ,subset(full.table,CRSDuration=="wk1")$MEblue)
#corrs.wk1.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk1")$ResAvoFZ,subset(full.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk2")$ResAvoFZ,subset(full.table,CRSDuration=="wk2")$MEturquoise)
corrs.wk2.MEblue<-cor.test(subset(full.table,CRSDuration=="wk2")$ResAvoFZ,subset(full.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk2")$ResAvoFZ,subset(full.table,CRSDuration=="wk2")$MEbrown)

## Week3
corrs.wk3.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk3")$ResAvoFZ,subset(full.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(full.table,CRSDuration=="wk3")$ResAvoFZ,subset(full.table,CRSDuration=="wk3")$MEblue)
corrs.wk3.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk3")$ResAvoFZ,subset(full.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk4")$ResAvoFZ,subset(full.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(full.table,CRSDuration=="wk4")$ResAvoFZ,subset(full.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk4")$ResAvoFZ,subset(full.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(full.table,CRSDuration=="wk5")$ResAvoFZ,subset(full.table,CRSDuration=="wk5")$MEturquoise)
#corrs.wk5.MEblue<-cor.test(subset(full.table,CRSDuration=="wk5")$ResAvoFZ,subset(full.table,CRSDuration=="wk5")$MEblue)
#corrs.wk5.MEbrown<-cor.test(subset(full.table,CRSDuration=="wk5")$ResAvoFZ,subset(full.table,CRSDuration=="wk5")$MEbrown)


## Control results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)

## Week 2 Results
corrs.wk2.MEturquoise.results <- c(corrs.wk2.MEturquoise$estimate, corrs.wk2.MEturquoise$p.value)
corrs.wk2.MEblue.results <- c(corrs.wk2.MEblue$estimate, corrs.wk2.MEblue$p.value)

## Week 3 Results
corrs.wk3.MEturquoise.results <- c(corrs.wk3.MEturquoise$estimate, corrs.wk3.MEturquoise$p.value)
corrs.wk3.MEblue.results <- c(corrs.wk3.MEblue$estimate, corrs.wk3.MEblue$p.value)
corrs.wk3.MEbrown.results <- c(corrs.wk3.MEbrown$estimate, corrs.wk3.MEbrown$p.value)

## Week 4 Results
corrs.wk4.MEturquoise.results <- c(corrs.wk4.MEturquoise$estimate, corrs.wk4.MEturquoise$p.value)
corrs.wk4.MEblue.results <- c(corrs.wk4.MEblue$estimate, corrs.wk4.MEblue$p.value)

## Week 5 Results
corrs.wk5.MEturquoise.results <- c(corrs.wk5.MEturquoise$estimate, corrs.wk5.MEturquoise$p.value)

## Build a dataframe for the correlation results
df.alldata <- data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.alldata<-rbind(df.alldata,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.alldata<-rbind(df.alldata,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.alldata<-rbind(df.alldata,"7"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.alldata<-rbind(df.alldata,"8"=list("wk2","MEblue",corrs.wk2.MEblue$estimate,corrs.wk2.MEblue$p.value))
df.alldata<-rbind(df.alldata,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.alldata<-rbind(df.alldata,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))

## Input brown modules across weeks
df.alldata<-rbind(df.alldata,"11"=list("wk3","MEbrown",corrs.wk3.MEbrown$estimate,corrs.wk3.MEbrown$p.value))

colnames(df.alldata)<-c("CRS Duration","Module","r","p value")

View(df.alldata)















































#rownames(full_wk1_MEs$eigengenes)<-paste("1 wk",rownames(full_wk1_MEs$eigengenes), sep=" ")
#rownames(full_wk2_MEs$eigengenes)<-paste("2 wk",rownames(full_wk2_MEs$eigengenes), sep=" ")
#rownames(full_wk3_MEs$eigengenes)<-paste("3 wk",rownames(full_wk3_MEs$eigengenes), sep=" ")
#rownames(full_wk4_MEs$eigengenes)<-paste("4 wk",rownames(full_wk4_MEs$eigengenes), sep=" ")
#rownames(full_wk5_MEs$eigengenes)<-paste("5 wk",rownames(full_wk5_MEs$eigengenes), sep=" ")
#rownames(full_con_MEs$eigengenes)<-paste("con",rownames(full_con_MEs$eigengenes), sep=" ")

## Extract module eigenvalues

#full.con.MEs <- unlist(full_con_MEs$eigengenes); names(full.con.MEs)<-paste("con-",names(full.con.MEs), sep="")
#full.wk1.MEs <- unlist(full_wk1_MEs$eigengenes); names(full.wk1.MEs)<-paste("wk1-",names(full.wk1.MEs), sep="")
#full.wk2.MEs <- unlist(full_wk2_MEs$eigengenes); names(full.wk2.MEs)<-paste("wk2-",names(full.wk2.MEs), sep="")
#full.wk3.MEs <- unlist(full_wk3_MEs$eigengenes); names(full.wk3.MEs)<-paste("wk3-",names(full.wk3.MEs), sep="")
#full.wk4.MEs <- unlist(full_wk4_MEs$eigengenes); names(full.wk4.MEs)<-paste("wk4-",names(full.wk4.MEs), sep="")
#full.wk5.MEs <- unlist(full_wk5_MEs$eigengenes); names(full.wk5.MEs)<-paste("wk5-",names(full.wk5.MEs), sep="")


## Make separate vectors for each of the modules' eigenvalues

#full.turq <- c(full.con.MEs[str_detect(names(full.con.MEs),'turquoise')], 
                  #full.wk1.MEs[str_detect(names(full.wk1.MEs),'turquoise')],
                  #full.wk2.MEs[str_detect(names(full.wk2.MEs),'turquoise')],
                  #full.wk3.MEs[str_detect(names(full.wk3.MEs),'turquoise')],
                  #full.wk4.MEs[str_detect(names(full.wk4.MEs),'turquoise')],
                  #full.wk5.MEs[str_detect(names(full.wk5.MEs),'turquoise')]
                  #)

#View(full.turq)           
