#------------------------------------------------------------------------------
##  Thomas CRS  Male Data
#------------------------------------------------------------------------------
library(readr)
library(tidyverse)
library(dplyr)
library(reshape2)

## Set the working directory where the data is

setwd("~/Desktop/Data/R Data/Thomas Data/Males")

## Load in behavioural data set

male <- read_csv("~/Desktop/Data/R Data/Thomas Data/Males/Males_ThomasCRS_Behaviour.csv")


## Load in permutation output datasets

m.con <- load("~/Desktop/Data/R Data/Thomas Data/Males/male_con_Network_construction.rData")
m.wk1 <- load("~/Desktop/Data/R Data/Thomas Data/Males/male_wk1_Network_construction.rData")
m.wk2 <- load("~/Desktop/Data/R Data/Thomas Data/Males/male_wk2_Network_construction.rData")
m.wk3 <- load("~/Desktop/Data/R Data/Thomas Data/Males/male_wk3_Network_construction.rData")
m.wk4 <- load("~/Desktop/Data/R Data/Thomas Data/Males/male_wk4_Network_construction.rData")
m.wk5 <- load("~/Desktop/Data/R Data/Thomas Data/Males/male_wk5_Network_construction.rData")

## Extract eigenvalues from list dataframes

male_MEs <- bind_rows(male_con_MEs$eigengenes,male_wk1_MEs$eigengenes,
                      male_wk2_MEs$eigengenes,male_wk3_MEs$eigengenes,
                      male_wk4_MEs$eigengenes,male_wk5_MEs$eigengenes)

#View(male_MEs)

## Make the ID rownames into a character column so that we can inner)_join by the common ID

male_MEs <- rownames_to_column(male_MEs, var = "ID")

#View(male_MEs)

## Inner join the two dataframes to make male table

male.table <- inner_join(male, male_MEs, by = "ID")

#View(male.table)

##-----------------------------------------------------------------------------
## Subset dataframe so that we only have the stuff we need

male.table.new <- male.table %>%
  select(ID, CRSDuration, NoCSZScore, MEturquoise, MEblue, MEbrown)

#View(male.table.new)


## Make data into longform for plotting correlations

male.table.new.melt <- melt(male.table.new, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))


## Plot correlations 

ggplot(male.table.new.melt, aes(x=value, y=NoCSZScore))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Perform Pearson's correlations between module eigenvalues and behaviour z-scores (without coat state)

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(male.table,CRSDuration=="Cntrl")$NoCSZScore,subset(male.table,CRSDuration=="Cntrl")$MEturquoise)
corrs.con.MEblue<-cor.test(subset(male.table,CRSDuration=="Cntrl")$NoCSZScore,subset(male.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(male.table,CRSDuration=="Cntrl")$NoCSZScore,subset(male.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk1")$NoCSZScore,subset(male.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(male.table,CRSDuration=="wk1")$NoCSZScore,subset(male.table,CRSDuration=="wk1")$MEblue)
corrs.wk1.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk1")$NoCSZScore,subset(male.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk2")$NoCSZScore,subset(male.table,CRSDuration=="wk2")$MEturquoise)
#corrs.wk2.MEblue<-cor.test(subset(male.table,CRSDuration=="wk2")$NoCSZScore,subset(male.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk2")$NoCSZScore,subset(male.table,CRSDuration=="wk2")$MEbrown)

## Week 3
corrs.wk3.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk3")$NoCSZScore,subset(male.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(male.table,CRSDuration=="wk3")$NoCSZScore,subset(male.table,CRSDuration=="wk3")$MEblue)
#corrs.wk3.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk3")$NoCSZScore,subset(male.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk4")$NoCSZScore,subset(male.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(male.table,CRSDuration=="wk4")$NoCSZScore,subset(male.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk4")$NoCSZScore,subset(male.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk5")$NoCSZScore,subset(male.table,CRSDuration=="wk5")$MEturquoise)
#corrs.wk5.MEblue<-cor.test(subset(male.table,CRSDuration=="wk5")$NoCSZScore,subset(male.table,CRSDuration=="wk5")$MEblue)
#corrs.wk5.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk5")$NoCSZScore,subset(male.table,CRSDuration=="wk5")$MEbrown)


## Control results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)
corrs.con.MEblue.results <- c(corrs.con.MEblue$estimate, corrs.con.MEblue$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)
corrs.wk1.MEbrown.results <- c(corrs.wk1.MEbrown$estimate, corrs.wk1.MEbrown$p.value)

## Week 2 Results
corrs.wk2.MEturquoise.results <- c(corrs.wk2.MEturquoise$estimate, corrs.wk2.MEturquoise$p.value)

## Week 3 Results
corrs.wk3.MEturquoise.results <- c(corrs.wk3.MEturquoise$estimate, corrs.wk3.MEturquoise$p.value)
corrs.wk3.MEblue.results <- c(corrs.wk3.MEblue$estimate, corrs.wk3.MEblue$p.value)

## Week 4 Results
corrs.wk4.MEturquoise.results <- c(corrs.wk4.MEturquoise$estimate, corrs.wk4.MEturquoise$p.value)
corrs.wk4.MEblue.results <- c(corrs.wk4.MEblue$estimate, corrs.wk4.MEblue$p.value)

## Week 5 Results
corrs.wk5.MEturquoise.results <- c(corrs.wk5.MEturquoise$estimate, corrs.wk5.MEturquoise$p.value)

## Build a dataframe for the correlation results
df.m<-data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.m<-rbind(df.m,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.m<-rbind(df.m,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.m<-rbind(df.m,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.m<-rbind(df.m,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.m<-rbind(df.m,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.m<-rbind(df.m,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.m<-rbind(df.m,"7"=list("Cntrl","MEblue",corrs.con.MEblue$estimate,corrs.con.MEblue$p.value))
df.m<-rbind(df.m,"8"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.m<-rbind(df.m,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.m<-rbind(df.m,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))

## Input brown modules across weeks
df.m<-rbind(df.m,"11"=list("wk1","MEbrown",corrs.wk1.MEbrown$estimate,corrs.wk1.MEbrown$p.value))

colnames(df.m)<-c("CRS Duration","Module","r","p value")
View(df.m)


##-----------------------------------------------------------------------------
## Pearson's correlations between module eigenvalues and behaviour z-scores (WITH coat state)
##-----------------------------------------------------------------------------

# Subset dataframe so that we only have the stuff we need

male.table.CS.ZScore <- male.table %>%
  select(ID, CRSDuration, TotZScore, MEturquoise, MEblue, MEbrown)

#View(male.table.new)


## Make data into longform for plotting correlations

male.table.CS.ZScore.melt <- melt(male.table.CS.ZScore, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))


## Plot correlations 

ggplot(male.table.CS.ZScore.melt, aes(x=value, y=TotZScore))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Perform Pearson's correlations between module eigenvalues and behaviour z-scores (WITH coat state)

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(male.table,CRSDuration=="Cntrl")$TotZScore,subset(male.table,CRSDuration=="Cntrl")$MEturquoise)
corrs.con.MEblue<-cor.test(subset(male.table,CRSDuration=="Cntrl")$TotZScore,subset(male.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(male.table,CRSDuration=="Cntrl")$TotZScore,subset(male.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk1")$TotZScore,subset(male.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(male.table,CRSDuration=="wk1")$TotZScore,subset(male.table,CRSDuration=="wk1")$MEblue)
corrs.wk1.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk1")$TotZScore,subset(male.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk2")$TotZScore,subset(male.table,CRSDuration=="wk2")$MEturquoise)
#corrs.wk2.MEblue<-cor.test(subset(male.table,CRSDuration=="wk2")$TotZScore,subset(male.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk2")$TotZScore,subset(male.table,CRSDuration=="wk2")$MEbrown)

## Week 3
corrs.wk3.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk3")$TotZScore,subset(male.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(male.table,CRSDuration=="wk3")$TotZScore,subset(male.table,CRSDuration=="wk3")$MEblue)
#corrs.wk3.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk3")$TotZScore,subset(male.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk4")$TotZScore,subset(male.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(male.table,CRSDuration=="wk4")$TotZScore,subset(male.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk4")$TotZScore,subset(male.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk5")$TotZScore,subset(male.table,CRSDuration=="wk5")$MEturquoise)
#corrs.wk5.MEblue<-cor.test(subset(male.table,CRSDuration=="wk5")$TotZScore,subset(male.table,CRSDuration=="wk5")$MEblue)
#corrs.wk5.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk5")$TotZScore,subset(male.table,CRSDuration=="wk5")$MEbrown)


## Control results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)
corrs.con.MEblue.results <- c(corrs.con.MEblue$estimate, corrs.con.MEblue$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)
corrs.wk1.MEbrown.results <- c(corrs.wk1.MEbrown$estimate, corrs.wk1.MEbrown$p.value)

## Week 2 Results
corrs.wk2.MEturquoise.results <- c(corrs.wk2.MEturquoise$estimate, corrs.wk2.MEturquoise$p.value)

## Week 3 Results
corrs.wk3.MEturquoise.results <- c(corrs.wk3.MEturquoise$estimate, corrs.wk3.MEturquoise$p.value)
corrs.wk3.MEblue.results <- c(corrs.wk3.MEblue$estimate, corrs.wk3.MEblue$p.value)

## Week 4 Results
corrs.wk4.MEturquoise.results <- c(corrs.wk4.MEturquoise$estimate, corrs.wk4.MEturquoise$p.value)
corrs.wk4.MEblue.results <- c(corrs.wk4.MEblue$estimate, corrs.wk4.MEblue$p.value)

## Week 5 Results
corrs.wk5.MEturquoise.results <- c(corrs.wk5.MEturquoise$estimate, corrs.wk5.MEturquoise$p.value)

## Build a dataframe for the correlation results
df.m<-data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.m<-rbind(df.m,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.m<-rbind(df.m,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.m<-rbind(df.m,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.m<-rbind(df.m,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.m<-rbind(df.m,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.m<-rbind(df.m,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.m<-rbind(df.m,"7"=list("Cntrl","MEblue",corrs.con.MEblue$estimate,corrs.con.MEblue$p.value))
df.m<-rbind(df.m,"8"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.m<-rbind(df.m,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.m<-rbind(df.m,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))

## Input brown modules across weeks
df.m<-rbind(df.m,"11"=list("wk1","MEbrown",corrs.wk1.MEbrown$estimate,corrs.wk1.MEbrown$p.value))

colnames(df.m)<-c("CRS Duration","Module","r","p value")
View(df.m)


##-----------------------------------------------------------------------------
## Pearson's correlations between module eigenvalues and Sucrose Preference Test
##-----------------------------------------------------------------------------

# Subset dataframe so that we only have the stuff we need

male.table.sucrose <- male.table %>%
  select(ID, CRSDuration, Sucrose, MEturquoise, MEblue, MEbrown)

#View(male.table.new)


## Make data into longform for plotting correlations

male.table.sucrose.melt <- melt(male.table.sucrose, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))


## Plot correlations 

ggplot(male.table.sucrose.melt, aes(x=value, y=Sucrose))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Perform Pearson's correlations between module eigenvalues and behaviour z-scores (WITH coat state)

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(male.table,CRSDuration=="Cntrl")$Sucrose,subset(male.table,CRSDuration=="Cntrl")$MEturquoise)
corrs.con.MEblue<-cor.test(subset(male.table,CRSDuration=="Cntrl")$Sucrose,subset(male.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(male.table,CRSDuration=="Cntrl")$Sucrose,subset(male.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk1")$Sucrose,subset(male.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(male.table,CRSDuration=="wk1")$Sucrose,subset(male.table,CRSDuration=="wk1")$MEblue)
corrs.wk1.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk1")$Sucrose,subset(male.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk2")$Sucrose,subset(male.table,CRSDuration=="wk2")$MEturquoise)
#corrs.wk2.MEblue<-cor.test(subset(male.table,CRSDuration=="wk2")$Sucrose,subset(male.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk2")$Sucrose,subset(male.table,CRSDuration=="wk2")$MEbrown)

## Week 3
corrs.wk3.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk3")$Sucrose,subset(male.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(male.table,CRSDuration=="wk3")$Sucrose,subset(male.table,CRSDuration=="wk3")$MEblue)
#corrs.wk3.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk3")$Sucrose,subset(male.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk4")$Sucrose,subset(male.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(male.table,CRSDuration=="wk4")$Sucrose,subset(male.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk4")$Sucrose,subset(male.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk5")$Sucrose,subset(male.table,CRSDuration=="wk5")$MEturquoise)
#corrs.wk5.MEblue<-cor.test(subset(male.table,CRSDuration=="wk5")$Sucrose,subset(male.table,CRSDuration=="wk5")$MEblue)
#corrs.wk5.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk5")$Sucrose,subset(male.table,CRSDuration=="wk5")$MEbrown)


## Control results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)
corrs.con.MEblue.results <- c(corrs.con.MEblue$estimate, corrs.con.MEblue$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)
corrs.wk1.MEbrown.results <- c(corrs.wk1.MEbrown$estimate, corrs.wk1.MEbrown$p.value)

## Week 2 Results
corrs.wk2.MEturquoise.results <- c(corrs.wk2.MEturquoise$estimate, corrs.wk2.MEturquoise$p.value)

## Week 3 Results
corrs.wk3.MEturquoise.results <- c(corrs.wk3.MEturquoise$estimate, corrs.wk3.MEturquoise$p.value)
corrs.wk3.MEblue.results <- c(corrs.wk3.MEblue$estimate, corrs.wk3.MEblue$p.value)

## Week 4 Results
corrs.wk4.MEturquoise.results <- c(corrs.wk4.MEturquoise$estimate, corrs.wk4.MEturquoise$p.value)
corrs.wk4.MEblue.results <- c(corrs.wk4.MEblue$estimate, corrs.wk4.MEblue$p.value)

## Week 5 Results
corrs.wk5.MEturquoise.results <- c(corrs.wk5.MEturquoise$estimate, corrs.wk5.MEturquoise$p.value)

## Build a dataframe for the correlation results
df.m<-data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.m<-rbind(df.m,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.m<-rbind(df.m,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.m<-rbind(df.m,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.m<-rbind(df.m,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.m<-rbind(df.m,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.m<-rbind(df.m,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.m<-rbind(df.m,"7"=list("Cntrl","MEblue",corrs.con.MEblue$estimate,corrs.con.MEblue$p.value))
df.m<-rbind(df.m,"8"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.m<-rbind(df.m,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.m<-rbind(df.m,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))

## Input brown modules across weeks
df.m<-rbind(df.m,"11"=list("wk1","MEbrown",corrs.wk1.MEbrown$estimate,corrs.wk1.MEbrown$p.value))

colnames(df.m)<-c("CRS Duration","Module","r","p value")
View(df.m)


##-----------------------------------------------------------------------------
## Pearson's correlations between module eigenvalues and Residual Avoidance (Shelter Zone)
##-----------------------------------------------------------------------------

# Subset dataframe so that we only have the stuff we need

male.table.ResAvoSZ <- male.table %>%
  select(ID, CRSDuration, `ResAvo SZ`, MEturquoise, MEblue, MEbrown)

#View(male.table.new)


## Make data into longform for plotting correlations

male.table.ResAvoSZ.melt <- melt(male.table.ResAvoSZ, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))


## Plot correlations 

ggplot(male.table.ResAvoSZ.melt, aes(x=value, y=`ResAvo SZ`))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Perform Pearson's correlations between module eigenvalues and behaviour z-scores (WITH coat state)

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(male.table,CRSDuration=="Cntrl")$`ResAvo SZ`,subset(male.table,CRSDuration=="Cntrl")$MEturquoise)
corrs.con.MEblue<-cor.test(subset(male.table,CRSDuration=="Cntrl")$`ResAvo SZ`,subset(male.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(male.table,CRSDuration=="Cntrl")$`ResAvo SZ`,subset(male.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk1")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(male.table,CRSDuration=="wk1")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk1")$MEblue)
corrs.wk1.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk1")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk2")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk2")$MEturquoise)
#corrs.wk2.MEblue<-cor.test(subset(male.table,CRSDuration=="wk2")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk2")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk2")$MEbrown)

## Week 3
corrs.wk3.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk3")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(male.table,CRSDuration=="wk3")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk3")$MEblue)
#corrs.wk3.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk3")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk4")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(male.table,CRSDuration=="wk4")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk4")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk5")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk5")$MEturquoise)
#corrs.wk5.MEblue<-cor.test(subset(male.table,CRSDuration=="wk5")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk5")$MEblue)
#corrs.wk5.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk5")$`ResAvo SZ`,subset(male.table,CRSDuration=="wk5")$MEbrown)


## Control results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)
corrs.con.MEblue.results <- c(corrs.con.MEblue$estimate, corrs.con.MEblue$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)
corrs.wk1.MEbrown.results <- c(corrs.wk1.MEbrown$estimate, corrs.wk1.MEbrown$p.value)

## Week 2 Results
corrs.wk2.MEturquoise.results <- c(corrs.wk2.MEturquoise$estimate, corrs.wk2.MEturquoise$p.value)

## Week 3 Results
corrs.wk3.MEturquoise.results <- c(corrs.wk3.MEturquoise$estimate, corrs.wk3.MEturquoise$p.value)
corrs.wk3.MEblue.results <- c(corrs.wk3.MEblue$estimate, corrs.wk3.MEblue$p.value)

## Week 4 Results
corrs.wk4.MEturquoise.results <- c(corrs.wk4.MEturquoise$estimate, corrs.wk4.MEturquoise$p.value)
corrs.wk4.MEblue.results <- c(corrs.wk4.MEblue$estimate, corrs.wk4.MEblue$p.value)

## Week 5 Results
corrs.wk5.MEturquoise.results <- c(corrs.wk5.MEturquoise$estimate, corrs.wk5.MEturquoise$p.value)

## Build a dataframe for the correlation results
df.m<-data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.m<-rbind(df.m,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.m<-rbind(df.m,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.m<-rbind(df.m,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.m<-rbind(df.m,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.m<-rbind(df.m,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.m<-rbind(df.m,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.m<-rbind(df.m,"7"=list("Cntrl","MEblue",corrs.con.MEblue$estimate,corrs.con.MEblue$p.value))
df.m<-rbind(df.m,"8"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.m<-rbind(df.m,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.m<-rbind(df.m,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))

## Input brown modules across weeks
df.m<-rbind(df.m,"11"=list("wk1","MEbrown",corrs.wk1.MEbrown$estimate,corrs.wk1.MEbrown$p.value))

colnames(df.m)<-c("CRS Duration","Module","r","p value")
View(df.m)


##-----------------------------------------------------------------------------
## Pearson's correlations between module eigenvalues and Residual Avoidance (Food Zone)
##-----------------------------------------------------------------------------

## Subset dataframe so that we only have the stuff we need

male.table.ResAvoFZ <- male.table %>%
  select(ID, CRSDuration, ResAvoFZ, MEturquoise, MEblue, MEbrown)

#View(male.table.new)


## Make data into longform for plotting correlations

male.table.ResAvoFZ.melt <- melt(male.table.ResAvoFZ, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))


## Plot correlations 

ggplot(male.table.ResAvoFZ.melt, aes(x=value, y=ResAvoFZ))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Perform Pearson's correlations between module eigenvalues and behaviour z-scores (WITH coat state)

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(male.table,CRSDuration=="Cntrl")$ResAvoFZ,subset(male.table,CRSDuration=="Cntrl")$MEturquoise)
corrs.con.MEblue<-cor.test(subset(male.table,CRSDuration=="Cntrl")$ResAvoFZ,subset(male.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(male.table,CRSDuration=="Cntrl")$ResAvoFZ,subset(male.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk1")$ResAvoFZ,subset(male.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(male.table,CRSDuration=="wk1")$ResAvoFZ,subset(male.table,CRSDuration=="wk1")$MEblue)
corrs.wk1.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk1")$ResAvoFZ,subset(male.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk2")$ResAvoFZ,subset(male.table,CRSDuration=="wk2")$MEturquoise)
#corrs.wk2.MEblue<-cor.test(subset(male.table,CRSDuration=="wk2")$ResAvoFZ,subset(male.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk2")$ResAvoFZ,subset(male.table,CRSDuration=="wk2")$MEbrown)

## Week 3
corrs.wk3.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk3")$ResAvoFZ,subset(male.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(male.table,CRSDuration=="wk3")$ResAvoFZ,subset(male.table,CRSDuration=="wk3")$MEblue)
#corrs.wk3.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk3")$ResAvoFZ,subset(male.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk4")$ResAvoFZ,subset(male.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(male.table,CRSDuration=="wk4")$ResAvoFZ,subset(male.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk4")$ResAvoFZ,subset(male.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(male.table,CRSDuration=="wk5")$ResAvoFZ,subset(male.table,CRSDuration=="wk5")$MEturquoise)
#corrs.wk5.MEblue<-cor.test(subset(male.table,CRSDuration=="wk5")$ResAvoFZ,subset(male.table,CRSDuration=="wk5")$MEblue)
#corrs.wk5.MEbrown<-cor.test(subset(male.table,CRSDuration=="wk5")$ResAvoFZ,subset(male.table,CRSDuration=="wk5")$MEbrown)


## Control results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)
corrs.con.MEblue.results <- c(corrs.con.MEblue$estimate, corrs.con.MEblue$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)
corrs.wk1.MEbrown.results <- c(corrs.wk1.MEbrown$estimate, corrs.wk1.MEbrown$p.value)

## Week 2 Results
corrs.wk2.MEturquoise.results <- c(corrs.wk2.MEturquoise$estimate, corrs.wk2.MEturquoise$p.value)

## Week 3 Results
corrs.wk3.MEturquoise.results <- c(corrs.wk3.MEturquoise$estimate, corrs.wk3.MEturquoise$p.value)
corrs.wk3.MEblue.results <- c(corrs.wk3.MEblue$estimate, corrs.wk3.MEblue$p.value)

## Week 4 Results
corrs.wk4.MEturquoise.results <- c(corrs.wk4.MEturquoise$estimate, corrs.wk4.MEturquoise$p.value)
corrs.wk4.MEblue.results <- c(corrs.wk4.MEblue$estimate, corrs.wk4.MEblue$p.value)

## Week 5 Results
corrs.wk5.MEturquoise.results <- c(corrs.wk5.MEturquoise$estimate, corrs.wk5.MEturquoise$p.value)

## Build a dataframe for the correlation results
df.m<-data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.m<-rbind(df.m,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.m<-rbind(df.m,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.m<-rbind(df.m,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.m<-rbind(df.m,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.m<-rbind(df.m,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.m<-rbind(df.m,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.m<-rbind(df.m,"7"=list("Cntrl","MEblue",corrs.con.MEblue$estimate,corrs.con.MEblue$p.value))
df.m<-rbind(df.m,"8"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.m<-rbind(df.m,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.m<-rbind(df.m,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))

## Input brown modules across weeks
df.m<-rbind(df.m,"11"=list("wk1","MEbrown",corrs.wk1.MEbrown$estimate,corrs.wk1.MEbrown$p.value))

colnames(df.m)<-c("CRS Duration","Module","r","p value")
View(df.m)



