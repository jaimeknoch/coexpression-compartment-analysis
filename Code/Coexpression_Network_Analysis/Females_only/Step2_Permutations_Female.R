#------------------------------------------------------------------------------
## Thomas CRS Female Data
#------------------------------------------------------------------------------
library(readr)
library(tidyverse)
library(dplyr)
library(reshape2)

## Set the working directory where the data is

setwd("~/Desktop/Data/R Data/Thomas Data/Females")

## Load in behavioural data set

female <- read_csv("~/Desktop/Data/R Data/Thomas Data/Females/Females_ThomasCRS_Behaviour.csv")

## Load in permutation output datasets

load("~/Desktop/Data/R Data/Thomas Data/Females/female_con_Network_construction.rData")
load("~/Desktop/Data/R Data/Thomas Data/Females/female_wk1_Network_construction.rData")
load("~/Desktop/Data/R Data/Thomas Data/Females/female_wk2_Network_construction.rData")
load("~/Desktop/Data/R Data/Thomas Data/Females/female_wk3_Network_construction.rData")
load("~/Desktop/Data/R Data/Thomas Data/Females/female_wk4_Network_construction.rData")
load("~/Desktop/Data/R Data/Thomas Data/Females/female_wk5_Network_construction.rData")


## Extract eigenvalues from list dataframes

female_MEs <- bind_rows(female_con_MEs$eigengenes,female_wk1_MEs$eigengenes,
                        female_wk2_MEs$eigengenes,female_wk3_MEs$eigengenes,
                        female_wk4_MEs$eigengenes,female_wk5_MEs$eigengenes)

#View(female_MEs)


## Make the ID rownames into a character column so that we can inner)_join by the common ID

female_MEs <- rownames_to_column(female_MEs, var = "ID")

#View(female_MEs)

## Inner join the two dataframes to make female table

female.table <- inner_join(female, female_MEs, by = "ID")

#View(female.table)

##-----------------------------------------------------------------------------

## Subset dataframe so that we only have the stuff we need

female.table.new <- female.table %>%
  select(ID, CRSDuration, NoCSZScore, MEturquoise, MEblue, MEbrown)

#View(female.table.new)


## Make data into longform for plotting correlations

female.table.new.melt <- melt(female.table.new, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))

#View(female.table.new.melt)


## Plot correlations 

ggplot(female.table.new.melt, aes(x=value, y=NoCSZScore))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Perform Pearson's correlations between module eigenvalues and behaviour z-scores (without coat state)

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(female.table,CRSDuration=="Cntrl")$NoCSZScore,subset(female.table,CRSDuration=="Cntrl")$MEturquoise)
corrs.con.MEblue<-cor.test(subset(female.table,CRSDuration=="Cntrl")$NoCSZScore,subset(female.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(female.table,CRSDuration=="Cntrl")$NoCSZScore,subset(female.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk1")$NoCSZScore,subset(female.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(female.table,CRSDuration=="wk1")$NoCSZScore,subset(female.table,CRSDuration=="wk1")$MEblue)
#corrs.wk1.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk1")$NoCSZScore,subset(female.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk2")$NoCSZScore,subset(female.table,CRSDuration=="wk2")$MEturquoise)
#corrs.wk2.MEblue<-cor.test(subset(female.table,CRSDuration=="wk2")$NoCSZScore,subset(female.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk2")$NoCSZScore,subset(female.table,CRSDuration=="wk2")$MEbrown)

## Week 3
corrs.wk3.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk3")$NoCSZScore,subset(female.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(female.table,CRSDuration=="wk3")$NoCSZScore,subset(female.table,CRSDuration=="wk3")$MEblue)
#corrs.wk3.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk3")$NoCSZScore,subset(female.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk4")$NoCSZScore,subset(female.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(female.table,CRSDuration=="wk4")$NoCSZScore,subset(female.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk4")$NoCSZScore,subset(female.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk5")$NoCSZScore,subset(female.table,CRSDuration=="wk5")$MEturquoise)
corrs.wk5.MEblue<-cor.test(subset(female.table,CRSDuration=="wk5")$NoCSZScore,subset(female.table,CRSDuration=="wk5")$MEblue)
corrs.wk5.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk5")$NoCSZScore,subset(female.table,CRSDuration=="wk5")$MEbrown)

## Control Results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)
corrs.con.MEblue.results <- c(corrs.con.MEblue$estimate, corrs.con.MEblue$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)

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
corrs.wk5.MEblue.results <- c(corrs.wk5.MEblue$estimate, corrs.wk5.MEblue$p.value)
corrs.wk5.MEbrown.results <- c(corrs.wk5.MEbrown$estimate, corrs.wk5.MEbrown$p.value)


## Build a dataframe for the correlation results
df.f<-data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.f<-rbind(df.f,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.f<-rbind(df.f,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.f<-rbind(df.f,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.f<-rbind(df.f,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.f<-rbind(df.f,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.f<-rbind(df.f,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.f<-rbind(df.f,"7"=list("Cntrl","MEblue",corrs.wk1.MEblue$estimate,corrs.con.MEblue$p.value))
df.f<-rbind(df.f,"8"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.f<-rbind(df.f,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.f<-rbind(df.f,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))
df.f<-rbind(df.f,"11"=list("wk5","MEblue",corrs.wk5.MEblue$estimate,corrs.wk5.MEblue$p.value))

## Input brown modules across weeks
df.f<-rbind(df.f,"12"=list("wk5","MEbrown",corrs.wk5.MEbrown$estimate,corrs.wk5.MEbrown$p.value))


## Give column names
colnames(df.f)<-c("CRS Duration","Module","r","p value")
View(df.f)


##-----------------------------------------------------------------------------
## Pearson's correlations between module eigenvalues and behaviour z-scores (WITH coat state)
##-----------------------------------------------------------------------------

## Subset dataframe so that we only have the stuff we need

#View(female.table)

female.table.ResAvoSZ <- female.table %>%
  select(ID, CRSDuration, TotZScore, MEturquoise, MEblue, MEbrown)

#View(female.table.ResAvoSZ)

## Put into longform for plotting correlations

female.table.ResAvoSZ.melt <- melt(female.table.ResAvoSZ, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))

## Plot correlations 

ggplot(female.table.ResAvoSZ.melt, aes(x=value, y=TotZScore))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Perform Pearson's correlations between module eigenvalues and behaviour z-scores (WITH coat state)

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(female.table,CRSDuration=="Cntrl")$TotZScore,subset(female.table,CRSDuration=="Cntrl")$MEturquoise)
corrs.con.MEblue<-cor.test(subset(female.table,CRSDuration=="Cntrl")$TotZScore,subset(female.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(female.table,CRSDuration=="Cntrl")$TotZScore,subset(female.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk1")$TotZScore,subset(female.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(female.table,CRSDuration=="wk1")$TotZScore,subset(female.table,CRSDuration=="wk1")$MEblue)
#corrs.wk1.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk1")$TotZScore,subset(female.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk2")$TotZScore,subset(female.table,CRSDuration=="wk2")$MEturquoise)
#corrs.wk2.MEblue<-cor.test(subset(female.table,CRSDuration=="wk2")$TotZScore,subset(female.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk2")$TotZScore,subset(female.table,CRSDuration=="wk2")$MEbrown)

## Week 3
corrs.wk3.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk3")$TotZScore,subset(female.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(female.table,CRSDuration=="wk3")$TotZScore,subset(female.table,CRSDuration=="wk3")$MEblue)
#corrs.wk3.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk3")$TotZScore,subset(female.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk4")$TotZScore,subset(female.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(female.table,CRSDuration=="wk4")$TotZScore,subset(female.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk4")$TotZScore,subset(female.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk5")$TotZScore,subset(female.table,CRSDuration=="wk5")$MEturquoise)
corrs.wk5.MEblue<-cor.test(subset(female.table,CRSDuration=="wk5")$TotZScore,subset(female.table,CRSDuration=="wk5")$MEblue)
corrs.wk5.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk5")$TotZScore,subset(female.table,CRSDuration=="wk5")$MEbrown)

## Control Results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)
corrs.con.MEblue.results <- c(corrs.con.MEblue$estimate, corrs.con.MEblue$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)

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
corrs.wk5.MEblue.results <- c(corrs.wk5.MEblue$estimate, corrs.wk5.MEblue$p.value)
corrs.wk5.MEbrown.results <- c(corrs.wk5.MEbrown$estimate, corrs.wk5.MEbrown$p.value)


## Build a dataframe for the correlation results
df.f<-data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.f<-rbind(df.f,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.f<-rbind(df.f,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.f<-rbind(df.f,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.f<-rbind(df.f,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.f<-rbind(df.f,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.f<-rbind(df.f,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.f<-rbind(df.f,"7"=list("Cntrl","MEblue",corrs.wk1.MEblue$estimate,corrs.con.MEblue$p.value))
df.f<-rbind(df.f,"8"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.f<-rbind(df.f,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.f<-rbind(df.f,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))
df.f<-rbind(df.f,"11"=list("wk5","MEblue",corrs.wk5.MEblue$estimate,corrs.wk5.MEblue$p.value))

## Input brown modules across weeks
df.f<-rbind(df.f,"12"=list("wk5","MEbrown",corrs.wk5.MEbrown$estimate,corrs.wk5.MEbrown$p.value))

## Give column names
colnames(df.f)<-c("CRS Duration","Module","r","p value")
View(df.f)


##-----------------------------------------------------------------------------
## Pearson's correlations between module eigenvalues and sucrose preference test
##-----------------------------------------------------------------------------

## Subset dataframe so that we only have the stuff we need

#View(female.table)

female.table.sucrose <- female.table %>%
  select(ID, CRSDuration, Sucrose, MEturquoise, MEblue, MEbrown)

#View(female.table.sucrose)

## Put into longform for plotting correlations

female.table.sucrose.melt <- melt(female.table.sucrose, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))

## Plot correlations 

ggplot(female.table.sucrose.melt, aes(x=value, y=Sucrose))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Perform Pearson's correlations between module eigenvalues and behaviour z-scores (WITH coat state)

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(female.table,CRSDuration=="Cntrl")$Sucrose,subset(female.table,CRSDuration=="Cntrl")$MEturquoise)
corrs.con.MEblue<-cor.test(subset(female.table,CRSDuration=="Cntrl")$Sucrose,subset(female.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(female.table,CRSDuration=="Cntrl")$Sucrose,subset(female.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk1")$Sucrose,subset(female.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(female.table,CRSDuration=="wk1")$Sucrose,subset(female.table,CRSDuration=="wk1")$MEblue)
#corrs.wk1.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk1")$Sucrose,subset(female.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk2")$Sucrose,subset(female.table,CRSDuration=="wk2")$MEturquoise)
#corrs.wk2.MEblue<-cor.test(subset(female.table,CRSDuration=="wk2")$Sucrose,subset(female.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk2")$Sucrose,subset(female.table,CRSDuration=="wk2")$MEbrown)

## Week 3
corrs.wk3.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk3")$Sucrose,subset(female.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(female.table,CRSDuration=="wk3")$Sucrose,subset(female.table,CRSDuration=="wk3")$MEblue)
#corrs.wk3.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk3")$Sucrose,subset(female.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk4")$Sucrose,subset(female.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(female.table,CRSDuration=="wk4")$Sucrose,subset(female.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk4")$Sucrose,subset(female.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk5")$Sucrose,subset(female.table,CRSDuration=="wk5")$MEturquoise)
corrs.wk5.MEblue<-cor.test(subset(female.table,CRSDuration=="wk5")$Sucrose,subset(female.table,CRSDuration=="wk5")$MEblue)
corrs.wk5.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk5")$Sucrose,subset(female.table,CRSDuration=="wk5")$MEbrown)

## Control Results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)
corrs.con.MEblue.results <- c(corrs.con.MEblue$estimate, corrs.con.MEblue$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)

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
corrs.wk5.MEblue.results <- c(corrs.wk5.MEblue$estimate, corrs.wk5.MEblue$p.value)
corrs.wk5.MEbrown.results <- c(corrs.wk5.MEbrown$estimate, corrs.wk5.MEbrown$p.value)


## Build a dataframe for the correlation results
df.f<-data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.f<-rbind(df.f,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.f<-rbind(df.f,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.f<-rbind(df.f,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.f<-rbind(df.f,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.f<-rbind(df.f,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.f<-rbind(df.f,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.f<-rbind(df.f,"7"=list("Cntrl","MEblue",corrs.wk1.MEblue$estimate,corrs.con.MEblue$p.value))
df.f<-rbind(df.f,"8"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.f<-rbind(df.f,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.f<-rbind(df.f,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))
df.f<-rbind(df.f,"11"=list("wk5","MEblue",corrs.wk5.MEblue$estimate,corrs.wk5.MEblue$p.value))

## Input brown modules across weeks
df.f<-rbind(df.f,"12"=list("wk5","MEbrown",corrs.wk5.MEbrown$estimate,corrs.wk5.MEbrown$p.value))


## Give column names
colnames(df.f)<-c("CRS Duration","Module","r","p value")
View(df.f)


##-----------------------------------------------------------------------------
## Pearson's correlations between module eigenvalues and Residual Avoidance (Shelter Zone)
##-----------------------------------------------------------------------------

## Subset dataframe so that we only have the stuff we need

#View(female.table)

female.table.ResAvoSZ <- female.table %>%
  select(ID, CRSDuration, `ResAvo SZ`, MEturquoise, MEblue, MEbrown)

#View(female.table.ResAvoSZ)

## Put into longform for plotting correlations

female.table.ResAvoSZ.melt <- melt(female.table.ResAvoSZ, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))

## Plot correlations 

ggplot(female.table.ResAvoSZ.melt, aes(x=value, y=`ResAvo SZ`))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Perform Pearson's correlations between module eigenvalues and behaviour z-scores (WITH coat state)

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(female.table,CRSDuration=="Cntrl")$`ResAvo SZ`,subset(female.table,CRSDuration=="Cntrl")$MEturquoise)
corrs.con.MEblue<-cor.test(subset(female.table,CRSDuration=="Cntrl")$`ResAvo SZ`,subset(female.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(female.table,CRSDuration=="Cntrl")$`ResAvo SZ`,subset(female.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk1")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(female.table,CRSDuration=="wk1")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk1")$MEblue)
#corrs.wk1.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk1")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk2")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk2")$MEturquoise)
#corrs.wk2.MEblue<-cor.test(subset(female.table,CRSDuration=="wk2")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk2")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk2")$MEbrown)

## Week 3
corrs.wk3.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk3")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(female.table,CRSDuration=="wk3")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk3")$MEblue)
#corrs.wk3.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk3")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk4")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(female.table,CRSDuration=="wk4")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk4")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk5")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk5")$MEturquoise)
corrs.wk5.MEblue<-cor.test(subset(female.table,CRSDuration=="wk5")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk5")$MEblue)
corrs.wk5.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk5")$`ResAvo SZ`,subset(female.table,CRSDuration=="wk5")$MEbrown)

## Control Results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)
corrs.con.MEblue.results <- c(corrs.con.MEblue$estimate, corrs.con.MEblue$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)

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
corrs.wk5.MEblue.results <- c(corrs.wk5.MEblue$estimate, corrs.wk5.MEblue$p.value)
corrs.wk5.MEbrown.results <- c(corrs.wk5.MEbrown$estimate, corrs.wk5.MEbrown$p.value)


## Build a dataframe for the correlation results
df.f<-data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.f<-rbind(df.f,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.f<-rbind(df.f,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.f<-rbind(df.f,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.f<-rbind(df.f,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.f<-rbind(df.f,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.f<-rbind(df.f,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.f<-rbind(df.f,"7"=list("Cntrl","MEblue",corrs.wk1.MEblue$estimate,corrs.con.MEblue$p.value))
df.f<-rbind(df.f,"8"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.f<-rbind(df.f,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.f<-rbind(df.f,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))
df.f<-rbind(df.f,"11"=list("wk5","MEblue",corrs.wk5.MEblue$estimate,corrs.wk5.MEblue$p.value))

## Input brown modules across weeks
df.f<-rbind(df.f,"12"=list("wk5","MEbrown",corrs.wk5.MEbrown$estimate,corrs.wk5.MEbrown$p.value))

## Give column names
colnames(df.f)<-c("CRS Duration","Module","r","p value")
View(df.f)


##-----------------------------------------------------------------------------
## Pearson's correlations between module eigenvalues and Residual Avoidance (Food Zone)
##-----------------------------------------------------------------------------

## Subset dataframe so that we only have the stuff we need

#View(female.table)

female.table.ResAvoFZ <- female.table %>%
  select(ID, CRSDuration, ResAvoFZ, MEturquoise, MEblue, MEbrown)

#View(female.table.ResAvoFZ)

## Put into longform for plotting correlations

female.table.ResAvoFZ.melt <- melt(female.table.ResAvoFZ, measure.vars = c("MEturquoise", "MEblue", "MEbrown"))

## Plot correlations 

ggplot(female.table.ResAvoFZ.melt, aes(x=value, y=ResAvoFZ))+
  geom_point() + geom_smooth(method="lm") +
  facet_grid(col=vars(CRSDuration), row=vars(variable), scales="fixed")


## Perform Pearson's correlations between module eigenvalues and behaviour z-scores (WITH coat state)

## Control Correlations
corrs.con.MEturquoise<-cor.test(subset(female.table,CRSDuration=="Cntrl")$ResAvoFZ,subset(female.table,CRSDuration=="Cntrl")$MEturquoise)
corrs.con.MEblue<-cor.test(subset(female.table,CRSDuration=="Cntrl")$ResAvoFZ,subset(female.table,CRSDuration=="Cntrl")$MEblue)
#corrs.con.MEbrown<-cor.test(subset(female.table,CRSDuration=="Cntrl")$ResAvoFZ,subset(female.table,CRSDuration=="Cntrl")$MEbrown)

## Week 1
corrs.wk1.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk1")$ResAvoFZ,subset(female.table,CRSDuration=="wk1")$MEturquoise)
corrs.wk1.MEblue<-cor.test(subset(female.table,CRSDuration=="wk1")$ResAvoFZ,subset(female.table,CRSDuration=="wk1")$MEblue)
#corrs.wk1.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk1")$ResAvoFZ,subset(female.table,CRSDuration=="wk1")$MEbrown)

## Week 2
corrs.wk2.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk2")$ResAvoFZ,subset(female.table,CRSDuration=="wk2")$MEturquoise)
#corrs.wk2.MEblue<-cor.test(subset(female.table,CRSDuration=="wk2")$ResAvoFZ,subset(female.table,CRSDuration=="wk2")$MEblue)
#corrs.wk2.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk2")$ResAvoFZ,subset(female.table,CRSDuration=="wk2")$MEbrown)

## Week 3
corrs.wk3.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk3")$ResAvoFZ,subset(female.table,CRSDuration=="wk3")$MEturquoise)
corrs.wk3.MEblue<-cor.test(subset(female.table,CRSDuration=="wk3")$ResAvoFZ,subset(female.table,CRSDuration=="wk3")$MEblue)
#corrs.wk3.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk3")$ResAvoFZ,subset(female.table,CRSDuration=="wk3")$MEbrown)

## Week 4
corrs.wk4.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk4")$ResAvoFZ,subset(female.table,CRSDuration=="wk4")$MEturquoise)
corrs.wk4.MEblue<-cor.test(subset(female.table,CRSDuration=="wk4")$ResAvoFZ,subset(female.table,CRSDuration=="wk4")$MEblue)
#corrs.wk4.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk4")$ResAvoFZ,subset(female.table,CRSDuration=="wk4")$MEbrown)

## Week 5
corrs.wk5.MEturquoise<-cor.test(subset(female.table,CRSDuration=="wk5")$ResAvoFZ,subset(female.table,CRSDuration=="wk5")$MEturquoise)
corrs.wk5.MEblue<-cor.test(subset(female.table,CRSDuration=="wk5")$ResAvoFZ,subset(female.table,CRSDuration=="wk5")$MEblue)
corrs.wk5.MEbrown<-cor.test(subset(female.table,CRSDuration=="wk5")$ResAvoFZ,subset(female.table,CRSDuration=="wk5")$MEbrown)

## Control Results
corrs.con.MEturquoise.results <- c(corrs.con.MEturquoise$estimate, corrs.con.MEturquoise$p.value)
corrs.con.MEblue.results <- c(corrs.con.MEblue$estimate, corrs.con.MEblue$p.value)

## Week 1 Results
corrs.wk1.MEturquoise.results <- c(corrs.wk1.MEturquoise$estimate, corrs.wk1.MEturquoise$p.value)
corrs.wk1.MEblue.results <- c(corrs.wk1.MEblue$estimate, corrs.wk1.MEblue$p.value)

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
corrs.wk5.MEblue.results <- c(corrs.wk5.MEblue$estimate, corrs.wk5.MEblue$p.value)
corrs.wk5.MEbrown.results <- c(corrs.wk5.MEbrown$estimate, corrs.wk5.MEbrown$p.value)

## Build a dataframe for the correlation results
df.f<-data.frame(CRSDuration=character(),Module=character(),r=numeric(),pval=numeric())

## Input turquoise modules across weeks
df.f<-rbind(df.f,"1"=list("Cntrl","MEturquoise",corrs.con.MEturquoise$estimate,corrs.con.MEturquoise$p.value))
df.f<-rbind(df.f,"2"=list("wk1","MEturquoise",corrs.wk1.MEturquoise$estimate,corrs.wk1.MEturquoise$p.value))
df.f<-rbind(df.f,"3"=list("wk2","MEturquoise",corrs.wk2.MEturquoise$estimate,corrs.wk2.MEturquoise$p.value))
df.f<-rbind(df.f,"4"=list("wk3","MEturquoise",corrs.wk3.MEturquoise$estimate,corrs.wk3.MEturquoise$p.value))
df.f<-rbind(df.f,"5"=list("wk4","MEturquoise",corrs.wk4.MEturquoise$estimate,corrs.wk4.MEturquoise$p.value))
df.f<-rbind(df.f,"6"=list("wk5","MEturquoise",corrs.wk5.MEturquoise$estimate,corrs.wk5.MEturquoise$p.value))

## Input blue modules across weeks
df.f<-rbind(df.f,"7"=list("Cntrl","MEblue",corrs.wk1.MEblue$estimate,corrs.con.MEblue$p.value))
df.f<-rbind(df.f,"8"=list("wk1","MEblue",corrs.wk1.MEblue$estimate,corrs.wk1.MEblue$p.value))
df.f<-rbind(df.f,"9"=list("wk3","MEblue",corrs.wk3.MEblue$estimate,corrs.wk3.MEblue$p.value))
df.f<-rbind(df.f,"10"=list("wk4","MEblue",corrs.wk4.MEblue$estimate,corrs.wk4.MEblue$p.value))
df.f<-rbind(df.f,"11"=list("wk5","MEblue",corrs.wk5.MEblue$estimate,corrs.wk5.MEblue$p.value))

## Input brown modules across weeks
df.f<-rbind(df.f,"12"=list("wk5","MEbrown",corrs.wk5.MEbrown$estimate,corrs.wk5.MEbrown$p.value))


## Give column names
colnames(df.f)<-c("CRS Duration","Module","r","p value")
View(df.f)






