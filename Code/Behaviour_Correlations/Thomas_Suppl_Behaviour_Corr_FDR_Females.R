#----------------------------------------------------------------------
## Thomas Paper Supplementary Marker x Behaviour Correlation Tables - FEMALES
#----------------------------------------------------------------------
library(ggplot2)
library(readr)
library(tidyverse)
library(dplyr)
library(sgof)
library(reshape2)

setwd("~/Desktop/Data/Thomas Data/R Data/Females")
f_b_corrs <- read_csv("Thomas_expression_females_behaviour_Zscores.csv")

View(f_b_corrs)

## Weight Gain Correlations
WeightGain.estimates=c();
WeightGain.pvalues=c();
headers <- colnames(f_b_corrs)
markers <- headers[3:13]

for (i in markers){
  test <- cor.test(x=f_b_corrs[[i]], y=f_b_corrs$WeightGain, method = "pearson")
  WeightGain.estimates[i] = test$estimate
  WeightGain.pvalues[i] = test$p.value
}

View(WeightGain.estimates)

## Residual Avoidance Food Zone Correlations
ResAvoFZ.estimates=c();
ResAvoFZ.pvalues=c();

for (i in markers){
  test <- cor.test(x=f_b_corrs[[i]], y=f_b_corrs$ResAvoFZ, method = "pearson")
  ResAvoFZ.estimates[i] = test$estimate
  ResAvoFZ.pvalues[i] = test$p.value
}

## Residual Avoidance Shelter Zone Correlations
ResAvoSZ.estimates=c();
ResAvoSZ.pvalues=c();

for (i in markers){
  test <- cor.test(x=f_b_corrs[[i]], y=f_b_corrs$`ResAvo SZ`, method = "pearson")
  ResAvoSZ.estimates[i] = test$estimate
  ResAvoSZ.pvalues[i] = test$p.value
}

## Sucrose Test Correlations
Sucrose.estimates=c();
Sucrose.pvalues=c();

for (i in markers){
  test <- cor.test(x=f_b_corrs[[i]], y=f_b_corrs$Sucrose, method = "pearson")
  Sucrose.estimates[i] = test$estimate
  Sucrose.pvalues[i] = test$p.value
}

## Total Z-Emotionality Score Correlations
tot.estimates=c();
tot.pvalues=c();

for (i in markers){
  test <- cor.test(x=f_b_corrs[[i]], y=f_b_corrs$`Z-Score`, method = "pearson")
  tot.estimates[i] = test$estimate
  tot.pvalues[i] = test$p.value
}

#Sort them according the p-values from smallest to largest (matches the FDR function)
WeightGain.ordered <- WeightGain.pvalues[order(WeightGain.pvalues)]
ResAvoFZ.ordered <- ResAvoFZ.pvalues[order(ResAvoFZ.pvalues)]
ResAvoSZ.ordered <- ResAvoSZ.pvalues[order(ResAvoSZ.pvalues)]
Sucrose.ordered <- Sucrose.pvalues[order(Sucrose.pvalues)]
tot.ordered <- tot.pvalues[order(tot.pvalues)]

## Calculate the adjusted p-values. Note: this output has the p-values ordered, so give it an ordered input and ONLY add it to a table that is ordered by increasing p-values
fdr.wg <- BH(WeightGain.ordered, alpha = 0.05)
fdr.fz <- BH(ResAvoFZ.ordered, alpha = 0.05)
fdr.sz <- BH(ResAvoSZ.ordered, alpha = 0.05)
fdr.suc <- BH(Sucrose.ordered, alpha = 0.05)
fdr.tot <- BH(tot.ordered, alpha = 0.05)

#Append the adjusted p-values to the table with your other values. ONLY ADD Q VALUES TO A TABLE THAT IS SORTED BY p-VALUES
WeightGain.orderedq <- fdr.wg$Adjusted.pvalues
#View(WeightGain.ordered)

ResAvoFZ.orderedq <- fdr.fz$Adjusted.pvalues
#View(ResAvoFZ.ordered)

ResAvoSZ.orderedq <- fdr.sz$Adjusted.pvalues
#View(ResAvoSZ.ordered)

Sucrose.orderedq <- fdr.suc$Adjusted.pvalues
#View(Sucrose.ordered)

tot.orderedq <- fdr.tot$Adjusted.pvalues

## Order the tables the same way as the correlations so we can put them together

#origin_order <- c("ZGlt1","ZGphn","ZVGlut","ZSyn1","ZGfap","ZGs","ZGad67","ZPsd95","ZSst","ZPv")

## Re-organize the vectors into a table for convenience -- pvalues and q values
wg.results <- cbind(WeightGain.ordered,WeightGain.orderedq)
ResAvoFZ.results <- cbind(ResAvoFZ.ordered,ResAvoFZ.orderedq)
ResAvoSZ.results <- cbind(ResAvoSZ.ordered,ResAvoSZ.orderedq)
suc.results <- cbind(Sucrose.ordered,Sucrose.orderedq)
tot.results <-cbind(tot.ordered,tot.orderedq)


View(wg.results)
View(ResAvoFZ.results)
View(ResAvoSZ.results)
View(suc.results)
View(tot.results)

##Correlation r Values seperately because ordering them is a pain

View(WeightGain.estimates)
View(ResAvoFZ.estimates)
View(ResAvoSZ.estimates)
View(Sucrose.estimates)
View(tot.estimates)



