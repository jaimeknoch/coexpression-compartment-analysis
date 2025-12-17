#----------------------------------------------------------------------
## Thomas Paper Supplementary Marker x Behaviour Correlation Tables - ALLDATA
#----------------------------------------------------------------------
library(ggplot2)
library(readr)
library(tidyverse)
library(dplyr)
library(sgof)
library(reshape2)

setwd("~/Desktop/Data/Thomas Data/R Data/All Data/Gene Co-expression Analysis/Behavioural Data")
alldata_b_corrs <- read_csv("~/Desktop/Data/Thomas Data/R Data/All Data/Gene Co-expression Analysis/Behavioural Data/Thomas_expression_alldata_behaviour_Zscores.csv")

View(alldata_b_corrs)

## Marker x Behaviour Pairwise Correlations and FDR Corrections


headers <- colnames(alldata_b_corrs)
markers <- headers[3:13]
corrs <- cor.test(x=alldata_b_corrs[], alldata_b_corrs$ZWeightGain, method = "pearson")

weightgain <- for (i in markers) {
  cor.test(x=alldata_b_corrs[alldata_b_corrs$colnames == markers(i)], y=alldata_b_corrs$ZWeightGain, method = "pearson")
}


pcorr <- lapply(levels(zemokeithdata$region), function(q){
  cor.test(x=zemokeithdata[(zemokeithdata$region == q),]$regionvol, y=zemokeithdata[(zemokeithdata$region == q),]$zemo, method="pearson", digits=6)
})



weightgain <- lapply(markers, corrs(q) )

ResAvoFZ <-
ResAvoSZ <-
sucrose <- 

  
## Calculate the adjusted p-values. Note: this output has the p-values ordered, so give it an ordered input and ONLY add it to a table that is ordered by increasing p-values
fdr.p <- BH(melted_corrs_ordered$`value`, alpha = 0.05)

#Append the adjusted p-values to the table with your other values. ONLY ADD Q VALUES TO A TABLE THAT IS SORTED BY p-VALUES
melted_corrs_ordered$q <- fdr.p$Adjusted.pvalues
View(melted_corrs_ordered)

#Re-order that table by row names for convenience

melted_corrs_ordered$Var1<-factor(melted_corrs_ordered$Var1,levels=c("GAD67","SST","PV","VIP","GLT1","GFAP","GS", "GPHN","vGLUT","SYN1","PSD95"))

melted_corrs_ordered$Var2<-factor(melted_corrs_ordered$Var2,levels=c("GAD67","SST","PV","VIP","GLT1","GFAP","GS", "GPHN","vGLUT","SYN1","PSD95"))
View(melted_corrs_ordered)

## Recast the melted table back into a matrix

q_table <- subset(melted_corrs_ordered, -c(melted_corrs_ordered$value))

q_matrix <- dcast(melted_corrs_ordered, melted_corrs_ordered$Var1 ~ melted_corrs_ordered$Var2)
View(q_matrix)



