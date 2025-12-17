#----------------------------------------------------------------------
## Thomas Paper Figures
#----------------------------------------------------------------------
library(ggplot2)
library(readr)
library(tidyverse)
library(dplyr)
library(reshape2)
library(colorspace)
library(sgof)
library(svglite)

setwd("~/Desktop/Data/Thomas Data/SPSS Data/")
alldata_corrs <- read_csv("~/Desktop/Data/Thomas Data/SPSS Data/Thomas_gene_correlation_matrix_ordered.csv")

## Get rid of extra column for some reason
alldata_corrs<-alldata_corrs[,-1]

rownames(alldata_corrs) <- c("GAD67","SST","PV","VIP","GLT1","GFAP","GS", "GPHN","vGLUT","SYN1","PSD95")

view(alldata_corrs)

## Melt Correlation matrix to put it in the right format 
melted_corrs<- melt(as.matrix(alldata_corrs),na.rm=TRUE)
view(melted_corrs)

melted_corrs$Var1<-factor(melted_corrs$Var1,levels=c("GAD67","SST","PV","VIP","GLT1","GFAP","GS", "GPHN","vGLUT","SYN1","PSD95"))

melted_corrs$Var2<-factor(melted_corrs$Var2,levels=c("GAD67","SST","PV","VIP","GLT1","GFAP","GS", "GPHN","vGLUT","SYN1","PSD95"))
  
## Plot Heatmap for Pairwise marker correlations
ggplot(data = melted_corrs, aes(x=`Var1`, y=`Var2`, fill=value)) +
  geom_tile(color="white")+
  scale_fill_gradient2(low="purple4",high="goldenrod",mid="snow",midpoint=0,limit=c(-0.8,0.8),breaks = c(-0.8,-0.6,-0.4,-0.2,0,0.2,0.4,0.6,0.8),name="Coefficient")+
  theme_bw()+
  coord_fixed()

ggsave("~/Desktop/Data/Thomas Data/R Data/corr_heatmap3.svg",width = 8, height = 8)

##------------------------ End script here-----------------------##















#alldata_corrs <- data.frame(alldata_corrs[1:11,])

#    view(alldata_corrs)
#is.data.frame(alldata_corrs)

#rownames(alldata_corrs) <- c("GLT1","GPHN","vGLUT","SYN1","GFAP","GS","GAD67","PSD95","SST","PV","VIP")

#alldata_corrs<-alldata_corrs[,c("GAD67","SST","PV","VIP","GLT1","GFAP","GS", "GPHN","vGLUT","SYN1","PSD95")]
#rownames(alldata_corrs) <- c("GLT1","GPHN","vGLUT","SYN1","GFAP","GS","GAD67","PSD95","SST","PV","VIP")
#alldata_corrs<-alldata_corrs[c("GAD67","SST","PV","VIP","GLT1","GFAP","GS", "GPHN","vGLUT","SYN1","PSD95"),]

#melted_corrs %>%
#  mutate(`Var1` = factor(`Var1`, 
#                     levels=c("GAD67","SST","PV","VIP","GLT1","GFAP","GS", "GPHN","vGLUT","SYN1","PSD95")))

#melted_corrs %>%
#  mutate(`variable` = factor(`Var2`, 
#                   levels=c("GAD67","SST","PV","VIP","GLT1","GFAP","GS", "GPHN","vGLUT","SYN1","PSD95")))

#melted_corrs[order(factor(melted_corrs$Var1,levels=c("GAD67","SST","PV","VIP","GLT1","GFAP","GS", "GPHN","vGLUT","SYN1","PSD95")),factor(melted_corrs$Var2,levels=c("GAD67","SST","PV","VIP","GLT1","GFAP","GS", "GPHN","vGLUT","SYN1","PSD95"))),]

#melted_corrs[order(melted_corrs$Var1,melted_corrs$Var2),]







