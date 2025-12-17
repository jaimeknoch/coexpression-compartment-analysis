#------------------------------------------------------------------------------
## PCA Analysis of Gene Expression data for Thomas Paper
## September 4th, 2020
#------------------------------------------------------------------------------
## Load required packages

library(tidyverse)
library(dplyr)
library(rmarkdown)
library(car)
library(ggplot2)
library(plotly)
library(colorspace)
library(RColorBrewer)

## Set the working directory where the data is and load in the data

setwd("~/Desktop/Data/Thomas Data/R Data/All Data/Gene Co-expression Analysis/Behavioural Data")
pca.data <- read.csv("Thomas_PCA_Genes_Stress_wideform.csv", stringsAsFactors = TRUE)
View(pca.data)

## Tell R to keep the CRS duration in the same order

pca.data <- pca.data %>%
  mutate(CRS.Duration = factor(CRS.Duration,
                        levels = c("Cntrl","1 wk","2 wk","3 wk","4 wk","5 wk")))

View(pca.data)

#-------------------------------------------------------------------------------
## Run PCA analysis on all data (scale() z-scores the data beforehand)

pca.results.all <- prcomp(pca.data[,4:14], scale = TRUE, center = TRUE)

view(pca.results.all$x)
pca.results.all

pca.plot <- as.data.frame(pca.results.all$x[,1:3])

is.data.frame(pca.plot)

pca.plot <- cbind(pca.data[,1:3], pca.plot)

View(pca.plot)

## Run PCA analysis on Male data

pca.data.M <- subset(pca.data, pca.data$Sex == "M")

pca.results.M <- prcomp(pca.data.M[,4:14], scale = TRUE, center = TRUE)

View(pca.results.M$x)
pca.results.M

pca.plot.M <- as.data.frame(pca.results.M$x[,1:3])

is.data.frame(pca.plot.M)

pca.plot.M <- cbind(pca.data.M[,1:3], pca.plot.M)

View(pca.plot.M)

## Run PCA analysis on Female data

pca.data.F <- subset(pca.data, pca.data$Sex == "F")

pca.results.F <- prcomp(pca.data.F[,4:14], scale = TRUE, center = TRUE)

View(pca.results.F$x)
pca.results.F

pca.plot.F <- as.data.frame(pca.results.F$x[,1:3])

is.data.frame(pca.plot.F)

pca.plot.F <- cbind(pca.data.F[,1:3], pca.plot.F)

View(pca.plot.F)

#------------------------------------------------------------------------------
## 3-D plotting for whole data
  
pal <- choose_palette()

plot_ly(x=pca.plot$PC1, y=pca.plot$PC2, z=pca.plot$PC3,type="scatter3d",mode="markers",color=pca.plot$CRS.Duration,colors=pal(6),marker=list(size=6)) %>%layout(
    title="Whole Data PCA",
    scene=list(
      xaxis = list(backgroundcolor="white",
                   gridcolor="rgb(200,200,200)",
                   showbackground=TRUE,
                   zerolinecolor="black",
                   gridwidth=2,
                   zerolinewidth=2,
                   tickfont=list(size=14),
                   title="PC1",
                   font=list(size=20)),
      yaxis = list(backgroundcolor="white",
                   gridcolor="rgb(200,200,200)",
                   showbackground=TRUE,
                   zerolinecolor="black",
                   gridwidth=2,
                   zerolinewidth=2,
                   tickfont=list(size=14),
                   title="PC2",
                   font=list(size=20)),
      zaxis = list(backgroundcolor="white",
                   gridcolor="rgb(200,200,200)",
                   showbackground=TRUE,
                   zerolinecolor="black",
                   gridwidth=2,
                   zerolinewidth=2,
                   tickfont=list(size=14),
                   title="PC3",
                   font=list(size=20)))
  )

#export(, file="Thomas_PCA_3d.svg", selenium=RSelenium::rsDriver(browser = "chrome"))

#text= ~paste(pca.plot$ID,pca.plot$Sex),

## 3-D Plotting for Male Data

pal.M <- choose_palette()

plot_ly(x=pca.plot.M$PC1, y=pca.plot.M$PC2, z=pca.plot.M$PC3,type="scatter3d",mode="markers",color=pca.plot.M$CRS.Duration,colors=pal(6),marker=list(size=6)) %>%layout(
  title="Male Data PCA",
  scene=list(
    xaxis = list(backgroundcolor="white",
                 gridcolor="rgb(200,200,200)",
                 showbackground=TRUE,
                 zerolinecolor="black",
                 gridwidth=2,
                 zerolinewidth=2,
                 tickfont=list(size=14),
                 title="PC1",
                 font=list(size=20)),
    yaxis = list(backgroundcolor="white",
                 gridcolor="rgb(200,200,200)",
                 showbackground=TRUE,
                 zerolinecolor="black",
                 gridwidth=2,
                 zerolinewidth=2,
                 tickfont=list(size=14),
                 title="PC2",
                 font=list(size=20)),
    zaxis = list(backgroundcolor="white",
                 gridcolor="rgb(200,200,200)",
                 showbackground=TRUE,
                 zerolinecolor="black",
                 gridwidth=2,
                 zerolinewidth=2,
                 tickfont=list(size=14),
                 title="PC3",
                 font=list(size=20)))
)

## 3-D Plotting for Female Data

pal.F <- choose_palette()

plot_ly(x=pca.plot.F$PC1, y=pca.plot.F$PC2, z=pca.plot.F$PC3,type="scatter3d",mode="markers",color=pca.plot.F$CRS.Duration,colors=pal(6),marker=list(size=6)) %>%layout(
  title="Female Data PCA",
  scene=list(
    xaxis = list(backgroundcolor="white",
                 gridcolor="rgb(200,200,200)",
                 showbackground=TRUE,
                 zerolinecolor="black",
                 gridwidth=2,
                 zerolinewidth=2,
                 tickfont=list(size=14),
                 title="PC1",
                 font=list(size=20)),
    yaxis = list(backgroundcolor="white",
                 gridcolor="rgb(200,200,200)",
                 showbackground=TRUE,
                 zerolinecolor="black",
                 gridwidth=2,
                 zerolinewidth=2,
                 tickfont=list(size=14),
                 title="PC2",
                 font=list(size=20)),
    zaxis = list(backgroundcolor="white",
                 gridcolor="rgb(200,200,200)",
                 showbackground=TRUE,
                 zerolinecolor="black",
                 gridwidth=2,
                 zerolinewidth=2,
                 tickfont=list(size=14),
                 title="PC3",
                 font=list(size=20)))
)

#----------------------------------------------------------------------------
## Top 5 PCAs correlations with behavioural Z-score
setwd("~/Desktop/Data/Thomas Data/SPSS Data")

spss.pca <- read.csv("~/Desktop/Data/Thomas Data/SPSS Data/SPSS_PCA_Sucrose_Zscore.csv")

View(spss.pca)

## PC1 correlation with behaviour
pcorr <- cor.test(spss.pca$FAC1, spss.pca$Sucrose, method="pearson")

pcorr


## Plot model with sexes as coloured points
  ggplot(spss.pca, aes(x=FAC1, y=Sucrose)) + #facet_wrap( ~ Sex) + #, scales = "free_x") +
    geom_point() +
    stat_smooth(method="lm", se=FALSE) + ggtitle("PC1 and Sucrose Preference") +
    labs(x='PC1', y='Sucrose Preference') + 
    theme(plot.title = element_text(size=12, face="bold"),
          axis.title=element_text(face='bold',size=12),
          panel.grid=element_blank(),
          panel.background=element_blank(),
          axis.line=element_line())



#-------------------------------------------------------------------------------
## Longform work
#-------------------------------------------------------------------------------

#levels(pca.data$Gene)

## Z-Score the gene counts for PCA

#z.score <- lapply(levels(pca.data$Gene), function(x){
#scale(pca.data[(pca.data$Gene == x),]$Expression, center=TRUE, scale=TRUE)
#})

#View(z.score)

#z.score2 <- unlist(z.score)

#pca.data$zscore <- z.score2

#View(pca.data)

## Check that the scale function is doing the correct calculations

#z.test <- subset(pca.data, pca.data$Gene == "Vglut")

#z.test
#z.test <- z.test %>%
#mutate(zscore.test = (Expression - mean(Expression))/sd(Expression))

#View(z.test)

## Check that the z-score column is in the right order after the factor definition

#z.score[[4]]

#is.data.frame(pca.data)

#-------------------------------------------------------------------------------
## Gene expression z-score values using for loops
#-------------------------------------------------------------------------------

#for (i in 4:14) {
  #pca.data[,i] <- scale(pca.data[,i], scale = TRUE, center = FALSE)
#}

## Check that the mean is 0
#sapply(pca.data[,4:14], mean)

#View(pca.data)

## Gene expression z-score values for males

#pca.data.M <- subset(pca.data, pca.data$Sex == "M")

#for (i in 4:14) {
  #pca.data.M[,i] <- scale(pca.data.M[,i], scale = TRUE, center = FALSE)
#}

## Check that the mean is 0
#sapply(pca.data.M[,4:14], mean)

#View(pca.data.M)

## Gene expression z-score values for females

#pca.data.F <- subset(pca.data, pca.data$Sex == "F")

#for (i in 4:14) {
  #pca.data.F[,i] <- scale(pca.data.F[,i], scale = TRUE, center = FALSE)
#}

## Check that the mean is 0 
#sapply(pca.data.F[,4:14], mean)

#View(pca.data.F)

#-------------------------------------------------------------------------------
## Plots Mean and SD of all of the Genes against each other in ggplot to check for heteroscedasticity
#-------------------------------------------------------------------------------

#graph_raw <- cbind(apply(pca.data[,4:14], 2, mean), apply(pca.data[,4:14],2,sd))
#graph_raw <- as.data.frame(graph_raw)
#names(graph_raw) <- c("Mean", "SD")

#graph_raw <- graph_raw[order(graph_raw$Mean),]
#graph_raw$Mean_ranked <- order(graph_raw$Mean)

#raw_mean <- ggplot(graph_raw, aes(x=Mean, y=SD)) +
#geom_point() +
#stat_smooth() +
#ggtitle("Untransformed Mean-SD plot") +
#theme(plot.title = element_text(size=10))

#ranked means
#raw_ranks <- ggplot(graph_raw, aes(x=Mean_ranked, y=SD)) +
#geom_point() +
#stat_smooth() +
#ggtitle("Untransformed Mean-SD plot (ranks)") +
#theme(plot.title = element_text(size=10))

## The data is homoscedastic because of the z-normalization (the male and d)

#------------------------------------------------------------------------------
## Function to calculate the critical value of r for Pearson's Correlations (based on z distribution)
## From Research Gate: https://www.researchgate.net/post/What_is_the_formula_to_calculate_the_critical_value_of_correlation
#------------------------------------------------------------------------------
# Critical Pearson's R value from N, critical alpha, and null correlation
# value (typically zero, but it doesn't have to be).
# Two-tailed, significant difference from any specified correlation value
# using the basic z test formula typically used with Fisher's r to z.

critical.r.function <- function(
  alpha, n.pairs, r.null) {
  # Start out with some functions for calculations later
  r.to.z <- function(r){
    result <- .5*log( (1+r) / (1-r) )
    return(result)
  }
  z.to.r <- function(z){
    result <- (exp(2*z)-1) / (exp(2*z)+1)
    return(result)
  }
  # Calculate some values you will need
  r.to.z.null <- r.to.z(r.null)
  critical.z <- qnorm(alpha/2, mean = 0, sd = 1, lower.tail = F)
  se <- sqrt(1/(n.pairs-3))
  # Find the confidence interval simits
  ci.high.z <- se*critical.z+r.to.z.null
  ci.low.z <- se*(-critical.z)+r.to.z.null
  # Change the limits from the z to the r metric and output them.
  result <- c( z.to.r(ci.high.z), z.to.r(ci.low.z) )
  names(result) <- c("High Critical Pearson's R", "Low Critical Pearson's R")
  return(result)
} # End function
critical.r.function(alpha=.05, n.pairs=102, r.null=0)
critical.r.function(alpha=.01, n.pairs=92, r.null=0)
# Note that these first two tries get you very close, though not exactly to,
# the critical r values you see in t-tables. This is because this code is
# for a z-test, not the t-test. The difference should be trivial once you
# have more than 32 observations.
# For a problem I was working on, controlling for familywise error.
critical.r.function(alpha=0.003657103, n.pairs=90, r.null=0)
# For the sample size you posted.
critical.r.function(alpha=0.01, n.pairs=257, r.null=0)

#------------------------------------------------------------------------------
## Function to calculate the critical value of r for Pearson's Correlations (based on t distribution)
## From Research Gate: https://www.researchgate.net/post/What_is_the_formula_to_calculate_the_critical_value_of_correlation
#------------------------------------------------------------------------------

critical.r <- function( n, alpha = .05 ) {
  df <- n - 2
  critical.t <- qt( alpha/2, df, lower.tail = F )
  critical.r <- sqrt( (critical.t^2) / ( (critical.t^2) + df ) )
  return( critical.r )
}
critical.r(94, alpha=0.05)
