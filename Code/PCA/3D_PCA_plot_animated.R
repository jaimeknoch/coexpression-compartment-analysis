#FullData 3d PCA (animated)
library(FactoMineR) 
library(ggplot2)
library(plotly)

options(stringsAsFactors = FALSE)
setwd("~/Desktop/Data/Thomas Data/R Data/All Data/")

Zdata <- read.csv("Thomas_CRS_Z-score.csv")

sum(grepl("F", Zdata$ID))
sum(grepl("M", Zdata$ID))

# PCA_resM <- PCA(Zdata[(grep("M", Zdata$ID)),c(3:13)], ncp=3)
# PCA_resF <- PCA(Zdata[(grep("F", Zdata$ID)),c(3:13)], ncp=3)

PCA_res <- PCA(Zdata[,c(3:13)], ncp=3)

comps <-as.data.frame(PCA_res$ind$coord)
comps$groups <- Zdata$CRSDuration

#View(comps)

comps$groups <- Zdata$CRSDuration
comps$groups[comps$groups=="Cntrl"] <- "0wk"

comps$ID <- Zdata$ID
comps$Sex <- NA

comps$Sex[grepl("M",comps$ID)] <- "M"
comps$Sex[grepl("F",comps$ID)] <- "F"

# comps %>% plot_ly(x=~Dim.1, 
#                   y=~Dim.2, 
#                   z=~Dim.3, 
#                   type="scatter3d", 
#                   mode="markers", 
#                   symbol=~Sex,
#                   frame = ~comps$groups,
#                   text= ~paste(rownames(comps)), marker=list(size=6)) %>%
#                     layout(
#                       title="Full Data PCA",
#                       scene=list(
#                         xaxis = list(backgroundcolor="white",
#                                      gridcolor="rgb(200,200,200)",
#                                      showbackground=TRUE,
#                                      zerolinecolor="black",
#                                      gridwidth=2,
#                                      zerolinewidth=2,
#                                      tickfont=list(size=14),
#                                      title="PC 1 (24.5%)",
#                                      font=list(size=20)),
#                         yaxis = list(backgroundcolor="white",
#                                      gridcolor="rgb(200,200,200)",
#                                      showbackground=TRUE,
#                                      zerolinecolor="black",
#                                      gridwidth=2,
#                                      zerolinewidth=2,
#                                      tickfont=list(size=14),
#                                      title="PC 2 (14.7%)",
#                                      font=list(size=20)),
#                         zaxis = list(backgroundcolor="white",
#                                      gridcolor="rgb(200,200,200)",
#                                      showbackground=TRUE,
#                                      zerolinecolor="black",
#                                      gridwidth=2,
#                                      zerolinewidth=2,
#                                      tickfont=list(size=14),
#                                      title="PC 3 (14.1%)",
#                                      font=list(size=20)))
#                     ) %>%
#       animation_opts(mode="next")
# 
# 
# 

plot_final <- comps %>% plot_ly(x=~Dim.1, 
                  y=~Dim.2, 
                  z=~Dim.3, 
                  type="scatter3d", 
                  mode="markers", 
                  color = ~groups,
                  frame=~groups,
                  symbol=~Sex,
                  symbols=c("circle-open", "circle"),
                  text= ~paste(rownames(comps)), marker=list(size=6), colors=c("#0000FF","#3300CC","#660099","#990066","#CC0033","#FF0000")) %>%
  layout(
    title="Full Data PCA",
    scene=list(aspectmode="cube",
      xaxis = list(backgroundcolor="white",
                   gridcolor="rgb(200,200,200)",
                   showbackground=TRUE,
                   zerolinecolor="black",
                   gridwidth=2,
                   zerolinewidth=2,
                   tickfont=list(size=14),
                   title="PC 1 (24.5%)",
                   font=list(size=24),
                   
                   range=c(-5,5)),
      yaxis = list(backgroundcolor="white",
                   gridcolor="rgb(200,200,200)",
                   showbackground=TRUE,
                   zerolinecolor="black",
                   gridwidth=2,
                   zerolinewidth=2,
                   tickfont=list(size=14),
                   title="PC 2 (14.7%)",
                   font=list(size=20),
                  
                   range=c(-5,5)),
      zaxis = list(backgroundcolor="white",
                   gridcolor="rgb(200,200,200)",
                   showbackground=TRUE,
                   zerolinecolor="black",
                   gridwidth=2,
                   zerolinewidth=2,
                   tickfont=list(size=14),
                   title="PC 3 (14.1%)",
                   font=list(size=20),
                   
                   range=c(-5,5)),
      
      camera = list(eye = list(x = 2.75, y = -1.9, z = -6.25))
      )
  ) %>%
  animation_opts(frame=1000)

library(htmlwidgets)
htmlwidgets::saveWidget(as_widget(plot_final), "Full_Data 3D animated (sex difference) PCA plot.html")

## camera = list(eye = list(x = 1.25, y = 0.55, z = 0.45))
#)
#) %>%

plot_final_no_anim <- comps %>% plot_ly(x=~Dim.1, 
                                y=~Dim.2, 
                                z=~Dim.3, 
                                type="scatter3d", 
                                mode="markers", 
                                color = ~groups,
                                symbol= ~Sex,
                                symbols=c("circle-open", "circle"),
                                text= ~paste(rownames(comps)), marker=list(size=6), colors=c("#0000FF","#3300CC","#660099","#990066","#CC0033","#FF0000")) %>%
  layout(
    title="Full Data PCA",
    scene=list(aspectmode="cube",
               xaxis = list(backgroundcolor="white",
                            gridcolor="rgb(200,200,200)",
                            showbackground=TRUE,
                            zerolinecolor="black",
                            gridwidth=2,
                            zerolinewidth=2,
                            tickfont=list(size=14),
                            title="PC 1 (24.5%)",
                            font=list(size=20),
                            
                            range=c(-5,5)),
               yaxis = list(backgroundcolor="white",
                            gridcolor="rgb(200,200,200)",
                            showbackground=TRUE,
                            zerolinecolor="black",
                            gridwidth=2,
                            zerolinewidth=2,
                            tickfont=list(size=14),
                            title="PC 2 (14.7%)",
                            font=list(size=20),
                            
                            range=c(-5,5)),
               zaxis = list(backgroundcolor="white",
                            gridcolor="rgb(200,200,200)",
                            showbackground=TRUE,
                            zerolinecolor="black",
                            gridwidth=2,
                            zerolinewidth=2,
                            tickfont=list(size=14),
                            title="PC 3 (14.1%)",
                            font=list(size=20),
                            
                            range=c(-5,5)),
               
               camera = list(eye = list(x = 2.75, y = -1.9, z = -6.25))
    )
  ) 

library(htmlwidgets)
htmlwidgets::saveWidget(as_widget(plot_final_no_anim), "Full_Data 3D no_animation (sex difference) PCA plot.html")

