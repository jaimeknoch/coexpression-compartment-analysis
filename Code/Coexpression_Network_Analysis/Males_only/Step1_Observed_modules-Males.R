#------------------------------------------------------------------------------
##  Thomas CRS  Male Data
#-----------------------------------------------------------------------------
library(dplyr)
library(dynamicTreeCut)
options(stringsAsFactors = FALSE)
options(scipen = 666)

## Install missing packages from WGCNA from Bioconductor manually
#if (!requireNamespace("BiocManager", quietly = TRUE))
#install.packages("BiocManager")

#BiocManager::install("impute")
#BiocManager::install("GO.db")
#BiocManager::install("preprocessCore")
#BiocManager::install("AnnotationDbi")

library(WGCNA)

setwd("~/Desktop/Data/R Data/Thomas Data/Males")

## Load data, save trait data separately
expData_male <- read.csv("Thomas_CRS_Z-score_male.csv")
rownames(expData_male) <- expData_male$ID
traitData_male <- expData_male[,c(1:2)]


## Split data into groups to make within-group networks
expData_male_con <- expData_male[expData_male$CRSDuration=="Cntrl",3:13]
expData_male_wk1 <- expData_male[expData_male$CRSDuration=="1 wk",3:13]
expData_male_wk2 <- expData_male[expData_male$CRSDuration=="2 wk",3:13]
expData_male_wk3 <- expData_male[expData_male$CRSDuration=="3 wk",3:13]
expData_male_wk4 <- expData_male[expData_male$CRSDuration=="4 wk",3:13]
expData_male_wk5 <- expData_male[expData_male$CRSDuration=="5 wk",3:13]

## Steps:
#1. Generate dissimilarity matrix
#2. Hierarchical clustering
#3. cutreeDynamicTree on the hclust object
#4. Direct cutTree output to: 
#table(conNet$colors) #output of cutreedynamic
#mergedColors <- labels2colors(conNet$colors)
#plotDendroAndColors(conNet$dendrograms[[1]], mergedColors[conNet$blockGenes[[1]]], "Control", dendroLabels=NULL, hang=0.03,          addGuide=TRUE, guideHang=0.05)
#5. Generate edge/node files, and combine by each group

grouplist <- c("expData_male_con", "expData_male_wk1", "expData_male_wk2", "expData_male_wk3", "expData_male_wk4", "expData_male_wk5")

#1. Generate dissimilarity matrix and cluster
#2. Hierarchical clustering
for(i in grouplist){
  prefix <- substr(i, 9, nchar(i))
  workingData <- get(i)
  
  simMat <- cor(workingData)
  simMat[simMat<0] <- 0
  DissimMat <- 1-simMat
  DissimMat <- as.dist(DissimMat)
  
  assign(paste0("dissim_", prefix), 1-simMat)
  assign(paste0("dendro_", prefix), hclust(DissimMat))
}

dendrolist <- c("dendro_male_con", "dendro_male_wk1", "dendro_male_wk2", "dendro_male_wk3", "dendro_male_wk4", "dendro_male_wk5")
dissimlist <- c("dissim_male_con", "dissim_male_wk1", "dissim_male_wk2", "dissim_male_wk3", "dissim_male_wk4", "dissim_male_wk5")
#3. cutreeDynamicTree on the hclust object
#4. Direct cutTree output to: 
#table(conNet$colors) #output of cutreedynamic
#mergedColors <- labels2colors(conNet$colors)
#plotDendroAndColors(conNet$dendrograms[[1]], mergedColors[conNet$blockGenes[[1]]], "Control", dendroLabels=NULL, hang=0.03,          addGuide=TRUE, guideHang=0.05)

## CutTreeDynamic
for(i in 1:length(dendrolist)){
  modLabels <- cutreeDynamicTree(get(dendrolist[i]), minModuleSize = 3)
  modColours <- labels2colors(modLabels)
  moduleMEs <- moduleEigengenes(get(grouplist[i]), modColours)
  
  workingName <- substr(dendrolist[i], nchar(dendrolist[i])-7, nchar(dendrolist[i]))
  
  png(paste0("~/Desktop/Data/R Data/Thomas Data/Males/Male Plots/Male Dendrographs/", workingName, "_cutTreeDynamicTree_dendrogram.png"))
  plotDendroAndColors(get(dendrolist[i]), modColours, workingName, dendroLabels=NULL, hang=0.03, addGuide=FALSE, guideHang=0.05, main=paste(workingName, "Dynamic Dendrogram"))
  dev.off()
  assign(paste0(workingName, "_", "moduleColours"), modColours)
  assign(paste0(workingName, "_", "moduleLabels"), modLabels)
  assign(paste0(workingName, "_", "geneTree"), get(dendrolist[i]))
  assign(paste0(workingName, "_", "MEs"), moduleMEs)
  
  ## Save network construction details
  save(list=c(paste0(workingName, "_", "moduleColours"), paste0(workingName, "_", "moduleLabels"), paste0(workingName, "_", "geneTree"), paste0(workingName, "_", "MEs")),file=paste0(workingName, "_Network_construction.rData"))
  
  moduleList <- unique(get(paste0(workingName, "_", "moduleColours")))
  if(any(moduleList=="grey")){moduleList <- moduleList[!(moduleList =="grey")]}
  
  workingData <- get(grouplist[i])
  
  ## Controls
  for (j in 1:length(moduleList)){
    edgeData <- as.data.frame(matrix(ncol=6, nrow=choose(sum(modColours == moduleList[j]), 2)))
    colnames(edgeData) <- c("fromNode",              "toNode",           "weight",             "direction", "fromAltName", "toAltName")
    
    genePairs <- combn(colnames(workingData[modColours==moduleList[j]]), 2)
    genePairs <- t(genePairs)
    
    edgeData$fromNode <- genePairs[,1]
    edgeData$fromAltName <- genePairs[,1]
    edgeData$toNode <- genePairs[,2]
    edgeData$toAltName <- genePairs[,2]
    edgeData$direction <- "undirected"
    
    for(k in 1:nrow(edgeData)){
      gene1 <- edgeData$fromNode[k]
      gene2 <- edgeData$toNode[k]
      geneCor <- abs(as.numeric(cor(workingData[,gene1], workingData[,gene2])))
      edgeData$weight[k] <- geneCor
    }
    
    gabaGenes <- c("ZPv", "Zvip", "ZSst", "ZGad67")
    synGenes <- c("ZGphn", "ZPsd95", "ZVGlut", "ZSyn1")
    astroGenes <- c("ZGlt1", "ZGfap", "ZGs")
    
    nodeData <- as.data.frame(matrix(ncol=2, nrow=sum(modColours == moduleList[j])))
    colnames(nodeData) <- c("Gene", "GeneType")
    nodeData$Gene <- colnames(workingData[modColours==moduleList[j]])
    
    nodeData$GeneType[nodeData$Gene %in% gabaGenes] <- "GABA"
    nodeData$GeneType[nodeData$Gene %in% synGenes] <- "Synaptic"
    nodeData$GeneType[nodeData$Gene %in% astroGenes] <- "Glial"
    
    write.table(edgeData, file=paste0(workingName,"_",moduleList[j],"_edgeData.txt"), sep="\t", quote=FALSE, row.names = FALSE)
    write.table(nodeData, file=paste0(workingName,"_",moduleList[j],"_nodeData.txt"), sep="\t", quote=FALSE, row.names = FALSE)
    
  }
}
  
## Merge edge and node files

weekList <- c("con", "wk1", "wk2", "wk3", "wk4", "wk5")
for(i in 1:length(weekList)){
  edgeDataList <- list.files(pattern=weekList[i])
  edgeDataList <- edgeDataList[grep("edge", edgeDataList)]
  
  edgeDataList <- edgeDataList[!grepl("MERGED", edgeDataList)]
  
  nodeDataList <- list.files(pattern=weekList[i])
  nodeDataList <- nodeDataList[grep("node", nodeDataList)]
  
  nodeDataList <- nodeDataList[!grepl("MERGED", nodeDataList)]
  
  
  nmodules <- length(edgeDataList)
  for(j in 1:nmodules){
    
    currentMod <- edgeDataList[j]
    currentMod <- sub("^.*?_+.*?_+", "", currentMod)
    currentMod <- gsub("_.*", "", currentMod)
    currentWeek <- substr(edgeDataList[j], 1, regexpr(currentMod, edgeDataList[j])[1]-2)
    
    currentEdgeData <- read.table(edgeDataList[j], header=TRUE, sep="\t")
    currentEdgeData$ModuleColour <- currentMod
    
    currentNodeData <- read.table(nodeDataList[j], header=TRUE, sep="\t")
    currentNodeData$ModuleColour <- currentMod
    
    assign(paste0("edge",j, currentWeek), currentEdgeData)
    assign(paste0("node",j, currentWeek), currentNodeData)
  }
  
  Edges <- ls(pattern=weekList[i])
  Edges <- Edges[grep("edge", Edges)]
  
  Nodes <- ls(pattern=weekList[i])
  Nodes <- Nodes[grep("node", Nodes)]
  
  exportEdges <- NULL
  exportNodes <- NULL
  
  for(j in 1:length(Edges)){
    exportEdges <- rbind(exportEdges, get(Edges[j]))
  }
  
  for(j in 1:length(Nodes)){
    exportNodes <- rbind(exportNodes, get(Nodes[j]))
  }
  
  write.table(exportEdges, file=paste0(currentWeek,"_MERGED_edgeData.txt"), sep="\t", quote=FALSE, row.names = FALSE)
  write.table(exportNodes, file=paste0(currentWeek,"_MERGED_nodeData.txt"), sep="\t", quote=FALSE, row.names = FALSE)
}

## End script here












































#weekList <- c("con", "wk1", "wk2", "wk3", "wk4", "wk5")
#for(i in 1:length(weekList)){
  #edgeDataList <- list.files(pattern=weekList[i])
  #edgeDataList <- edgeDataList[grep("edge", edgeDataList)]
  
  #nodeDataList <- list.files(pattern=weekList[i])
  #nodeDataList <- nodeDataList[grep("node", nodeDataList)]
  
#   nmodules <- length(edgeDataList)
#   for(j in 1:nmodules){
#     
#     currentMod <- edgeDataList[j]
#     currentMod <- sub("^.*?_+.*?_+", "", currentMod)
#     currentMod <- gsub("_.*", "", currentMod)
#     currentWeek <- substr(edgeDataList[j], 1, regexpr(currentMod, edgeDataList[j])[1]-2)
#     
#     currentEdgeData <- read.table(edgeDataList[j], header=TRUE, sep="\t")
#     currentEdgeData$ModuleColour <- currentMod
#     
#     currentNodeData <- read.table(nodeDataList[j], header=TRUE, sep="\t")
#     currentNodeData$ModuleColour <- currentMod
#     
#     assign(paste0("edge",j, currentWeek), currentEdgeData)
#     assign(paste0("node",j, currentWeek), currentNodeData)
#   }
#   
#   Edges <- ls(pattern=currentWeek)
#   Edges <- Edges[grep("edge", Edges)]
#   
#   Nodes <- ls(pattern=currentWeek)
#   Nodes <- Nodes[grep("node", Nodes)]
#   
#   exportEdges <- NULL
#   exportNodes <- NULL
#   
#   for(j in 1:length(Edges)){
#     exportEdges <- rbind(exportEdges, get(Edges[j]))
#   }
#   
#   for(j in 1:length(Nodes)){
#     exportNodes <- rbind(exportNodes, get(Nodes[j]))
#   }
#   
#   write.table(exportEdges, file=paste0(currentWeek,"_MERGED_edgeData.txt"), sep="\t", quote=FALSE, row.names = FALSE)
#   write.table(exportNodes, file=paste0(currentWeek,"_MERGED_nodeData.txt"), sep="\t", quote=FALSE, row.names = FALSE)
# }









#CutTreeHybrid
#for(i in 1:length(dendrolist)){
 # modOutput <- cutreeHybrid(get(dendrolist[i]), get(dissimlist[i]), minClusterSize = 3)
 # modLabels <- modOutput$labels
  #modColours <- labels2colors(modLabels)
 #moduleMEs <- moduleEigengenes(get(grouplist[i]), modColours)
  
  #workingName <- substr(dendrolist[i], nchar(dendrolist[i])-7, nchar(dendrolist[i]))
  
  #png(paste0("~/Desktop/Data/R Data/Thomas Data/Males/Male Plots/Male Dendrographs/", workingName, "_cutTreeHybrid_dendrogram.png"))
  #plotDendroAndColors(get(dendrolist[i]), modColours, workingName, dendroLabels=NULL, hang=0.03, addGuide=FALSE, guideHang=0.05, main=paste(workingName, "Hybrid Dendrogram"))
  #dev.off()
#}

#Static cut height
#for(i in 1:length(dendrolist)){
  #cutHeights <- c(0.7, 0.8, 0.9)
  #for(j in cutHeights){
    #modLabels <- cutreeStatic(get(dendrolist[i]), cutHeight = j, minSize = 3)
    #modColours <- labels2colors(modLabels)
    #moduleMEs <- moduleEigengenes(get(grouplist[i]), modColours)
    
    #workingName <- substr(dendrolist[i], nchar(dendrolist[i])-7, nchar(dendrolist[i]))
    
    #png(paste0("~/Desktop/Data/R Data/Thomas Data/Males/Male Plots/Male Dendrographs/", workingName, "_cutTreeStatic=", j, "_dendrogram.png"))
    #plotDendroAndColors(get(dendrolist[i]), modColours, workingName, dendroLabels=NULL, hang=0.03, addGuide=FALSE, guideHang=0.05, main=paste(workingName, "Static Dendrogram ", j))
   #dev.off()
 #}
#}
