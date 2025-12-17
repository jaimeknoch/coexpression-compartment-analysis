#------------------------------------------------------------------------------
## Thomas CRS All Data
#------------------------------------------------------------------------------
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

setwd("~/Desktop/Data/Thomas Data/R Data/All Data/Gene Co-Expression Analysis/Behavioural Data")

## Load data, save trait data separately
expData_full <- read.csv("Thomas_CRS_Z-score.csv")
rownames(expData_full) <- expData_full$ID
traitData_full <- expData_full[,c(1:2)]
View(expData_full)
View(traitData_full)

## Split data into groups to make within-group networks
expData_full_con <- expData_full[expData_full$CRSDuration=="Cntrl",3:13]
expData_full_wk1 <- expData_full[expData_full$CRSDuration=="1 wk",3:13]
expData_full_wk2 <- expData_full[expData_full$CRSDuration=="2 wk",3:13]
expData_full_wk3 <- expData_full[expData_full$CRSDuration=="3 wk",3:13]
expData_full_wk4 <- expData_full[expData_full$CRSDuration=="4 wk",3:13]
expData_full_wk5 <- expData_full[expData_full$CRSDuration=="5 wk",3:13]

## Steps:
#1. Generate dissimilarity matrix
#2. Hierarchical clustering
#3. cutreeDynamicTree on the hclust object
#4. Direct cutTree output to: 
      #table(conNet$colors) #output of cutreedynamic
      #mergedColors <- labels2colors(conNet$colors)
      #plotDendroAndColors(conNet$dendrograms[[1]], mergedColors[conNet$blockGenes[[1]]], "Control", dendroLabels=NULL, hang=0.03,          addGuide=TRUE, guideHang=0.05)
#5. Generate edge/node files, and combine by each group

grouplist <- c("expData_full_con", "expData_full_wk1", "expData_full_wk2", "expData_full_wk3", "expData_full_wk4", "expData_full_wk5")

#1. Generate dissimilarity matrix and cluster
#2. Hierarchical clustering

for(i in grouplist){
  prefix <- substr(i, 9, nchar(i))
  workingData <- get(i)
  simMat <- cor(workingData) ## Generate similarity matrix (correlation matrix)
  simMat[simMat<0] <- 0
  DissimMat <- 1-simMat
  DissimMat <- as.dist(DissimMat)
  
  assign(paste0("dissim_", prefix), 1-simMat)
  assign(paste0("dendro_", prefix), hclust(DissimMat))
}
View(simMat)
dendrolist <- c("dendro_full_con", "dendro_full_wk1", "dendro_full_wk2", "dendro_full_wk3", "dendro_full_wk4", "dendro_full_wk5")
dissimlist <- c("dissim_full_con", "dissim_full_wk1", "dissim_full_wk2", "dissim_full_wk3", "dissim_full_wk4", "dissim_full_wk5")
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
  
  png(paste0("~/Desktop/Data/R Data/Thomas Data/All Data/Plots/Dendrographs/",workingName, "_cutTreeDynamicTree_dendrogram.png"))
  plotDendroAndColors(get(dendrolist[i])
,modColours, workingName, dendroLabels=NULL, hang=0.03, addGuide=FALSE, guideHang=0.05, main=paste(workingName, "Dynamic Dendrogram"))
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
0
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
























#CutTreeHybrid
#for(i in 1:length(dendrolist)){
  #modOutput <- cutreeHybrid(get(dendrolist[i]), get(dissimlist[i]), minClusterSize = 3)
  #modLabels <- modOutput$labels
  #modColours <- labels2colors(modLabels)
  #moduleMEs <- moduleEigengenes(get(grouplist[i]), modColours)
  
 
  
  #workingName <- substr(dendrolist[i], nchar(dendrolist[i])-7, nchar(dendrolist[i]))
  
  #png(paste0("~/Desktop/Data/R Data/Thomas Data/All Data/Plots/Dendrographs/",workingName, "_cutTreeHybrid_dendrogram.png"))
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
    
   #png(paste0("~/Desktop/Data/R Data/Thomas Data/All Data/Plots/Dendrographs/",workingName, "_cutTreeStatic=", j, "_dendrogram.png"))
    #plotDendroAndColors(get(dendrolist[i]), modColours, workingName, dendroLabels=NULL, hang=0.03, addGuide=FALSE, guideHang=0.05, main=paste(workingName, "Static Dendrogram ", j))
    #dev.off()
  #}
#}

## Old Merge edge and node files

#weekList <- c("con", "wk1", "wk2", "wk3", "wk4", "wk5")
#for(i in 1:length(weekList)){
  #edgeDataList <- list.files(pattern=weekList[i])
  #edgeDataList <- edgeDataList[grep("edge", edgeDataList)]
  
  #nodeDataList <- list.files(pattern=weekList[i])
  #nodeDataList <- nodeDataList[grep("node", nodeDataList)]
  
  #nmodules <- length(edgeDataList)
  #for(j in 1:nmodules){
    
    #currentMod <- edgeDataList[j]
    #currentMod <- sub("^.*?_+.*?_+", "", currentMod)
    #currentMod <- gsub("_.*", "", currentMod)
    #currentWeek <- substr(edgeDataList[j], 1, regexpr(currentMod, edgeDataList[j])[1]-2)
    
    #currentEdgeData <- read.table(edgeDataList[j], header=TRUE, sep="\t")
    #currentEdgeData$ModuleColour <- currentMod
    
    #currentNodeData <- read.table(nodeDataList[j], header=TRUE, sep="\t")
    #currentNodeData$ModuleColour <- currentMod
    
    #assign(paste0("edge",j, currentWeek), currentEdgeData)
    #assign(paste0("node",j, currentWeek), currentNodeData)
  #}
  
  #Edges <- ls(pattern=currentWeek)
  #Edges <- Edges[grep("edge", Edges)]
  
  #Nodes <- ls(pattern=currentWeek)
  #Nodes <- Nodes[grep("node", Nodes)]
  
  #exportEdges <- NULL
  #exportNodes <- NULL
  
  #for(j in 1:length(Edges)){
    #exportEdges <- rbind(exportEdges, get(Edges[j]))
  #}
  
  #for(j in 1:length(Nodes)){
    #exportNodes <- rbind(exportNodes, get(Nodes[j]))
  #}
  
  #write.table(exportEdges, file=paste0(currentWeek,"_MERGED_edgeData.txt"), sep="\t", quote=FALSE, row.names = FALSE)
  #write.table(exportNodes, file=paste0(currentWeek,"_MERGED_nodeData.txt"), sep="\t", quote=FALSE, row.names = FALSE)
#}


#End script here




























































#No network passes criteria, will continue to see results, even though we are breaking the assumption of scale-free topology
#Will use powers that yield equivalent scale-free topology (~0):
#con=5, GF=7, mono-colonized=5, SPF-colonized=4
#figured that permissivity was more important than scale-free here (since its being broken so severely) - so I changed thresholds to be the same (4) across all groups



#Get network plots, # of modules, and genes/module
#Controls
table(conNet$colors)
mergedColors <- labels2colors(conNet$colors)
plotDendroAndColors(conNet$dendrograms[[1]], mergedColors[conNet$blockGenes[[1]]], "Control", dendroLabels=NULL, hang=0.03, addGuide=TRUE, guideHang=0.05)
conmoduleLabels <- conNet$colors
conmoduleColors <- labels2colors(conNet$colors)
conMEs <- conNet$MEs
congeneTree <- conNet$dendrograms[[1]]
save(conmoduleLabels, conmoduleColors, conMEs, congeneTree, file= "con_Network_construction.rData")

#Germ-Free
table(GFNet$colors)
mergedColors <- labels2colors(GFNet$colors)
plotDendroAndColors(GFNet$dendrograms[[1]], mergedColors[GFNet$blockGenes[[1]]], "Germ-Free", dendroLabels=NULL, hang=0.03, addGuide=TRUE, guideHang=0.05)
GFmoduleLabels <- GFNet$colors
GFmoduleColors <- labels2colors(GFNet$colors)
GFMEs <- GFNet$MEs
GFgeneTree <- GFNet$dendrograms[[1]]
save(GFmoduleLabels, GFmoduleColors, GFMEs, GFgeneTree, file= "GF_Network_GFstruction.rData")

#Mono-colonized
table(colMonoNet$colors)
mergedColors <- labels2colors(colMonoNet$colors)
plotDendroAndColors(colMonoNet$dendrograms[[1]], mergedColors[colMonoNet$blockGenes[[1]]], "Mono-Colonized", dendroLabels=NULL, hang=0.03, addGuide=TRUE, guideHang=0.05)
colMonomoduleLabels <- colMonoNet$colors
colMonomoduleColors <- labels2colors(colMonoNet$colors)
colMonoMEs <- colMonoNet$MEs
colMonogeneTree <- colMonoNet$dendrograms[[1]]
save(colMonomoduleLabels, colMonomoduleColors, colMonoMEs, colMonogeneTree, file= "Mono_col_Network_colMonostruction.rData")


#SPF-Colonized
table(colSPFNet$colors)
mergedColors <- labels2colors(colSPFNet$colors)
plotDendroAndColors(colSPFNet$dendrograms[[1]], mergedColors[colSPFNet$blockGenes[[1]]], "SPF-Colonized", dendroLabels=NULL, hang=0.03, addGuide=TRUE, guideHang=0.05)
colSPFmoduleLabels <- colSPFNet$colors
colSPFmoduleColors <- labels2colors(colSPFNet$colors)
colSPFMEs <- colSPFNet$MEs
colSPFgeneTree <- colSPFNet$dendrograms[[1]]
save(colSPFmoduleLabels, colSPFmoduleColors, colSPFMEs, colSPFgeneTree, file= "SPF_col_Network_colSPFstruction.rData")


#Export network constructions to Cytoscape
conModules <- unique(conmoduleColors)
conlist <- c(1:length(conModules))
GFModules <- unique(GFmoduleColors)
GFlist <- c(1:length(GFModules))
colMonoModules <- unique(colMonomoduleColors)
colMonolist <- c(1:length(colMonoModules))
colSPFModules <- unique(colSPFmoduleColors)
colSPFlist <- c(1:length(colSPFModules))

#Controls
for (index in conlist){
  TOM <- TOMsimilarityFromExpr(conData, power=4, corType = "bicor", networkType="unsigned")
  modules <- conModules[index]
  genes <- names(conData)
  inModule <- is.finite(match(conmoduleColors, modules))
  modGenes <- genes[inModule]
  modTOM <- TOM[inModule, inModule]
  dimnames(modTOM) <- list(modGenes, modGenes)
  cyt <- exportNetworkToCytoscape(modTOM, 
            edgeFile = paste("Con_","CytoscapeInput-edges-", paste(modules, collapse="-"), ".txt", sep=""),
            nodeFile = paste("Con_","CytoscapeInput-nodes-", paste(modules, collapse="-"), ".txt", sep=""),
            weighted=TRUE, threshold=0.02, nodeNames=modGenes, altNodeNames = modGenes, nodeAttr = conmoduleColors[inModule])
}

#Germ-Free
for (index in GFlist){
  TOM <- TOMsimilarityFromExpr(GFData, power=4, corType = "bicor", networkType="unsigned")
  modules <- GFModules[index]
  genes <- names(GFData)
  inModule <- is.finite(match(GFmoduleColors, modules))
  modGenes <- genes[inModule]
  modTOM <- TOM[inModule, inModule]
  dimnames(modTOM) <- list(modGenes, modGenes)
  cyt <- exportNetworkToCytoscape(modTOM, 
                                  edgeFile = paste("GF_","CytoscapeInput-edges-", paste(modules, collapse="-"), ".txt", sep=""),
                                  nodeFile = paste("GF_","CytoscapeInput-nodes-", paste(modules, collapse="-"), ".txt", sep=""),
                                  weighted=TRUE, threshold=0.02, nodeNames=modGenes, altNodeNames = modGenes, nodeAttr = GFmoduleColors[inModule])
}


#Mono-colonized
for (index in colMonolist){
  TOM <- TOMsimilarityFromExpr(colMonoData, power=4, corType = "bicor", networkType="unsigned")
  modules <- colMonoModules[index]
  genes <- names(colMonoData)
  inModule <- is.finite(match(colMonomoduleColors, modules))
  modGenes <- genes[inModule]
  modTOM <- TOM[inModule, inModule]
  dimnames(modTOM) <- list(modGenes, modGenes)
  cyt <- exportNetworkToCytoscape(modTOM, 
                                  edgeFile = paste("colMono_","CytoscapeInput-edges-", paste(modules, collapse="-"), ".txt", sep=""),
                                  nodeFile = paste("colMono_","CytoscapeInput-nodes-", paste(modules, collapse="-"), ".txt", sep=""),
                                  weighted=TRUE, threshold=0.02, nodeNames=modGenes, altNodeNames = modGenes, nodeAttr = colMonomoduleColors[inModule])
}

#SPF-colonized
for (index in colSPFlist){
  TOM <- TOMsimilarityFromExpr(colSPFData, power=4, corType = "bicor", networkType="unsigned")
  modules <- colSPFModules[index]
  genes <- names(colSPFData)
  inModule <- is.finite(match(colSPFmoduleColors, modules))
  modGenes <- genes[inModule]
  modTOM <- TOM[inModule, inModule]
  dimnames(modTOM) <- list(modGenes, modGenes)
  cyt <- exportNetworkToCytoscape(modTOM, 
                                  edgeFile = paste("colSPF_","CytoscapeInput-edges-", paste(modules, collapse="-"), ".txt", sep=""),
                                  nodeFile = paste("colSPF_","CytoscapeInput-nodes-", paste(modules, collapse="-"), ".txt", sep=""),
                                  weighted=TRUE, threshold=0.02, nodeNames=modGenes, altNodeNames = modGenes, nodeAttr = colSPFmoduleColors[inModule])
}



###Merging edge files, node files, and adding module membership to node files

###########################CONTROLS
#load everything
filestoload <- list.files(pattern="Con")
edges <- filestoload[grep("edges", filestoload)]
nodes <- filestoload[grep("nodes", filestoload)]

alledges <- list(read.table(edges[1], header=TRUE), read.table(edges[2], header=TRUE))
allnodes <- list(read.table(nodes[1], header=TRUE), read.table(nodes[2], header=TRUE))

for (i in 1:length(alledges)){
  name <- edges[i]
  name <- gsub(".*-edges-","",name)
  name <- substr(name, 1, nchar(name)-4)
  alledges[[i]]$module <- name
}

conEdges <- rbind(alledges[[1]], alledges[[2]])
write.table(conEdges, file="Control Network Edges - amygdala.txt", sep="\t", row.names = FALSE)


#Controls
reducedColors <- cbind(conmoduleColors, conmoduleLabels)
reducedColors <- as.data.frame(reducedColors[!duplicated(reducedColors[,1]),])
reducedColors <- reducedColors[order(match(reducedColors$conmoduleColors, reducedColors$conmoduleLabels)), ]
ColorVec <- reducedColors$conmoduleColors
names(conMEs) <- paste0("ME.",ColorVec)

nSamples <- nrow(conMEs)
conmodnames <- names(conMEs)
congeneModuleMembership <- as.data.frame(cor(conData, conMEs, use="p"))
conMMPvalue <- as.data.frame(corPvalueStudent(as.matrix(congeneModuleMembership), nSamples))
names(congeneModuleMembership) <- paste0("MM.", conmodnames)
names(conMMPvalue) <- paste0("p.MM", conmodnames)



for (i in 1:length(allnodes)){
  name <- nodes[i]
  name <- gsub(".*-nodes-","",name)
  name <- substr(name, 1, nchar(name)-4)
  allnodes[[i]]$module <- name
  targetRowNames <- allnodes[[i]]$nodeName
  targetModule <- allnodes[[i]][1,3]
  MMtoinsert <- congeneModuleMembership[rownames(congeneModuleMembership) %in% targetRowNames, grep(targetModule,names(congeneModuleMembership))]
  allnodes[[i]]$MM <- MMtoinsert
}

conNodes <- rbind(allnodes[[1]], allnodes[[2]])
write.table(conNodes,file="Control Network Nodes - amygdala.txt", sep="\t", row.names = FALSE)



###########################GF
#load everything
filestoload <- list.files(pattern="GF")
edges <- filestoload[grep("edges", filestoload)]
nodes <- filestoload[grep("nodes", filestoload)]

alledges <- list(read.table(edges[1], header=TRUE), read.table(edges[2], header=TRUE), read.table(edges[3], header=TRUE))
allnodes <- list(read.table(nodes[1], header=TRUE), read.table(nodes[2], header=TRUE), read.table(nodes[3], header=TRUE))

for (i in 1:length(alledges)){
  name <- edges[i]
  name <- gsub(".*-edges-","",name)
  name <- substr(name, 1, nchar(name)-4)
  alledges[[i]]$module <- name
}

GFEdges <- rbind(alledges[[1]], alledges[[2]], alledges[[3]])
write.table(GFEdges, file="GF Network Edges - amygdala.txt", sep="\t", row.names = FALSE)

reducedColors <- cbind(GFmoduleColors, GFmoduleLabels)
reducedColors <- as.data.frame(reducedColors[!duplicated(reducedColors[,1]),])
reducedColors <- reducedColors[order(match(reducedColors$GFmoduleColors, reducedColors$GFmoduleLabels)), ]
ColorVec <- reducedColors$GFmoduleColors
names(GFMEs) <- paste0("ME.",ColorVec)

nSamples <- nrow(GFMEs)
GFmodnames <- names(GFMEs)
GFgeneModuleMembership <- as.data.frame(cor(GFData, GFMEs, use="p"))
GFMMPvalue <- as.data.frame(corPvalueStudent(as.matrix(GFgeneModuleMembership), nSamples))
names(GFgeneModuleMembership) <- paste0("MM.", GFmodnames)
names(GFMMPvalue) <- paste0("p.MM", GFmodnames)



for (i in 1:length(allnodes)){
  name <- nodes[i]
  name <- gsub(".*-nodes-","",name)
  name <- substr(name, 1, nchar(name)-4)
  allnodes[[i]]$module <- name
  targetRowNames <- allnodes[[i]]$nodeName
  targetModule <- allnodes[[i]][1,3]
  MMtoinsert <- GFgeneModuleMembership[rownames(GFgeneModuleMembership) %in% targetRowNames, grep(targetModule,names(GFgeneModuleMembership))]
  allnodes[[i]]$MM <- MMtoinsert
}

GFNodes <- rbind(allnodes[[1]], allnodes[[2]], allnodes[[3]])
write.table(GFNodes,file="GF Network Nodes - amygdala.txt", sep="\t", row.names = FALSE)




###########################colMono
#load everything
filestoload <- list.files(pattern="colMono")
edges <- filestoload[grep("edges", filestoload)]
nodes <- filestoload[grep("nodes", filestoload)]

alledges <- list(read.table(edges[1], header=TRUE), read.table(edges[2], header=TRUE), read.table(edges[3], header=TRUE), read.table(edges[4], header=TRUE))
allnodes <- list(read.table(nodes[1], header=TRUE), read.table(nodes[2], header=TRUE), read.table(nodes[3], header=TRUE), read.table(nodes[4], header=TRUE))

for (i in 1:length(alledges)){
  name <- edges[i]
  name <- gsub(".*-edges-","",name)
  name <- substr(name, 1, nchar(name)-4)
  alledges[[i]]$module <- name
}

colMonoEdges <- rbind(alledges[[1]], alledges[[2]], alledges[[3]], alledges[[4]])
write.table(colMonoEdges, file="colMonotrol Network Edges - amygdala.txt", sep="\t", row.names = FALSE)


#colMonotrols
reducedColors <- cbind(colMonomoduleColors, colMonomoduleLabels)
reducedColors <- as.data.frame(reducedColors[!duplicated(reducedColors[,1]),])
reducedColors <- reducedColors[order(match(reducedColors$colMonomoduleColors, reducedColors$colMonomoduleLabels)), ]
ColorVec <- reducedColors$colMonomoduleColors
names(colMonoMEs) <- paste0("ME.",ColorVec)

nSamples <- nrow(colMonoMEs)
colMonomodnames <- names(colMonoMEs)
colMonogeneModuleMembership <- as.data.frame(cor(colMonoData, colMonoMEs, use="p"))
colMonoMMPvalue <- as.data.frame(corPvalueStudent(as.matrix(colMonogeneModuleMembership), nSamples))
names(colMonogeneModuleMembership) <- paste0("MM.", colMonomodnames)
names(colMonoMMPvalue) <- paste0("p.MM", colMonomodnames)



for (i in 1:length(allnodes)){
  name <- nodes[i]
  name <- gsub(".*-nodes-","",name)
  name <- substr(name, 1, nchar(name)-4)
  allnodes[[i]]$module <- name
  targetRowNames <- allnodes[[i]]$nodeName
  targetModule <- allnodes[[i]][1,3]
  MMtoinsert <- colMonogeneModuleMembership[rownames(colMonogeneModuleMembership) %in% targetRowNames, grep(targetModule,names(colMonogeneModuleMembership))]
  allnodes[[i]]$MM <- MMtoinsert
}

colMonoNodes <- rbind(allnodes[[1]], allnodes[[2]], allnodes[[3]], allnodes[[4]])
write.table(colMonoNodes,file="colMonotrol Network Nodes - amygdala.txt", sep="\t", row.names = FALSE)



###########################colSPF
#load everything
filestoload <- list.files(pattern="colSPF")
edges <- filestoload[grep("edges", filestoload)]
nodes <- filestoload[grep("nodes", filestoload)]

alledges <- list(read.table(edges[1], header=TRUE), read.table(edges[2], header=TRUE), read.table(edges[3], header=TRUE), read.table(edges[4], header=TRUE))
allnodes <- list(read.table(nodes[1], header=TRUE), read.table(nodes[2], header=TRUE), read.table(nodes[3], header=TRUE), read.table(nodes[4], header=TRUE))

for (i in 1:length(alledges)){
  name <- edges[i]
  name <- gsub(".*-edges-","",name)
  name <- substr(name, 1, nchar(name)-4)
  alledges[[i]]$module <- name
}

colSPFEdges <- rbind(alledges[[1]], alledges[[2]], alledges[[3]], alledges[[4]])
write.table(colSPFEdges, file="colSPFtrol Network Edges - amygdala.txt", sep="\t", row.names = FALSE)


#colSPFtrols
reducedColors <- cbind(colSPFmoduleColors, colSPFmoduleLabels)
reducedColors <- as.data.frame(reducedColors[!duplicated(reducedColors[,1]),])
reducedColors <- reducedColors[order(match(reducedColors$colSPFmoduleColors, reducedColors$colSPFmoduleLabels)), ]
ColorVec <- reducedColors$colSPFmoduleColors
names(colSPFMEs) <- paste0("ME.",ColorVec)

nSamples <- nrow(colSPFMEs)
colSPFmodnames <- names(colSPFMEs)
colSPFgeneModuleMembership <- as.data.frame(cor(colSPFData, colSPFMEs, use="p"))
colSPFMMPvalue <- as.data.frame(corPvalueStudent(as.matrix(colSPFgeneModuleMembership), nSamples))
names(colSPFgeneModuleMembership) <- paste0("MM.", colSPFmodnames)
names(colSPFMMPvalue) <- paste0("p.MM", colSPFmodnames)



for (i in 1:length(allnodes)){
  name <- nodes[i]
  name <- gsub(".*-nodes-","",name)
  name <- substr(name, 1, nchar(name)-4)
  allnodes[[i]]$module <- name
  targetRowNames <- allnodes[[i]]$nodeName
  targetModule <- allnodes[[i]][1,3]
  MMtoinsert <- colSPFgeneModuleMembership[rownames(colSPFgeneModuleMembership) %in% targetRowNames, grep(targetModule,names(colSPFgeneModuleMembership))]
  allnodes[[i]]$MM <- MMtoinsert
}

colSPFNodes <- rbind(allnodes[[1]], allnodes[[2]], allnodes[[3]], allnodes[[4]])
write.table(colSPFNodes,file="colSPFtrol Network Nodes - amygdala.txt", sep="\t", row.names = FALSE)



