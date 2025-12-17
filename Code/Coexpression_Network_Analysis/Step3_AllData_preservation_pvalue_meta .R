## P-value meta analysis of module preservation results (All Data)

## Install Packages (metap requires multtest which is not in the CRAN library)

#if (!requireNamespace("BiocManager", quietly = TRUE))
 # install.packages("BiocManager")
#BiocManager::install("multtest")

library(metap)
options(stringsAsFactors = FALSE, digits=15)

setwd("~/Desktop/Data/Thomas Data/R Data/All Data/Gene Co-Expression Analysis/Cluster Permutation Data/Preservation of Modules Data/external/rprshnas01/eslab/dnewton/Jaime_coexpression/full_data")

# NukeAlphabetic <- function(x){
#   as.numeric(substr(x, regexpr("=", x) + 2, nchar(x)))
# }

filelist <- list.files(pattern="p-value chart")
filelist
### Same for amygdala and hippocampus (check for mPFC)***

## Set-up each pair of comparisons for p-value meta-analysis
con_V_wk1 <- filelist[2]
con_V_wk2 <- filelist[3]
con_V_wk3 <- filelist[4]
con_V_wk4 <- filelist[5]
con_V_wk5 <- filelist[31]
wk1_V_wk2 <- filelist[9]
wk2_V_wk3 <- filelist[16]
wk3_V_wk4 <- filelist[28]
wk4_V_wk5 <- filelist[35]

con_V_wk1
read.csv("p-value chart expData_full_con(Reference) v.s. expData_full_wk1(comparison).csv")

varlist <- ls(pattern="_V_")
workingresults <- as.data.frame(matrix(ncol=13, nrow=1))
names(workingresults) <- c("Comparison", "Fisher's p", "Stouffer's p", "Tippet's p", "Fisher's q", "Stouffer's q", "Tippet's q", "Fisher's bon", "Stouffer's bon", "Tippet's bon", "Fisher's hochberg", "Stouffer's hochberg", "Tippet's hochberg")


for (i in 1:length(varlist)){
  #load each csv, extract p-value vectors
  dir1 <- read.csv(get(varlist[i])[1])
  #dir2 <- read.csv(get(varlist[i])[2])
  plist <- as.character(dir1$Difference)
  #plist <- c(plist, as.character(dir2$Difference))
  plist <- as.numeric(sapply(plist, gsub, pattern="[[:alpha:]]*|-|=|[[:space:]]", replacement=""))
  
  if(length(plist) > 1){
    qlist <- p.adjust(plist, method="BH")
    bonlist <- p.adjust(plist, method="bonferroni")
    HBlist <- p.adjust(plist, method="hochberg")
    fisherp <- sumlog(plist)
    stoufferp <- sumz(plist)
    tippetsp <- minimump(plist)
    fisherq <- sumlog(qlist)
    stoufferq <- sumz(qlist)
    tippetsq <- minimump(qlist)
    fisherbon <- sumlog(bonlist)
    stoufferbon <- sumz(bonlist)
    tippetsbon <- minimump(bonlist)
    fisherHB <- sumlog(HBlist)
    stoufferHB <- sumz(HBlist)
    tippetsHB <- minimump(HBlist)
  
    resultvector <- c(varlist[i], round(fisherp$p,7), round(stoufferp$p,7),round(tippetsp$p,7), round(fisherq$p,7), round(stoufferq$p,7),round(tippetsq$p,7), round(fisherbon$p,7), round(stoufferbon$p,7),round(tippetsbon$p,7), round(fisherHB$p,7), round(stoufferHB$p,7),round(tippetsHB$p,7))
  }
  if(length(plist) == 1){
    resultvector <- c(varlist[i], rep(round(plist, 7), 12))
  }
  workingresults <- rbind(workingresults, resultvector)
}
workingresults <- workingresults[-1,]
write.csv(workingresults, file="~/Desktop/Data/R Data/Thomas Data/All Data/Gene Co-Expression Analysis/Cluster Permutation Data/Preservation of Modules Data/p-value meta-analysis (single direction)_fullData.csv", row.names = FALSE)

