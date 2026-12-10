filename <- "fullData.v.1.0.tsv"
groupFilename <- "Groups.xlsx"

setwd("set/to/location/of/input/file")

library(readxl)

# Forming groups from individual data sheets
# first column has group name, remaining columns have sheet names or are NA
groups <- read_excel(groupFilename, sheet = "Groups")

groupAssessment <- function(geneData, numberOfDatasets) {
  # get number of datasets in which each gene appeared:
  #finalData <- as.data.frame(table(geneData$hgnc_id))
  finalData <- aggregate(weights ~ hgnc_id, data = geneData, FUN = sum)
  colnames(finalData) <- c("hgnc_id", "occurrence")
  # compute occurrence
  #finalData$reproducibility <- finalData$occurrence / numberOfDatasets
  finalData$reproducibility <- finalData$occurrence / sum(unique(geneData[c("origin", "weights")])$weights)
  # for each gene, compute meanlog2FC, sdlog2FC, FCagreement
  finalData$meanLog2FC <- NA
  finalData$sdLog2FC <- NA
  finalData$fcAgreement <- NA

  for (i in finalData$hgnc_id) {
    FCvalues <- as.numeric(geneData[geneData$hgnc_id == i, "ColLog2FC"])
    finalData[finalData$hgnc_id == i,"meanLog2FC"] <- mean(FCvalues)
    if (finalData[finalData$hgnc_id == i, "occurrence"] > 1) {
      finalData[finalData$hgnc_id == i,"sdLog2FC"] <- sd(FCvalues)
      # If zero values are present as FC, the calculation might deliver negative values, setting these to zero
      finalData[finalData$hgnc_id == i,"fcAgreement"] <- max(0, ((max(sum(FCvalues > 0), sum(FCvalues < 0)) / length(FCvalues)) - 0.5) / 0.5)
    }
  }
  return(finalData)
}

data <- read.csv2(filename, header = TRUE, sep = "\t")

data[,3:4] <- sapply(data[,3:4], as.numeric)
data[,14] <- sapply(data[14], as.numeric)

# Characterising individal groups

groupData <- list()
groupDataDEG <- list()
groupDataNonDEG <- list()

for (i in 1:nrow(groups)) {
  groupDatasets <- data.frame()
  for (sheetName in groups[i, 2:ncol(groups)]) {
    if (is.na(sheetName)) next
    print(sheetName)
    addData <- data[data$origin == sheetName,]
    sprintf("Adding %i genes!", nrow(addData))
    print(nrow(addData))
    groupDatasets <- rbind(groupDatasets, addData)
  }
  
  numberOfDatasets <- sum(!is.na(groups[i,2:ncol(groups)]))
  
  ### All genes
  groupData[[groups$Groupname[i]]] <- groupAssessment(groupDatasets, numberOfDatasets)

  ### Only DEG genes
  groupDatasetsDEG <- groupDatasets[groupDatasets$ColAdjP < 0.05,]
  groupDataDEG[[groups$Groupname[i]]] <- groupAssessment(groupDatasetsDEG, numberOfDatasets)

  ### Only non-DEG genes
  groupDatasetsNonDEG <- groupDatasets[groupDatasets$ColAdjP >= 0.05,]
  if (nrow(groupDatasetsNonDEG) > 0 ) {
    groupDataNonDEG[[groups$Groupname[i]]] <- groupAssessment(groupDatasetsNonDEG, numberOfDatasets)
  }
}

# prepare data for heatmap

# 1.: all genes (expressed & deferentially expressed)

heatmapDataAll <- groupData[[1]][,c("hgnc_id", "reproducibility")]
colnames(heatmapDataAll) <- c("hgnc_id", names(groupData)[1] )

for (i in 2:length(groupData)) {
  dataToAdd <- groupData[[i]][,c("hgnc_id", "reproducibility")]
  colnames(dataToAdd) <- c("hgnc_id", names(groupData)[i] )
  heatmapDataAll <- merge(heatmapDataAll, dataToAdd, all = TRUE)
}

heatmapDataAll[is.na(heatmapDataAll)] <- 0
rownames(heatmapDataAll) <- heatmapDataAll[,1]
heatmapDataAll <- heatmapDataAll[-1]

library(pheatmap)
pdf(file = "HeatmapAll.pdf")
pheatmap(heatmapDataAll, show_rownames = FALSE, scale = "none", legend = TRUE, fontsize = 15)
dev.off()

# 2.: differentially expressed

heatmapDataDEG <- groupDataDEG[[1]][,c("hgnc_id", "reproducibility")]
colnames(heatmapDataDEG) <- c("hgnc_id", names(groupDataDEG)[1] )

for (i in 2:length(groupDataDEG)) {
  dataToAdd <- groupDataDEG[[i]][,c("hgnc_id", "reproducibility")]
  colnames(dataToAdd) <- c("hgnc_id", names(groupDataDEG)[i] )
  heatmapDataDEG <- merge(heatmapDataDEG, dataToAdd, all = TRUE)
}

heatmapDataDEG[is.na(heatmapDataDEG)] <- 0
rownames(heatmapDataDEG) <- heatmapDataDEG[,1]

library(writexl)
write_xlsx(heatmapDataDEG, path = "DEGs_occurrence.xlsx")

heatmapDataDEG <- heatmapDataDEG[-1]

pdf(file = "HeatmapDEG.pdf")
pheatmap(heatmapDataDEG, show_rownames = FALSE, scale = "none", legend = TRUE, fontsize = 15)
dev.off()

# plot distribution of reproducibility

pdf(file = "Group_reproducibility_All.pdf")
par(mar=c(18,5,1,1))
boxplot(heatmapDataAll, las = 3, ylab = "Reproducibility", cex.lab = 1.5, cex.axis = 1.5)
dev.off()
pdf(file = "Group_reproducibility_DEG.pdf")
par(mar=c(18,5,1,1))
boxplot(heatmapDataDEG, las = 3, ylab = "Reproducibility", cex.lab = 1.5, cex.axis = 1.5)
dev.off()

# plot Foldchange agreement

fcaDataDEG <- groupDataDEG[[1]][,c("hgnc_id", "fcAgreement")]
colnames(fcaDataDEG) <- c("hgnc_id", names(groupDataDEG)[1] )

for (i in 2:length(groupDataDEG)) {
  dataToAdd <- groupDataDEG[[i]][,c("hgnc_id", "fcAgreement")]
  colnames(dataToAdd) <- c("hgnc_id", names(groupDataDEG)[i] )
  fcaDataDEG <- merge(fcaDataDEG, dataToAdd, all = TRUE)
}
fcaDataDEG <- fcaDataDEG[-1]

pdf(file = "FoldChangeAgreement_and_histos.pdf")
par(mar=c(18,5,1,1))
boxplot(fcaDataDEG, las = 3, ylab = "Fold change agreement", cex.lab = 1.5, cex.axis = 1.5)
hist(fcaDataDEG[,1], main = colnames(fcaDataDEG)[1], xlab = "Fold change agreement")
hist(fcaDataDEG[,2], main = colnames(fcaDataDEG)[2], xlab = "Fold change agreement")
hist(fcaDataDEG[,3], main = colnames(fcaDataDEG)[3], xlab = "Fold change agreement")
hist(fcaDataDEG[,4], main = colnames(fcaDataDEG)[4], xlab = "Fold change agreement")
hist(fcaDataDEG[,5], main = colnames(fcaDataDEG)[5], xlab = "Fold change agreement")
hist(fcaDataDEG[,6], main = colnames(fcaDataDEG)[6], xlab = "Fold change agreement")
dev.off()

# prepare Venn Diagram

library(ggVennDiagram)
library(ggplot2)
g1 <- rownames(heatmapDataDEG[heatmapDataDEG[1] !=0,])
g2 <- rownames(heatmapDataDEG[heatmapDataDEG[2] !=0,])
g3 <- rownames(heatmapDataDEG[heatmapDataDEG[3] !=0,])
g4 <- rownames(heatmapDataDEG[heatmapDataDEG[4] !=0,])
g5 <- rownames(heatmapDataDEG[heatmapDataDEG[5] !=0,])
g6 <- rownames(heatmapDataDEG[heatmapDataDEG[6] !=0,])
commonMouse <- intersect(g3,g4)
commonMouse <- intersect(commonMouse,g5)
myList <- list(g1,g2,g3,g4,g5,g6,commonMouse)
names(myList) <- c(colnames(heatmapDataDEG), "Mouse brain")

pdf(file = "VennDiagramm_wo_labels.pdf", width = 5.5)
p1 <- ggVennDiagram(myList[c(1,2)], label_alpha = 0.5, force_upset = FALSE, label_size = 5, set_size = 5, category.names = "")
p1 + scale_x_continuous(expand = expansion(mult = .5))
p1 <- ggVennDiagram(myList[c(1,3)], label_alpha = 0.5, force_upset = FALSE, label_size = 5, set_size = 5, category.names = "")
p1 + scale_x_continuous(expand = expansion(mult = .5))
p1 <- ggVennDiagram(myList[c(1,4)], label_alpha = 0.5, force_upset = FALSE, label_size = 5, set_size = 5, category.names = "")
p1 + scale_x_continuous(expand = expansion(mult = .5))
p1 <- ggVennDiagram(myList[c(1,5)], label_alpha = 0.5, force_upset = FALSE, label_size = 5, set_size = 5, category.names = "")
p1 + scale_x_continuous(expand = expansion(mult = .5))
p1 <- ggVennDiagram(myList[c(1,6)], label_alpha = 0.5, force_upset = FALSE, label_size = 5, set_size = 5, category.names = "")
p1 + scale_x_continuous(expand = expansion(mult = .5))
p1 <- ggVennDiagram(myList[c(3,4,5)], label_alpha = 0.5, force_upset = FALSE)
p1 + scale_x_continuous(expand = expansion(mult = .5))
p1 <- ggVennDiagram(myList[c(1,2,6,7)], label_alpha = 0.5, force_upset = FALSE)
p1 + scale_x_continuous(expand = expansion(mult = .5))
dev.off()

# violin plots mean FC, sd FC
library(ggplot2)

fullData <- data.frame()
processData <- groupDataDEG
for (i in names(processData)) {
  processData[[i]][is.na(processData[[i]]$fcAgreement), "fcAgreement"] <- -1
  # prepare full data sets for violin plots of mean l2fc and sd l2fc
  tmp <- processData[[i]]
  tmp$origin <- i
  fullData <- rbind(fullData, tmp)
}
write.table(fullData, file = "GroupViolinPlots_DEG_mean_sd_L2FC.tsv", quote=FALSE, sep='\t')

fullData <- read.csv2("GroupViolinPlots_DEG_mean_sd_L2FC.tsv", header = TRUE, sep = "\t")
fullData[,2:6] <- sapply(fullData[2:6], as.numeric)
dataToPlot <- fullData[fullData$meanLog2FC < 1e100 & fullData$meanLog2FC > -1e100,]

# reorder
library(dplyr)
dataToPlot <- dataToPlot %>%
  mutate( origin=factor(origin,levels=c("Sheep brain", "Mouse brain (6-15 months)", "Mouse brain (12-14 weeks)", "Mouse brain (8-9 weeks)", "Human stem cell line", "Human brain (all)")) )

pdf(file="MeanFoldChange_DEG.pdf", bg="white", width = 4, height = 10)
ggplot(dataToPlot, aes(x = origin, y = meanLog2FC)) +
  geom_violin() +
  coord_flip() +
  xlab("") +
  ylab("Mean Log2FC")
dev.off()

