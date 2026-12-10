library(readxl)
library(biomaRt)

setwd("set/to/location/of/input/file")

# Indicate in the source excel file, where the import information is stored, it should have this format:
# SheetName (name of sheet containg data)	ColGeneName (column in that sheet with gene name)	ColLog2FC (column in thath sheet storing Log2FC values)	ColAdjP	()colum in that sheet storing adjusted P-values GeneNaming (gene name encoding, currently, only HGNC is supported)
# II H t 1 3.10 A	A	E	C	HGNC
# II H t 1 3 A	A	E	C	HGNC
# ...

excelInputFileName <- "DEG-Analyses-Results.xlsx"
indexSheetName <- "Index"
indexRange <- "U1:Z80"

# load sheet "Index", get all info describing the setup of the individual sheets
indexInfo <- read_excel(excelInputFileName, sheet = indexSheetName, range = indexRange)

# remove sheets which did not contain FC/p-values ("IV H cl 3.22 Eb, "XVIII H cl 1.7.4 Gb", "XVIII H cl 8.4 Gb")
indexInfo <- indexInfo[-c(4,64,67),]

sheets <- as.data.frame(indexInfo$SheetName)
colnames(sheets) <- "sheetName"

# 1. Load each sheet separately

dataList <- lapply(sheets$sheetName, function(sheet) {
  print(paste("Loading ", sheet))
  if (indexInfo[sheets$sheetName==sheet, 5] != "HGNC") {
    print("Non-HGNC gene naming not supported.")
 }
  selectedColumns <- indexInfo[sheets$sheetName==sheet,2:4]
  colsToRead <- order(t(selectedColumns)) # t() avoids warning messages
  lowestColumn <- indexInfo[sheets$sheetName==sheet,colsToRead[1] + 1]
  highestColumn <- indexInfo[sheets$sheetName==sheet,colsToRead[length(colsToRead)] + 1]
  myColRange = paste(lowestColumn, highestColumn, sep=":")
  rawData <- read_excel(excelInputFileName, sheet = sheet, range = cell_limits(c(4,lowestColumn), c(NA, highestColumn)))
  colnames(rawData) <- LETTERS[seq(from = match(lowestColumn, LETTERS), to = match(highestColumn, LETTERS))]
  finalData <- rawData[as.character(selectedColumns)]
  colnames(finalData) <- colnames(selectedColumns)
  finalData$origin <- sheet
  finalData[,2:3] <- sapply(finalData[,2:3], as.numeric)
  
  # Remove version information from GeneIDs
  
  finalData$ColGeneName <- toupper(lapply(finalData$ColGeneName,  sub, pattern = "\\.\\d+$", replacement = "")) # for merging names and IDs using biomart, only upper case names are used
  
  # Decode sheet names
  
  values <- unlist(strsplit(sheet, " "))
  # 1: author (I - XXI)
  # 2: animal (H / M / S)
  # 3: material type (cl / t / pC)
  # 4: material source as 1.1.1
  # 5: Sequencing platform (A-I) and type (a-e)
  # 6: additional info

  finalData$author <- values[1]
  finalData$animal <- values[2]
  finalData$materialType <- values[3]
  finalData$materialSource <- values[4]
  finalData$sequencingPlatform <- substr(values[5], 1, 1)
  finalData$sequencingType <- substr(values[5], 2, 2)
  finalData$additionalInfo <- values[6]

  before <- nrow(finalData)

  # Clean up
  # Remove gene entries "NA" and "#N/A"
  finalData <- finalData[finalData$ColGeneName != "NA", ]
  finalData <- finalData[finalData$ColGeneName != "#N/A", ]
  # Remove entries w/o values
  finalData <- finalData[!(is.na(finalData$ColLog2FC) | is.na(finalData$ColAdjP)), ]
  
  # Quality Checking and reporting; remove file "SheetsQualityCheck.tsv" before running code!
  fileConn <- file("SheetsQualityCheck.tsv", open = "a")
  writeLines(sheet, fileConn)
  close(fileConn)
  write.table(head(finalData), file = "SheetsQualityCheck.tsv", append = TRUE, quote = FALSE, col.names = FALSE)
  write.table(tail(finalData), file = "SheetsQualityCheck.tsv", append = TRUE, quote = FALSE, col.names = FALSE)
  
  # Getting duplicate entries
  occur <- data.frame(table(finalData$ColGeneName))
  multipleEntries <- occur[occur$Freq > 1, 1] 
  for (entry in multipleEntries) {
    write.table(finalData[finalData$ColGeneName == entry,], file = "SheetStatisticsDoubleEntries.tsv", append = TRUE, quote = FALSE, col.names = FALSE)
  }
  
  # Melt multiple data to one
  for (entry in multipleEntries) {
    mE <- finalData[finalData$ColGeneName == entry,]
    degEntries <- mE[mE$ColAdjP < 0.05,]
    if (nrow(degEntries) > 0) {
      ml2fc <- mean(degEntries$ColLog2FC)
      mp <- max(degEntries$ColAdjP)
    } else {
      ml2fc <- mean(mE$ColLog2FC)
      mp <- max(mE$ColAdjP)
    }
    
    # Update & remove repeated entries
    doubleIndices <- which(finalData$ColGeneName == entry)
    finalData[doubleIndices[1], "ColLog2FC"] <- ml2fc
    finalData[doubleIndices[1], "ColAdjP"] <- mp
    doubleIndices <- doubleIndices[-1] # remove first index in which result was stored
    finalData <- finalData[-doubleIndices,] # remove all other entries from data
  }
  
  finalData$containsNonDEG <- max(finalData$ColAdjP) >= 0.05

  after <- nrow(finalData)
  DEGs <- nrow(finalData[finalData$ColAdjP < 0.05,])
  fileConn <- file("SheetStatistics.tsv", open = "a")
  writeLines(paste(sheet, before, after, DEGs, finalData$containsNonDEG[1], sum(is.na(finalData$ColLog2FC)), sum(is.na(finalData$ColAdjP)), is.numeric(finalData$ColLog2FC[1]), is.numeric(finalData$ColAdjP[1]), nrow(finalData) - length(unique(finalData$ColGeneName)),  sep = "\t"), fileConn)
  close(fileConn)

  if (is.na(indexInfo[sheets$sheetName==sheet, 6])) {
    finalData$weights <- 1.0
    } else {
      finalData$weights <- as.numeric(indexInfo[sheets$sheetName==sheet, 6])
    }
  return(finalData)
})

# Column order in resulting data: 1. GeneID, 2. Log2FC, 3. AdjP, 4. Origin (sheet name)

# 2. Get unique gene IDs 

# Select Ensembl as the BioMart database
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
#ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", host="https://jun2026.archive.ensembl.org")

# List attributes to find the exact names
#listAttributes(ensembl)

for (i in 1:length(dataList)) {
  entriesToMap <- nrow(dataList[[i]])
  # Use getBM to fetch HGNC IDs and HGNC symbols
  gene_info <- getBM(
    attributes = c('hgnc_symbol', 'hgnc_id'),
    filters = 'hgnc_symbol',
    values = dataList[[i]]$ColGeneName,
    mart = ensembl,
  )
  gene_info$hgnc_symbol <- toupper(gene_info$hgnc_symbol)
  gene_info <- gene_info[gene_info$hgnc_id != "",]
  
  successInFirst <- nrow(gene_info)
  
  # Trying synonyms for unresolved symbols
  
  # Gene_info is shorter than original list as only resolved names are returned!
  unresolved <- setdiff(dataList[[i]]$ColGeneName, gene_info$hgnc_symbol)
  unresolved <- toupper(unresolved)
 
  # 2nd try with aliases
  gene_info2 <- getBM(
    attributes = c('hgnc_symbol', 'external_synonym' , 'hgnc_id'),
    filters = 'external_synonym',
    values = unresolved,
    mart = ensembl,
  )
  gene_info2 <- gene_info2[gene_info2$hgnc_id != "",]
  gene_info2$hgnc_symbol <- toupper(gene_info2$hgnc_symbol)
  gene_info2$external_synonym <- toupper(gene_info2$external_synonym)
  
  successInSecond <- nrow(gene_info2)
  
  # Some synonyms might get mapped to same hgnc_ids, hard to choose which to take, just drop them all
  
  multipleEntries <- as.data.frame(table(gene_info2$hgnc_id))
  toDrop <- multipleEntries[multipleEntries$Freq > 1 & multipleEntries$Var1 != "", "Var1"]
  gene_info2 <- gene_info2[!(gene_info2$hgnc_id %in% toDrop),]
  
  # Drop entries for which no unique mapping exists
  
  multipleEntries <- as.data.frame(table(gene_info2$external_synonym))
  toDrop <- multipleEntries[multipleEntries$Freq > 1 & multipleEntries$Var1 != "", "Var1"]
  gene_info2 <- gene_info2[!(gene_info2$external_synonym %in% toDrop),]
  
  # Don't use additional info if this hgnc_id was already in first conversion
  
  toInclude <- setdiff(gene_info2$hgnc_id, gene_info$hgnc_id)
  gene_info2 <- gene_info2[gene_info2$hgnc_id %in% toInclude,]
  
  usefullInSecond <- nrow(gene_info2)
  
  gene_info$external_synonym <- NA
  colnames(gene_info2) <- c("external_synonym", "hgnc_symbol", "hgnc_id") # if synonym was matched, this is stored in hgnc_symbol and synonym stored in hgnc_symbol!
  identifiedGenes <- rbind(gene_info, gene_info2)
  
  dataList[[i]] <- merge(dataList[[i]], identifiedGenes, by.x = "ColGeneName", by.y = "hgnc_symbol", all=TRUE)
  
  fileConn <- file("MappingStatistics.tsv", open = "a")
  writeLines(paste(dataList[[i]]$origin[1], entriesToMap, successInFirst, successInSecond, usefullInSecond,  sep = "\t"), fileConn)
  close(fileConn)
  
  # Verify that all gene symbols are unique:
  
  myt <- as.data.frame(table(dataList[[i]]$hgnc_id))
  if (nrow(myt[myt$Freq != 1,]) != 0) {
    print("DUPLICATED HGNC IDs!")
  }
}

# unify all data and store as TSV

fullData <- as.data.frame(dataList[[1]])
for (i in 2:length(dataList)) {
  fullData <- rbind(fullData, as.data.frame(dataList[[i]]))
}

# write to file, excluding entries with missing hgnc_id
NAentries <- is.na(fullData$hgnc_id)
sprintf("%i NA entries (out of %i, i.e %f percent)", sum(NAentries), nrow(fullData), sum(NAentries) / nrow(fullData) * 100)
fullData <- fullData[!NAentries,]

write.table(fullData, file = 'fullData.v.1.0.tsv', quote=FALSE, sep='\t', col.names = NA)
