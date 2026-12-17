

runDoubletFinder <- function(scd){
  library(DoubletFinder)
  
  sweep.res.list <- paramSweep(scd, PCs = 1:10, sct = TRUE, num.cores = 5)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  
  ## order by value, pick corresponding pK value
  bcmvn <- bcmvn[order(bcmvn$BCmetric, decreasing = T),]
  pk.val <- as.double(as.character(bcmvn$pK)[1])
  
  ## percent to use dataframe
  df <- data.frame(num.cells = c(3300, 4950, 6600, 8250, 9900, 11550,
                                 13200, 14850, 16500),
                   multiplet.rate = c(0.016, 0.024, 0.032,
                                      0.04, 0.048, 0.056, 0.064, 
                                      0.072, 0.08))
  df$diff.cells <- abs(df$num.cells - ncol(scd))
  df <- df[order(df$diff.cells, decreasing = F),]
  multiplet.rate.use <- df$multiplet.rate[1]
  
  nExp_poi <- round(multiplet.rate.use*nrow(scd@meta.data)) 
  
  scd <- doubletFinder(scd, PCs = 1:10, 
                       pN = 0.25, pK = pk.val, 
                       nExp = nExp_poi, 
                       sct = TRUE)
  
  doublet.column <- colnames(scd@meta.data)[grepl("DF.class", colnames(scd@meta.data))]
  cells.keep <- colnames(scd)[scd@meta.data[,doublet.column] == 'Singlet']
  
  scd <- subset(scd,
    cells = cells.keep
  )
  
  return(scd)
  
}
