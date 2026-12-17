library(AnnotationDbi)
library(org.Mm.eg.db)
library(org.Hs.eg.db)
library(org.Rn.eg.db)

## GSEA
library(clusterProfiler)

RunGSEA <- function(degs, species = 'Mouse'){
  
  # we want the log2 fold change 
  original_gene_list <- degs$log2FoldChange
  names(original_gene_list) <- degs$geneSymbol
  gene_list<-na.omit(original_gene_list)
  # sort the list in decreasing order (required for clusterProfiler)
  gene_list = sort(gene_list, decreasing = TRUE)
  
  if(species == 'Mouse'){org.use = org.Mm.eg.db}
  if(species == 'Human'){org.use = org.Hs.eg.db}
  if(species == 'Rat'){org.use = org.Rn.eg.db}
  
  gse <- gseGO(geneList=gene_list, 
               ont ="BP", 
               keyType = 'SYMBOL', 
               minGSSize = 0, 
               maxGSSize = 10000, 
               pvalueCutoff = 1.0, 
               verbose = TRUE, 
               OrgDb = org.use, 
               pAdjustMethod = "BH")
  
  plot.table <- gse@result
  return(plot.table)
}

