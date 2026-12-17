
deg.dir <- 'muscle_aging_pathways/DEGs/'

rat.aging <- read.csv(paste0(deg.dir, 'Shavlakadze-rat-aging-old-27Mo-vs-young-6Mo-male.csv'), row.names=1)
mouse.aging.circ <- read.csv(paste0(deg.dir, 'Kumar-mouse-aging-old-96w-vs-young-26w-male-and-female-ZT0-ZT4.csv'), row.names=1)
human.aging.lai <- read.csv(paste0(deg.dir, 'Lai2024-human-aging-old-vs-young-Male-China-snRNA.csv'), row.names=1)
mouse.aging.sarco <- read.table(paste0(deg.dir, 'SarcoAtlas-mouse-old-28Mo-vs-young-8Mo-EdgeR.tsv'), row.names=1,
                                header = T, sep = '\t')
rat.aging.sarco <- read.table(paste0(deg.dir, 'SarcoAtlas-rat-old-24Mo-vs-young-8Mo-EdgeR.tsv'), row.names=1,
                                header = T, sep = '\t')

colnames(human.aging.lai)[c(2, 5, 6)] <- c('log2FoldChange', 'padj', 'geneSymbol')
colnames(mouse.aging.sarco)[c(1,2,4)] <- c('geneSymbol', 'padj', 'log2FoldChange')
colnames(rat.aging.sarco)[c(1,2,4)] <- c('geneSymbol', 'padj', 'log2FoldChange')

deg.data.list <- list(rat.aging, mouse.aging.circ, 
                      human.aging.lai, mouse.aging.sarco, rat.aging.sarco)
names(deg.data.list) <- c('Rat_aging', 'Mouse_aging_circ', 
                          'Human_aging', 'Mouse_aging_sarco', 'Rat_aging_sarco')

for(i in 1:length(deg.data.list)){
  print(names(deg.data.list)[i])
  degs <- deg.data.list[[names(deg.data.list)[i]]]
  degs$comparison <- rep(names(deg.data.list)[i], nrow(degs))
  if(i == 1){
    combined.degs <- degs[,c('log2FoldChange', 'padj', 'geneSymbol', 'comparison')]
  } else{
    combined.degs <- rbind(combined.degs, degs[,c('log2FoldChange', 'padj', 'geneSymbol', 'comparison')])
  }
}

write.csv(combined.degs, paste0(deg.dir, 'combined-degs.csv'))


source('muscle_aging_pathways/RunGSEA_multi-species.R')

deg.dir <- 'muscle_aging_pathways/DEGs/'
combined.degs <- read.csv(paste0(deg.dir, 'combined-degs.csv'), row.names = 1)
comp.list <- unique(combined.degs$comparison)

for(comparison in comp.list){
  print(comparison)
  if(grepl('Mouse', comparison)){
    degs <- combined.degs[combined.degs$comparison == comparison,]
    gsea.res <- RunGSEA(degs, species = 'Mouse')
  }
  if(grepl('Human', comparison)){
    degs <- combined.degs[combined.degs$comparison == comparison,]
    gsea.res <- RunGSEA(degs, species = 'Human')
  }
  if(grepl('Rat', comparison)){
    degs <- combined.degs[combined.degs$comparison == comparison,]
    gsea.res <- RunGSEA(degs, species = 'Rat')
  }
  
  gsea.res$comparison <- rep(comparison, nrow(gsea.res))
  
  if(comparison == comp.list[1]){
    gsea.combined.res <- gsea.res
  } else{
    gsea.combined.res <- rbind(gsea.combined.res, gsea.res)
  }
}

write.csv(gsea.combined.res, paste0(deg.dir, 'combined-GSEA.csv'))


