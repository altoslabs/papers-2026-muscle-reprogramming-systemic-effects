library(DESeq2)
library(ggplot2)
library(tximport)

source('functions.R')
save.dir <- 'results/Heart/'
dir.create(paste0(save.dir, 'Files'), recursive = TRUE, showWarnings = FALSE)
dir.create(paste0(save.dir, 'Plots'), recursive = TRUE, showWarnings = FALSE)


col.list <- list(`Young 2d Dox OSKM-` = '#DCDADE', `Young 2d Dox OSKM+` = '#d4558b',
                 `Young 2x cycles Dox OSKM-` = '#c0c0c0', `Young 2x cycles Dox OSKM+` = '#ff9301',
                 `Old 11x cycles Dox OSKM-` = '#929292' , `Old 11x cycles Dox OSKM+` = '#189051')


## load data from tximport
rna.data.path <- '/path/to/data/'
txi <- tximport(rna.data.path)

## load tx2gene
tx2gene <- read.table('metadata/salmon_tx2gene.tsv.gz', sep = '\t')
colnames(tx2gene) <- c("TXNAME", "GENEID", "GENENAME")

## load metadata
metadata <- read.csv('metadata/Heart-metadata.csv', row.names = 1)
txi$abundance <- txi$abundance[,rownames(metadata)]
txi$length <- txi$length[,rownames(metadata)]
txi$counts <- txi$counts[,rownames(metadata)]


## run DESeq2
dds <- DESeqDataSetFromTximport(txi, metadata, ~ Sex + Condition_and_Cre) 
dds <- DESeq(dds)

## check the sex and batch effects
vsd <- vst(dds, blind = FALSE) 

## plot PCA without batch correction
plotPCA(vsd, intgroup = "Condition_and_Cre", ntop = nrow(vsd)) + theme_classic()
plotPCA(vsd, intgroup = "Cre", ntop = nrow(vsd)) + theme_classic()
plotPCA(vsd, intgroup = "Sex", ntop = nrow(vsd)) + theme_classic()


library(limma)
design_str = ~Condition_and_Cre

ddsFiltered <- dds[rowSums(assay(dds) > 5) > 2,]
rawCountsFiltered <- counts(ddsFiltered, normalized = F)
expr_mtx_norm_log2 <- log2(rawCountsFiltered+1)
# remove any missing values
expr_mtx_norm_log2[is.na(expr_mtx_norm_log2) | is.infinite(expr_mtx_norm_log2)] = 0

design_mtx <- stats::model.matrix(stats::as.formula(design_str), data = colData(ddsFiltered))

all_batch_vst <- removeBatchEffect(
  expr_mtx_norm_log2,
  design = design_mtx,
  batch = metadata$Sex
)

## plot PCA
plotPCAlimma(all_batch_vst, metadata, intgroup = 'Condition_and_Cre_Label', pcsToUse =1:2) + theme_classic() + 
  ggtitle('Heart') + theme(text = element_text(size = 12)) +
  scale_color_manual(values=col.list)
#ggsave(paste0(save.dir, 'Plots/PCA-plot-all-samples-Heart.pdf'), height = 3.8, width = 6.6)
#ggsave(paste0(save.dir, 'Plots/PCA-plot-all-samples-Heart.svg'), height = 3.8, width = 6.6)


plotPCAlimma(all_batch_vst, metadata, intgroup = 'Condition_and_Cre_Label', pcsToUse = 3:4) + theme_classic() + 
  ggtitle('PCA') + theme(text = element_text(size = 20)) +
  scale_color_manual(values=col.list)
#ggsave(paste0(save.dir, 'Plots/PCA-plot-all-samples-PCs34.pdf'), height = 5, width = 7.5)


plotPCAlimma(all_batch_vst, metadata, intgroup = 'Sex') + theme_classic() + 
  ggtitle('PCA') + theme(text = element_text(size = 20)) 


dds <- DESeqDataSetFromTximport(txi, colData = metadata, design = ~Sex+Condition_and_Cre)
dds <- DESeq(dds)


contrast = 'Condition_and_Cre'
comp.condition = 'Dox2_pos'
ref.condition = 'Dox2_neg'
res <- ComputeDEGs(dds, vsd, metadata, contrast, comp.condition, 
                   ref.condition, tx2gene)

res$significant <- rep('ns', nrow(res))
res$significant[res$padj < 0.05 & res$log2FoldChange > 0.5] <- 'up'
res$significant[res$padj < 0.05 & res$log2FoldChange < -0.5] <- 'down'

res <- res[res[,paste0('mean.', comp.condition)] > 1.0 | res[,paste0('mean.', ref.condition)] > 1.0, ]
## remove genes only in one sample
res <- res[rowSums(res[,colnames(res) %in% rownames(metadata)] > 0) > 1,]

## save results
write.csv(res, paste0(save.dir, 'Files/DEGs-Heart', comp.condition, '-vs-', ref.condition, '.csv'))


## volcano plot
PlotVolcano(res, l2fc.thresh = 0.5, padj.thresh = 0.05, genes.label.up = res$geneSymbol[res$significant == 'up'][1:5],
            genes.label.down = res$geneSymbol[res$significant == 'down'][1:5]) +
  ggtitle(paste0('DEGs Volcano Plot ', comp.condition, ' vs ', ref.condition))
#ggsave(paste0(save.dir, 'Plots/Volcano-Heart', comp.condition, '-vs-', ref.condition, '.pdf'), height = 5.5, width = 8)


## box plot of OSKM levels
gene.plot <- 'Pou5f1'

plot.data <- metadata
ens.gene <- tx2gene[tx2gene$GENENAME == gene.plot, 'GENEID'][1]
plot.data$genevsd <- all_batch_vst[ens.gene,]
plot.data$genetpm <- txi$abundance[ens.gene,]


plot.data$Condition_and_Cre_Label <- factor(plot.data$Condition_and_Cre_Label,
                                            levels = c('Young 2d Dox OSKM-', 'Young 2d Dox OSKM+',
                                                       'Young 2x cycles Dox OSKM-', 'Young 2x cycles Dox OSKM+',
                                                       'Old 11x cycles Dox OSKM-', 'Old 11x cycles Dox OSKM+'))

ggplot(plot.data, aes(x = Condition_and_Cre_Label, y = genetpm, fill = Condition_and_Cre_Label)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.9) + geom_jitter(height = 0, width = 0.1) +
  xlab('Group') + ylab(gene.plot) + scale_fill_manual(values = col.list) +
  theme_classic() + theme(legend.position = 'None') + theme(text = element_text(size = 16)) +
  ggtitle(paste0('Heart ', gene.plot, ' Expression TPM')) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1.0, hjust=1.05)) 
#ggsave(paste0(save.dir, 'Plots/Boxplot-Heart-', gene.plot, '-TPM.pdf'), height = 5, width = 7)
#ggsave(paste0(save.dir, 'Plots/Boxplot-Heart-', gene.plot, '-TPM.svg'), height = 5, width = 7)


ggplot(plot.data, aes(x = Condition_and_Cre_Label, y = genevsd, fill = Condition_and_Cre_Label)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.9) + geom_jitter(height = 0, width = 0.1) +
  xlab('Group') + ylab(gene.plot) + scale_fill_manual(values = col.list) +
  theme_classic() + theme(legend.position = 'None') + theme(text = element_text(size = 16)) +
  ggtitle(paste0('Heart ', gene.plot, ' Expression VST')) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1.0, hjust=1.05)) 
#ggsave(paste0(save.dir, 'Plots/Boxplot-Heart-', gene.plot, '-VST.pdf'), height = 5, width = 7)
#ggsave(paste0(save.dir, 'Plots/Boxplot-Heart-', gene.plot, '-VST.svg'), height = 5, width = 7)


## GO pathways

deg.files <- list.files(paste0(save.dir, 'Files'))
deg.files <- deg.files[grepl('DEG', deg.files)]

for(deg.file in deg.files){
  print(deg.file)
  
  degs.go <- read.csv(paste0(save.dir, 'Files/', deg.file), row.names =1)
  
  print(table(degs.go$significant))
  
  hyper.g.summary.up <- RunGO(degs.go$geneSymbol[degs.go$significant == 'up'])
  hyper.g.summary.up <- hyper.g.summary.up[hyper.g.summary.up$Size < 1200 & hyper.g.summary.up$Count > 1,]
  
  save.name <- paste0(save.dir, 'Files/', 'GO-up-', substr(deg.file, 6, nchar(deg.file)))
  print(save.name)
  write.csv(hyper.g.summary.up, save.name)
  
  hyper.g.summary.dn <-  RunGO(degs.go$geneSymbol[degs.go$significant == 'down'])
  hyper.g.summary.dn <- hyper.g.summary.dn[hyper.g.summary.dn$Size < 1200 & hyper.g.summary.dn$Count > 1,]
  
  save.name <- paste0(save.dir, 'Files/', 'GO-down-', substr(deg.file, 6, nchar(deg.file)))
  print(save.name)
  write.csv(hyper.g.summary.dn, save.name)
}


for(deg.file in deg.files){
  print(deg.file)
  
  degs.go <- read.csv(paste0(save.dir, 'Files/', deg.file), row.names =1)
  
  print(table(degs.go$significant))
  
  hyper.g.summary.up <- RunGO(degs.go$geneSymbol[degs.go$padj < 0.05 & degs.go$log2FoldChange > 0])
  hyper.g.summary.up <- hyper.g.summary.up[hyper.g.summary.up$Size < 1200 & hyper.g.summary.up$Count > 1,]
  
  save.name <- paste0(save.dir, 'Files/', 'GO-up-', substr(deg.file, 6, (nchar(deg.file)-4)), '-LFC0.csv')
  print(save.name)
  write.csv(hyper.g.summary.up, save.name)
  
  hyper.g.summary.dn <-  RunGO(degs.go$geneSymbol[degs.go$padj < 0.05 & degs.go$log2FoldChange < 0])
  hyper.g.summary.dn <- hyper.g.summary.dn[hyper.g.summary.dn$Size < 1200 & hyper.g.summary.dn$Count > 1,]
  
  save.name <- paste0(save.dir, 'Files/', 'GO-down-', substr(deg.file, 6, (nchar(deg.file)-4)), '-LFC0.csv')
  print(save.name)
  write.csv(hyper.g.summary.dn, save.name)
}
