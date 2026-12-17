library(DESeq2)
library(ggplot2)
library(tximport)
library(pheatmap)

source('functions.R')
save.dir <- 'results/Quad/'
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
metadata <- read.csv('metadata/Quad-metadata.csv', row.names = 1)
metadata <- metadata[metadata$Condition_and_Cre %in% c('2ddox_neg', '2ddox_pos'),]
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
plotPCA(vsd, intgroup = "Batch", ntop = nrow(vsd)) + theme_classic()
plotPCA(vsd, intgroup = "Sex", ntop = nrow(vsd)) + theme_classic()
plotPCA(vsd, intgroup = "AnimalID") + theme_classic()


## cosine similarity, hierarchical clustering
## using all genes
cos_mat <- assay(vsd)
library(lsa)
## clustering by cre and batch
cosine_similarity_matrix <- cosine(cos_mat)
heatmap(cosine_similarity_matrix)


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
  batch = metadata$Sex,
  batch2 = metadata$Batch
)


## plot PCA
plotPCAlimma(all_batch_vst, metadata, intgroup = 'Condition_and_Cre_Label') + theme_classic() + 
  ggtitle('PCA') + theme(text = element_text(size = 12)) +
  scale_color_manual(values=col.list)
#ggsave(paste0(save.dir, 'Plots/PCA-plot-2ddox-samples.pdf'), height = 3.5, width = 5.8)
#ggsave(paste0(save.dir, 'Plots/PCA-plot-2ddox-samples.svg'), height = 3.5, width = 5.8)

plotPCAlimma(all_batch_vst, metadata, intgroup = 'Condition_and_Cre_Label', pcsToUse = 3:4) + theme_classic() + 
  ggtitle('PCA') + theme(text = element_text(size = 20))+scale_color_manual(values=col.list)

plotPCAlimma(all_batch_vst, metadata, intgroup = 'AnimalID', pcsToUse = 3:4) + theme_classic() + 
  ggtitle('PCA') + theme(text = element_text(size = 20)) 

plotPCAlimma(all_batch_vst, metadata, intgroup = 'Batch') + theme_classic() + 
  ggtitle('PCA') + theme(text = element_text(size = 20)) 


dds <- DESeqDataSetFromTximport(txi, colData = metadata, design = ~Batch+Sex+Condition_and_Cre)
dds <- DESeq(dds)


contrast = 'Condition_and_Cre'
comp.condition = '2ddox_pos'
ref.condition = '2ddox_neg'
res <- ComputeDEGs(dds, vsd, metadata, contrast, comp.condition, 
                   ref.condition, tx2gene)

res$significant <- rep('ns', nrow(res))
res$significant[res$padj < 0.05 & res$log2FoldChange > 0.5] <- 'up'
res$significant[res$padj < 0.05 & res$log2FoldChange < -0.5] <- 'down'

res <- res[res[,paste0('mean.', comp.condition)] > 1.0 | res[,paste0('mean.', ref.condition)] > 1.0, ]
## remove genes only in one sample
res <- res[rowSums(res[,colnames(res) %in% rownames(metadata)[metadata$Batch == 'batch3']] > 0) > 1,]

## save results
write.csv(res, paste0(save.dir, 'Files/DEGs-Quad', comp.condition, '-vs-', ref.condition, '.csv'))


## volcano plot
PlotVolcano(res, l2fc.thresh = 0.5, padj.thresh = 0.05, genes.label.up = c(res$geneSymbol[res$significant == 'up'][1:5]),
            genes.label.down = c(res$geneSymbol[res$significant == 'down'][1:5])) +
  ggtitle(paste0('DEGs Volcano Plot ', comp.condition, ' vs ', ref.condition))
#ggsave(paste0(save.dir, 'Plots/Volcano-Quad', comp.condition, '-vs-', ref.condition, '.pdf'), height = 5.5, width = 8)


## box plot of OSKM levels
gene.plot <- 'Pou5f1'

plot.data <- metadata
ens.gene <- tx2gene[tx2gene$GENENAME == gene.plot, 'GENEID'][1]
plot.data$genevsd <- assay(vsd)[ens.gene,]

ggplot(plot.data, aes(x = Condition_and_Cre_Label, y = genevsd, fill = Condition_and_Cre_Label)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.9) + geom_jitter(height = 0, width = 0.1) +
  xlab('Group') + ylab(gene.plot) + scale_fill_manual(values = col.list) +
  theme_classic() + theme(legend.position = 'None') + theme(text = element_text(size = 16)) +
  ggtitle(paste0('Quad ', gene.plot, ' Expression vsd')) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1.0, hjust=1.05)) 
#ggsave(paste0(save.dir, 'Plots/Boxplot-Quad-2ddox-', gene.plot, '-vsd.pdf'), height = 5, width = 7)


## gene expression heatmap

all_batch_vst_sub <- all_batch_vst
metadata_sub <- metadata



## fast to slow
gene.symbols <- c('Myh4', 'Tbx15', 'Eya1', 'Sox6', 'Atp2a1', 'Tnnc2', 'Tnni2',
                  'Tnni3', 'Myh1', 'Myh2', 'Prox1', 'Hdac9', 'Tnni1', 'Atp2a2',
                  'Tnnt1', 'Cdk6', 'Myh7b', 'Myh7', 'Tnnc1')
                  
                  
## lipid and glucose metabolism
gene.symbols <- c('Slc25a20', 'Acaa2', 'Fabp3', 'Etfdh', 'Etfa',
                  'Cpt2', 'Fabp5', 'Cpt1a', 'Slc2a4', 'Hk2',
                  'Eno3', 'Pfkm', 'Ldha', 'Pkm', 'Gapdh', 'Pgk1', 'Aldoa',
                  'Pgam2')

                  
ensembl.symbols  = mapIds(org.Mm.eg.db, gene.symbols, "ENSEMBL", "SYMBOL")
gene.symbols <- names(ensembl.symbols)[ensembl.symbols %in% rownames(all_batch_vst_sub)]
ensembl.symbols <- ensembl.symbols[ensembl.symbols %in% rownames(all_batch_vst_sub)]
mat  <- all_batch_vst_sub[ensembl.symbols, ]
colnames(mat) <- gsub(' ', '_', paste0(metadata_sub$Condition_and_Cre, '_', metadata_sub$AnimalID))

dim(mat)
rownames(mat) <- gene.symbols

anno2 <- data.frame(metadata_sub[,c('Condition_and_Cre_Label')])
colnames(anno2) <- c('Condition_and_Cre_Label')
rownames(anno2) <- colnames(mat)


anno2$Condition_and_Cre_Label <- factor(anno2$Condition_and_Cre_Label, levels = c('Young 2d Dox OSKM-', 'Young 2d Dox OSKM+'))
anno2 <- anno2[order(anno2$Condition_and_Cre_Label), ,drop = F]
mat <- mat[,rownames(anno2)]

breaksList = seq(-1.6, 1.6, by = 0.1)

#file.name = paste0(save.dir, "Plots/heatmap-Fig1-fast-to-slow-2ddox-samples-.pdf")
#pdf(file = file.name, height = 5.5, width = 7)
#file.name = paste0(save.dir, 'Plots/heatmap-Fig3A-2ddox-samples-.pdf')
#pdf(file = file.name, height = 5.5, width = 7)
pheatmap(mat, 
         breaks = breaksList,
         color = colorspace::diverge_hsv(length(breaksList)),
         cluster_cols =F, 
         fontsize = 10,
         scale = 'row',
         annotation_colors = 
           list(Condition_and_Cre_Label = c(`Young 2d Dox OSKM-` = '#DCDADE', `Young 2d Dox OSKM+` = '#d4558b')),
         cluster_rows = F,
         annotation_col = anno2)
#dev.off()

#file.name = paste0(save.dir, "Plots/heatmap-Fig1-fast-to-slow-2ddox-samples-.svg")
#svg(file = file.name, height = 5.5, width = 7)
#file.name = paste0(save.dir, 'Plots/heatmap-Fig3A-2ddox-samples-.svg')
#svg(file = file.name, height = 5.5, width = 7)
pheatmap(mat, 
         breaks = breaksList,
         color = colorspace::diverge_hsv(length(breaksList)),
         cluster_cols =F, 
         fontsize = 10,
         scale = 'row',
         annotation_colors = 
           list(Condition_and_Cre_Label = c(`Young 2d Dox OSKM-` = '#DCDADE', `Young 2d Dox OSKM+` = '#d4558b')),
         cluster_rows = F,
         annotation_col = anno2)
#dev.off()


## GO pathways
## 4 week trained mice trained vs untrained DEGs Furrer et al. - 707 DEGs
trained.vs.untrained <- read.csv("data/external/Furrer-steady-state-WT-trained-vs-untrained.csv")
colnames(trained.vs.untrained) <- c("Name", "log2FoldChange", "pval")
trained.vs.untrained <- as.data.frame(trained.vs.untrained)
trained.vs.untrained <- trained.vs.untrained[!(is.na(trained.vs.untrained$pval)),]
trained.vs.untrained <- trained.vs.untrained[trained.vs.untrained$pval < 0.1,]
trained.vs.untrained.up <- trained.vs.untrained[trained.vs.untrained$log2FoldChange > 0,]
trained.vs.untrained.dn <- trained.vs.untrained[trained.vs.untrained$log2FoldChange < 0,]

degs.go <- res
print(table(degs.go$significant))


hyper.g.summary.up <- RunGO(degs.go$geneSymbol[degs.go$significant == 'up'])
hyper.g.summary.up <- hyper.g.summary.up[hyper.g.summary.up$Size < 1800 & hyper.g.summary.up$Count > 1,]
save.name <- paste0(save.dir, 'Files/', 'GO-up-', comp.condition, '-vs-', ref.condition, '.csv')
print(save.name)
write.csv(hyper.g.summary.up, save.name)


hyper.g.summary.dn <-  RunGO(degs.go$geneSymbol[degs.go$significant == 'down'])
hyper.g.summary.dn <- hyper.g.summary.dn[hyper.g.summary.dn$Size < 1800 & hyper.g.summary.dn$Count > 1,]
save.name <- paste0(save.dir, 'Files/', 'GO-down-', comp.condition, '-vs-', ref.condition, '.csv')
print(save.name)
write.csv(hyper.g.summary.dn, save.name)


if(length(intersect(degs.go$geneSymbol[degs.go$padj < 0.05 & degs.go$log2FoldChange >0], 
                    trained.vs.untrained.up$Name)) > 0){
  hyper.g.summary.up <- RunGO(intersect(degs.go$geneSymbol[degs.go$padj < 0.1 & degs.go$log2FoldChange >0], 
                                        trained.vs.untrained.up$Name))
  hyper.g.summary.up <- hyper.g.summary.up[hyper.g.summary.up$Size < 1800 & hyper.g.summary.up$Count > 1,]
  save.name <- paste0(save.dir, 'Files/', 'GO-up-intersect-exercise-', comp.condition, '-vs-', ref.condition, '.csv')
  print(save.name)
  write.csv(hyper.g.summary.up, save.name) 
}


if(length(intersect(degs.go$geneSymbol[degs.go$padj < 0.05 & degs.go$log2FoldChange <0], 
                    trained.vs.untrained.dn$Name)) > 0){
  hyper.g.summary.dn <- RunGO(intersect(degs.go$geneSymbol[degs.go$padj < 0.1 & degs.go$log2FoldChange <0], 
                                        trained.vs.untrained.dn$Name))
  hyper.g.summary.dn <- hyper.g.summary.dn[hyper.g.summary.dn$Size < 1800 & hyper.g.summary.dn$Count > 1,]
  save.name <- paste0(save.dir, 'Files/', 'GO-down-intersect-exercise-', comp.condition, '-vs-', ref.condition, '.csv')
  print(save.name)
  write.csv(hyper.g.summary.dn, save.name) 
}


## bar plot of pathways

## plot top GO pathways
selected.pathway.names <- c('actin-mediated cell contraction', 'oxoacid metabolic process',
                            'transition between fast and slow fiber', 'regulation of striated muscle contraction',
                            'striated muscle cell development', 'glycerolipid metabolic process', 'muscle cell differentiation',
                            #
                            'negative regulation of catalytic activity', 'regulation of programmed cell death',
                            'response to muscle inactivity', 'positive regulation of T cell migration', 
                            'regulation of lymphocyte migration', 'negative regulation of protein metabolic process'
)


go.files <- list.files(paste0(save.dir, 'Files'))
go.file.up <- go.files[grepl('up-intersect-exercise-2ddox_pos', go.files)]
go.file.down <- go.files[grepl('down-intersect-exercise-2ddox_pos', go.files)]

go.analysis.up <- read.csv(paste0(save.dir, 'Files/', go.file.up), row.names =1)
go.analysis.up$Direction <- rep('up', nrow(go.analysis.up))
go.analysis.down <- read.csv(paste0(save.dir, 'Files/', go.file.down), row.names =1)
go.analysis.down$Direction <- rep('down', nrow(go.analysis.down))

go.analysis.combined <- rbind(go.analysis.up, go.analysis.down)
go.analysis.combined <- go.analysis.combined[go.analysis.combined$Term %in% selected.pathway.names,]
go.analysis.combined$Term <- factor(go.analysis.combined$Term, levels = rev(selected.pathway.names))


ggplot(go.analysis.combined[go.analysis.combined$Direction == 'up',], 
       aes(x = Term, y = -log10(AdjPvalue), fill = Direction)) +
  geom_bar(stat = 'identity') + coord_flip() + theme_classic() +
  theme(text = element_text(size = 14)) +
  theme(plot.title = element_text(size = 12)) +
  scale_fill_manual(values = list(up = '#E76868', down = '#35A6DA')) +
  ggtitle('GO pathways up-regulated genes, OSKM and Exercise') + theme(legend.position = 'None')
#ggsave(paste0(save.dir, 'Plots/GO-up-2ddox-intersect-exercise.pdf'), height = 4, width = 7.5)


ggplot(go.analysis.combined[go.analysis.combined$Direction == 'down' &
                              go.analysis.combined$Term != 'oxoacid metabolic process',], 
       aes(x = Term, y = -log10(AdjPvalue), fill = Direction)) +
  geom_bar(stat = 'identity') + coord_flip() + theme_classic() +
  theme(text = element_text(size = 14)) +
  theme(plot.title = element_text(size = 12)) +
  scale_fill_manual(values = list(up = '#E76868', down = '#35A6DA')) +
  ggtitle('GO pathways down-regulated genes, OSKM and Exercise') + theme(legend.position = 'None')
#ggsave(paste0(save.dir, 'Plots/GO-down-2ddox-intersect-exercise.pdf'), height = 4, width = 8)


