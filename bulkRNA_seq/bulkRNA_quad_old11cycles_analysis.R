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
metadata <- metadata[metadata$Condition_and_Cre %in% c('Cyc11_Old_pos', 'Cyc11_Old_neg'),]
txi$abundance <- txi$abundance[,rownames(metadata)]
txi$length <- txi$length[,rownames(metadata)]
txi$counts <- txi$counts[,rownames(metadata)]


## run DESeq2
dds <- DESeqDataSetFromTximport(txi, metadata, ~ Sex + Condition_and_Cre) 
dds <- DESeq(dds)

vsd <- vst(dds, blind = FALSE) 

## plot PCA without batch correction
plotPCA(vsd, intgroup = "Condition_and_Cre", ntop = nrow(vsd)) + theme_classic()
plotPCA(vsd, intgroup = "Batch", ntop = nrow(vsd)) + theme_classic()
plotPCA(vsd, intgroup = "Sex", ntop = nrow(vsd)) + theme_classic()
plotPCA(vsd, intgroup = "AnimalID") + theme_classic()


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
plotPCAlimma(all_batch_vst, metadata, intgroup = 'Condition_and_Cre_Label') + theme_classic() + 
  ggtitle('PCA') + theme(text = element_text(size = 20)) +
  scale_color_manual(values=col.list)
#ggsave(paste0(save.dir, 'Plots/PCA-plot-old11cycles-samples.pdf'), height = 5, width = 7.5)

plotPCAlimma(all_batch_vst, metadata, intgroup = 'Condition_and_Cre_Label', pcsToUse = 3:4) + theme_classic() + 
  ggtitle('PCA') + theme(text = element_text(size = 20))+scale_color_manual(values=col.list)

plotPCAlimma(all_batch_vst, metadata, intgroup = 'AnimalID', pcsToUse = 1:2) + theme_classic() + 
  ggtitle('PCA') + theme(text = element_text(size = 20)) 

plotPCAlimma(all_batch_vst, metadata, intgroup = 'Sex') + theme_classic() + 
  ggtitle('PCA') + theme(text = element_text(size = 20)) 


dds <- DESeqDataSetFromTximport(txi, colData = metadata, design = ~Sex+Condition_and_Cre)
dds <- DESeq(dds)


contrast = 'Condition_and_Cre'
comp.condition = 'Cyc11_Old_pos'
ref.condition = 'Cyc11_Old_neg'
res <- ComputeDEGs(dds, vsd, metadata, contrast, comp.condition, 
                   ref.condition, tx2gene)

res$significant <- rep('ns', nrow(res))
res$significant[res$padj < 0.05 & res$log2FoldChange > 0.5] <- 'up'
res$significant[res$padj < 0.05 & res$log2FoldChange < -0.5] <- 'down'

res <- res[res[,paste0('mean.', comp.condition)] > 1.0 | res[,paste0('mean.', ref.condition)] > 1.0, ]
## remove genes only in one sample
res <- res[rowSums(res[,colnames(res) %in% rownames(metadata)] > 0) > 1,]

## save results
write.csv(res, paste0(save.dir, 'Files/DEGs-Quad', comp.condition, '-vs-', ref.condition, '.csv'))


## volcano plot
PlotVolcano(res, l2fc.thresh = 0.5, padj.thresh = 0.05, genes.label.up = c(res$geneSymbol[res$significant == 'up'][1:5], 'Pou5f1', 'Klf4'),
            genes.label.down = res$geneSymbol[res$significant == 'down'][c(1:5)]) +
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
#ggsave(paste0(save.dir, 'Plots/Boxplot-Quad-old11cycles-', gene.plot, '-vsd.pdf'), height = 5, width = 7)


## gene expression heatmap

all_batch_vst_sub <- all_batch_vst
metadata_sub <- metadata


## myokines/exerkines
gene.symbols <- c('Fgf21', 'Mstn', 'Ostn', 'Fndc5', 'Aplnr')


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


anno2$Condition_and_Cre_Label <- factor(anno2$Condition_and_Cre_Label, levels = c('Old 11x cycles Dox OSKM-', 
                                                                                  'Old 11x cycles Dox OSKM+'))

anno2 <- anno2[order(anno2$Condition_and_Cre_Label), ,drop = F]
mat <- mat[,rownames(anno2)]

breaksList = seq(-1.6, 1.6, by = 0.1)

#file.name = paste0(save.dir, "Plots/heatmap-old11cyc-samples-myokines-exerkines.pdf")
#pdf(file = file.name, height = 2.9, width = 7.5)
pheatmap(mat, 
         breaks = breaksList,
         color = colorspace::diverge_hsv(length(breaksList)),
         cluster_cols =F, 
         fontsize = 10,
         scale = 'row',
         annotation_colors = 
           list(Condition_and_Cre_Label = c(`Old 11x cycles Dox OSKM-` = '#929292' , `Old 11x cycles Dox OSKM+` = '#189051')),
         cluster_rows = F,
         annotation_col = anno2)
#dev.off()


#file.name = paste0(save.dir, "Plots/heatmap-old11cyc-samples-myokines-exerkines.svg")
#svg(file = file.name, height = 2.9, width = 7.5)
pheatmap(mat, 
         breaks = breaksList,
         color = colorspace::diverge_hsv(length(breaksList)),
         cluster_cols =F, 
         fontsize = 10,
         scale = 'row',
         annotation_colors = 
           list(Condition_and_Cre_Label = c(`Old 11x cycles Dox OSKM-` = '#929292' , `Old 11x cycles Dox OSKM+` = '#189051')),
         cluster_rows = F,
         annotation_col = anno2)
#dev.off()


## correlate DEGs with exercise, CR, Rapa:
comp.condition = 'Cyc11_Old_pos'
ref.condition = 'Cyc11_Old_neg'
degs.11cyc <- read.csv(paste0(save.dir, 'Files/DEGs-Quad', comp.condition, '-vs-', ref.condition, '.csv'),
                      row.names = 1)

## 4 week trained mice trained vs untrained DEGs Furrer et al. - 707 DEGs
trained.vs.untrained <- read.csv("data/external/Furrer-steady-state-WT-trained-vs-untrained.csv")
colnames(trained.vs.untrained) <- c("Name", "log2FoldChange", "pval")
trained.vs.untrained <- as.data.frame(trained.vs.untrained)
trained.vs.untrained <- trained.vs.untrained[!(is.na(trained.vs.untrained$pval)),]
colnames(trained.vs.untrained) <- c('geneSymbol', 'log2FoldChange', 'padj')

## load rapamycin and CR DEGs
rapamycin.gastro <- read.csv('data/external/RM-vs-Control-30mo-mice.csv', row.names = 1)
calorierestrict.gastro <- read.csv('data/external/CR-vs-Control-30mo-mice.csv', row.names = 1)

lm_eqn <- function(df){
  m <- lm(S1_LFC ~ S2_LFC, df);
  eq <- substitute(~~italic(r)^2~"="~r2, 
                   list(r2 = format(summary(m)$r.squared, digits = 3)))
  as.character(as.expression(eq));
}

### LFC comparison plots
sample.1 <- degs.11cyc
sample.1.name <- 'Old 11x cycles Dox OSKM+'
comparison.datasets <- list('Exercise 4 weeks' = trained.vs.untrained,
                            'Rapamycin gastrocnemius' = rapamycin.gastro,
                            'Calorie restriction gastrocnemius' = calorierestrict.gastro)

for(sample.2.name in names(comparison.datasets)){
  sample.2 <- comparison.datasets[[sample.2.name]]

  sample.1.LFC <- sample.1[,c('log2FoldChange', 'padj', 'geneSymbol')]
  colnames(sample.1.LFC) <- c(paste0('S1', c('_LFC', '_padj')), 'geneSymbol')
  sample.2.LFC <- sample.2[,c('log2FoldChange', 'padj', 'geneSymbol')]
  colnames(sample.2.LFC) <- c(paste0('S2', c('_LFC', '_padj')), 'geneSymbol')

  df.plot <- merge(sample.1.LFC, sample.2.LFC, by = 'geneSymbol')
  df.plot <- df.plot[df.plot[,'S1_padj'] < 0.1 &
                       df.plot[,'S2_padj'] < 0.1,]

  p <- ggplot(df.plot, aes(x = S1_LFC, y = S2_LFC)) + 
    theme_minimal()+
    geom_smooth(method=lm) +
    geom_text(x = -2.5, y = 1.5, label = lm_eqn(df.plot), parse = TRUE,
              size = 7) +
    geom_point(alpha = 0.2) + 
    geom_hline(yintercept = 0) + 
    geom_vline(xintercept = 0) +
    xlab(paste0(sample.1.name, ' LFC')) +
    ylab(paste0(sample.2.name, ' LFC')) +
    theme(axis.text=element_text(size=12),
          axis.title=element_text(size=14,face="bold"))
  print(p)
  #ggsave(paste0(save.dir, 'Plots/Correlation-', sample.1.name, '-', sample.2.name, '.pdf'),
         #p, height = 5, width = 6.5)
  #ggsave(paste0(save.dir, 'Plots/Correlation-', sample.1.name, '-', sample.2.name, '.svg'),
         #p, height = 5, width = 6.5)
}


## GO pathways

## intersecting pvalues with cutoff 0.1

## 4 week trained mice trained vs untrained DEGs Furrer et al. - 707 DEGs
trained.vs.untrained <- read.csv("data/external/Furrer-steady-state-WT-trained-vs-untrained.csv")
colnames(trained.vs.untrained) <- c("Name", "log2FoldChange", "pval")
trained.vs.untrained <- as.data.frame(trained.vs.untrained)
trained.vs.untrained <- trained.vs.untrained[!(is.na(trained.vs.untrained$pval)),]
trained.vs.untrained <- trained.vs.untrained[trained.vs.untrained$pval < 0.1,]
trained.vs.untrained.up <- trained.vs.untrained[trained.vs.untrained$log2FoldChange > 0,]
trained.vs.untrained.dn <- trained.vs.untrained[trained.vs.untrained$log2FoldChange < 0,]

comp.condition = 'Cyc11_Old_pos'
ref.condition = 'Cyc11_Old_neg'
degs.go <- read.csv(paste0(save.dir, 'Files/DEGs-Quad', comp.condition, '-vs-', ref.condition, '.csv'),
                       row.names = 1)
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
selected.pathway.names <- c('energy derivation by oxidation of organic compounds', 'ATP synthesis coupled electron transport',
                            'mitochondrial respiratory chain complex I assembly', 'lipid oxidation',
                            'tricarboxylic acid cycle', 'transition between fast and slow fiber', 'skeletal muscle adaptation',
                            'adaptive thermogenesis', 'response to muscle activity',
                            #
                            'granulocyte migration', 'regulation of leukocyte migration', 'neutrophil chemotaxis',
                            'regulation of translation in response to stress', 'activation of innate immune response',
                            'inflammatory response'
)


go.files <- list.files(paste0(save.dir, 'Files'))
go.file.up <- go.files[grepl('up-intersect-exercise-Cyc11_Old_pos', go.files)]
go.file.down <- go.files[grepl('down-intersect-exercise-Cyc11_Old_pos', go.files)]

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
  theme(text = element_text(size = 12)) +
  theme(plot.title = element_text(size = 12)) +
  scale_fill_manual(values = list(up = '#E76868', down = '#35A6DA')) +
  ggtitle('GO pathways up-regulated genes, OSKM and Exercise') + theme(legend.position = 'None')
#ggsave(paste0(save.dir, 'Plots/GO-up-Cyc11Old-intersect-exercise.pdf'), height = 4, width = 6)
#ggsave(paste0(save.dir, 'Plots/GO-up-Cyc11Old-intersect-exercise.svg'), height = 4, width = 6)


ggplot(go.analysis.combined[go.analysis.combined$Direction == 'down',], 
       aes(x = Term, y = -log10(AdjPvalue), fill = Direction)) +
  geom_bar(stat = 'identity') + coord_flip() + theme_classic() +
  theme(text = element_text(size = 14)) +
  theme(plot.title = element_text(size = 12)) +
  scale_fill_manual(values = list(up = '#E76868', down = '#35A6DA')) +
  ggtitle('GO pathways down-regulated genes, OSKM and Exercise') + theme(legend.position = 'None')
#ggsave(paste0(save.dir, 'Plots/GO-down-Cyc11Old-intersect-exercise.pdf'), height = 3.7, width = 8)


go.11cyc.up <- read.csv(paste0(save.dir, 'Files/GO-up-Cyc11_Old_pos-vs-Cyc11_Old_neg.csv'), row.names = 1)
go.11cyc.down <- read.csv(paste0(save.dir, 'Files/GO-down-Cyc11_Old_pos-vs-Cyc11_Old_neg.csv'), row.names = 1)

go.11cyc.up$Direction <- 'up'
go.11cyc.down$Direction <- 'down'
go.analysis.11cyc <- rbind(go.11cyc.up[1:5,], go.11cyc.down[1:5,])
go.analysis.11cyc$Term <- factor(go.analysis.11cyc$Term,
                                 levels = rev(go.analysis.11cyc$Term))

ggplot(go.analysis.11cyc, 
       aes(x = Term, y = -log10(AdjPvalue), fill = Direction)) +
  geom_bar(stat = 'identity') + coord_flip() + theme_classic() +
  theme(text = element_text(size = 12)) +
  theme(plot.title = element_text(size = 12)) +
  scale_fill_manual(values = list(up = '#E76868', down = '#35A6DA')) +
  ggtitle('Top GO pathways, Quad 11 cycles Cre+ vs Cre- up/down DEGs')

#ggsave(paste0(save.dir, 'Plots/GO-up-and-down-paths-Cyc11Old.pdf'), height = 4, width = 9.5)
#ggsave(paste0(save.dir, 'Plots/GO-up-and-down-pathsCyc11Old.svg'), height = 4, width = 9.5)

