library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)

dir.create('results/snRNA/Figures', recursive = TRUE, showWarnings = FALSE)


### Fiber types
scd.myonuclei.sub <- readRDS("results/snRNA/Rds/scd-myonuclei-alevin-spliced-unspliced-processed.rds")

## remove the "Other" cluster
scd.myonuclei.sub <- subset(scd.myonuclei.sub, cells = colnames(scd.myonuclei.sub)[scd.myonuclei.sub$FiberTypes != 'Other'])

table(scd.myonuclei.sub$condition_and_cre)


tx2gene <- read.table('metadata/salmon_tx2gene.tsv.gz', sep = '\t')
colnames(tx2gene) <- c("TXNAME", "GENEID", "GENENAME")
tx2gene <- tx2gene[,c("GENEID", "GENENAME")]
tx2gene <- tx2gene[!duplicated(tx2gene),]
rownames(tx2gene) <- tx2gene$GENEID
tx2gene.2 <- tx2gene
rownames(tx2gene.2) <- make.unique(tx2gene.2$GENENAME)


cond.col.list.renamed <- list(`Young 2d Dox OSKM-` = '#E9E9E9', `Young 2d Dox OSKM+` = '#d4558b',
                      `Young 2x cycles Dox OSKM-` = '#c0c0c0', `Young 2x cycles Dox OSKM+` = '#ff9301')

fiber.colors = list(`Type IIx` = '#ef6f6c', `Type IIb` = '#f8cecd', `Type IIa` = '#bb2b26', 
                    `Type I` = '#2c0f0f', Transition = '#e69847', `OSKM+`= '#b7dba9', `Igfn+`= '#83cfcc')


df <- data.frame(cluster = scd.myonuclei.sub$FiberTypes,
                 condition = scd.myonuclei.sub$condition_and_cre)
df2 <- df %>% 
  group_by(condition, cluster) %>% 
  summarise(count = n()) %>% 
  mutate(percentage = count / sum(count) * 100)

df2$condition <- gsub('_', ' ', df2$condition)
df2$condition[df2$condition == '2d Dox Cre-'] <- 'Young 2d Dox OSKM-'
df2$condition[df2$condition == '2d Dox Cre+'] <- 'Young 2d Dox OSKM+'
df2$condition[df2$condition == 'Cyclic x2 Cre-'] <- 'Young 2x cycles Dox OSKM-'
df2$condition[df2$condition == 'Cyclic x2 Cre+'] <- 'Young 2x cycles Dox OSKM+'
df2$condition <- factor(df2$condition, levels = c('Young 2d Dox OSKM-', 'Young 2d Dox OSKM+',
                                                  'Young 2x cycles Dox OSKM-', 'Young 2x cycles Dox OSKM+'))

ggplot(df2, aes(x = condition, y = percentage, fill = cluster)) + 
  geom_bar(stat = 'identity', position = 'stack') + 
  labs(x = 'Condition', y = 'Percentage', fill = 'Cluster') + 
  theme_minimal() + 
  theme(text = element_text(size = 12))+
  scale_fill_manual(values=fiber.colors) + xlab('')+
  theme(axis.text.x = element_text(angle = 40, vjust = 1.1, hjust=1.0)) +
  theme(text = element_text(color = "black"),
        axis.title.y = element_text(size = 14)) 
#ggsave('results/snRNA/Figures/Barplot-percentage-fiber-types-Fig1.pdf',
       #height = 4, width = 5.3)
#ggsave('results/snRNA/Figures/Barplot-percentage-fiber-types-Fig1.svg',
       #height = 4, width = 5.3)


DimPlot(scd.myonuclei.sub, group.by = 'FiberTypes', cols = fiber.colors,
        cells = colnames(scd.myonuclei.sub)[scd.myonuclei.sub$condition_and_cre == '2d Dox_Cre+']) + ggtitle('Fiber Types UMAP')
#ggsave('results/snRNA/Figures/UMAP-fiber-types-2dDox-CrePos-Fig1.pdf',
       #height = 5, width = 7)
#ggsave('results/snRNA/Figures/UMAP-fiber-types-2dDox-CrePos-Fig1.svg',
       #height = 5, width = 7)


DimPlot(scd.myonuclei.sub, group.by = 'FiberTypes', cols = fiber.colors) + ggtitle('Fiber Types UMAP')
#ggsave('results/snRNA/Figures/UMAP-fiber-types-Fig1.pdf',
       #height = 5, width = 7)
#ggsave('results/snRNA/Figures/UMAP-fiber-types-Fig1.svg',
       #height = 5, width = 7)


DimPlot(scd.myonuclei.sub, group.by = 'FiberTypes', cols = fiber.colors,
        cells = colnames(scd.myonuclei.sub)[scd.myonuclei.sub$condition_and_cre %in% c('2d Dox_Cre+', '2d Dox_Cre-')]) + 
  ggtitle('Young 2d Dox OSKM-/+ UMAP')
#ggsave('results/snRNA/Figures/UMAP-fiber-types-2dDox-Fig1.pdf',
       #height = 5, width = 7)
#ggsave('results/snRNA/Figures/UMAP-fiber-types-2dDox-Fig1.svg',
       #height = 5, width = 7)


DimPlot(scd.myonuclei.sub, group.by = 'FiberTypes', cols = fiber.colors,
        cells = colnames(scd.myonuclei.sub)[scd.myonuclei.sub$condition_and_cre == '2d Dox_Cre-']) + 
  ggtitle('Young 2d Dox OSKM- UMAP')
#ggsave('results/snRNA/Figures/UMAP-fiber-types-2dDox-CreNeg-Fig1.pdf',
       #height = 5, width = 7)
#ggsave('results/snRNA/Figures/UMAP-fiber-types-2dDox-CreNeg-Fig1.svg',
       #height = 5, width = 7)


## prox1 umap
FeaturePlot(scd.myonuclei.sub, features = tx2gene$GENEID[tx2gene$GENENAME == 'Prox1'], cols = c('lightgrey', '#DB3333'), order = T,
            pt.size = 0.5, alpha = 0.7) + 
  ggtitle('Prox1 expression UMAP')
#ggsave('results/snRNA/Figures/UMAP-Prox1-expression.pdf',
       #height = 5, width = 7)
#ggsave('results/snRNA/Figures/UMAP-Prox1-expression.svg',
       #height = 5, width = 7)


## Dotplot cluster markers
gene.names <- c('Myh1', 'Myh4', 'Myh2', 'Myh7', 'Peg3', 'Cp', 'Igfn1')
tx2gene.sub <- tx2gene.2[gene.names, ]
DotPlot(scd.myonuclei.sub, features = tx2gene.sub$GENEID,  group.by = 'FiberTypes',
        cols = c('lightgrey', '#DB3333')) + 
  scale_x_discrete(labels = tx2gene.sub$GENENAME)+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + ggtitle('Fiber Type Markers')
#ggsave('results/snRNA/Figures/dotplot-markers-fibertypes-SuppFig.pdf',
       #height = 5, width = 7)
#ggsave('results/snRNA/Figures/dotplot-markers-fibertypes-SuppFig.svg',
       #height = 5, width = 7)


gene.names <- c('Pou5f1', 'Sox2', 'Klf4', 'Myc')
tx2gene.sub <- tx2gene.2[gene.names, ]
DotPlot(scd.myonuclei.sub, features = tx2gene.sub$GENEID,  group.by = 'FiberTypes',
        cols = c('lightgrey', '#DB3333')) + 
  scale_x_discrete(labels = tx2gene.sub$GENENAME)+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + ggtitle('OSKM Expression')
#ggsave('results/snRNA/Figures/dotplot-OSKM-fibertypes-SuppFig.pdf',
       #height = 5, width = 5.7)
#ggsave('results/snRNA/Figures/dotplot-OSKM-fibertypes-SuppFig.svg',
       #height = 5, width = 5.7)


scd.myonuclei.sub.typeii <- subset(scd.myonuclei.sub, cells = colnames(scd.myonuclei.sub)[grepl('Type II', scd.myonuclei.sub$FiberTypes) &
                                                                                            scd.myonuclei.sub$condition_and_cre %in%
                                                                                            c('2d Dox_Cre-', '2d Dox_Cre+')])
scd.myonuclei.sub.typeii$FiberType_Condition <- paste0(scd.myonuclei.sub.typeii$FiberTypes, ' ',
                                                       scd.myonuclei.sub.typeii$condition_and_cre)
gene.names <- c('Myh2', 'Myh1', 'Myh4')
tx2gene.sub <- tx2gene.2[gene.names, ]

## violin plots stacked
scd.myonuclei.sub.typeii$FiberType_Condition <- factor(scd.myonuclei.sub.typeii$FiberType_Condition,
                                                       levels = c('Type IIa 2d Dox_Cre-', 'Type IIa 2d Dox_Cre+',
                                                                  'Type IIx 2d Dox_Cre-', 'Type IIx 2d Dox_Cre+',
                                                                  'Type IIb 2d Dox_Cre-', 'Type IIb 2d Dox_Cre+'))
p1 <- VlnPlot(scd.myonuclei.sub.typeii, features = tx2gene.sub$GENEID[1], group.by = 'FiberType_Condition',
        cols = list(`Type IIa 2d Dox_Cre-` = '#bb2b26', `Type IIa 2d Dox_Cre+` = '#bb2b26',
                    `Type IIb 2d Dox_Cre-` = '#f8cecd', `Type IIb 2d Dox_Cre+` = '#f8cecd',
                    `Type IIx 2d Dox_Cre-` = '#ef6f6c', `Type IIx 2d Dox_Cre+` = '#ef6f6c'),
        pt.size = 0) + theme(legend.position = 'None') + xlab('') + ylab(tx2gene.sub$GENENAME[1]) +
  ggtitle('') +
  theme(axis.title.y = element_text(
      size = 14, angle = 0,  vjust = 0.5,margin = margin(r = 10) ),
      axis.title.x = element_blank(),  # Removes "ident" or "Cluster" title
      axis.text.x = element_blank(),   # Removes the labels
      axis.ticks.x = element_blank())   # Removes the small tick marks
p2 <- VlnPlot(scd.myonuclei.sub.typeii, features = tx2gene.sub$GENEID[2], group.by = 'FiberType_Condition',
              cols = list(`Type IIa 2d Dox_Cre-` = '#bb2b26', `Type IIa 2d Dox_Cre+` = '#bb2b26',
                          `Type IIb 2d Dox_Cre-` = '#f8cecd', `Type IIb 2d Dox_Cre+` = '#f8cecd',
                          `Type IIx 2d Dox_Cre-` = '#ef6f6c', `Type IIx 2d Dox_Cre+` = '#ef6f6c'),
              pt.size = 0) + theme(legend.position = 'None') + xlab('') + ylab(tx2gene.sub$GENENAME[2]) +
  ggtitle('') +
  theme(axis.title.y = element_text(
    size = 14, angle = 0,  vjust = 0.5,margin = margin(r = 10) ),
    axis.title.x = element_blank(),  # Removes "ident" or "Cluster" title
    axis.text.x = element_blank(),   # Removes the labels
    axis.ticks.x = element_blank())   # Removes the small tick marks
p3 <- VlnPlot(scd.myonuclei.sub.typeii, features = tx2gene.sub$GENEID[3], group.by = 'FiberType_Condition',
              cols = list(`Type IIa 2d Dox_Cre-` = '#bb2b26', `Type IIa 2d Dox_Cre+` = '#bb2b26',
                          `Type IIb 2d Dox_Cre-` = '#f8cecd', `Type IIb 2d Dox_Cre+` = '#f8cecd',
                          `Type IIx 2d Dox_Cre-` = '#ef6f6c', `Type IIx 2d Dox_Cre+` = '#ef6f6c'),
              pt.size = 0) + theme(legend.position = 'None') + xlab('') + ylab(tx2gene.sub$GENENAME[3]) +
  ggtitle('') +
  theme(axis.title.y = element_text(
    size = 14, angle = 0,  vjust = 0.5,margin = margin(r = 10) ))

p.out <- p1 / p2 / p3
#ggsave(filename = "results/snRNA/Figures/stacked-vln-plot-Myhs-2dDox-Fig1.svg", 
  #plot = p.out, height = 7, width = 5)
#ggsave(filename = "results/snRNA/Figures/stacked-vln-plot-Myhs-2dDox-Fig1.pdf", 
       #plot = p.out, height = 7, width = 5)


### Cell Types

scd.all <- readRDS("results/snRNA/Rds/scd-alevin-spliced-unspliced-processed.rds")

table(scd.all$condition_and_cre)

## remove Other
scd.all <- subset(scd.all, cells = colnames(scd.all)[scd.all$CellTypes != 'Other'])

celltype.colors = list(ECs='#4CCB5F', FAPs= '#EDCB4C', Immune= '#f88f6f', `Lymph ECs` = '#a13a57', 
                       MuSCs = '#c462b8', Myonuclei = '#dc6e89', NMJ = '#7a64bb', 
                       `OSKM+ Myonuclei`='#EBD4F9',
                       Schwann = '#92E7F2', SMCs = '#0a60a9')

DimPlot(scd.all, group.by = 'CellTypes', cols= celltype.colors) + ggtitle('Cell Types')
#ggsave('results/snRNA/Figures/UMAP-cell-types-SuppFig.pdf',
       #height = 5, width = 7)
#ggsave('results/snRNA/Figures/UMAP-cell-types-SuppFig.svg',
       #height = 5, width = 7)


condition_and_cre <- gsub('_', ' ', scd.all$condition_and_cre)
condition_and_cre[condition_and_cre == '2d Dox Cre-'] <- 'Young 2d Dox OSKM-'
condition_and_cre[condition_and_cre == '2d Dox Cre+'] <- 'Young 2d Dox OSKM+'
condition_and_cre[condition_and_cre == 'Cyclic x2 Cre-'] <- 'Young 2x cycles Dox OSKM-'
condition_and_cre[condition_and_cre == 'Cyclic x2 Cre+'] <- 'Young 2x cycles Dox OSKM+'
scd.all$condition_and_cre2 <- factor(condition_and_cre, 
                                    levels = c('Young 2d Dox OSKM-',
                                               'Young 2x cycles Dox OSKM-', 
                                               'Young 2d Dox OSKM+',
                                               'Young 2x cycles Dox OSKM+'))

DimPlot(scd.all, group.by = 'condition_and_cre2', cols= cond.col.list.renamed, order = T,
        alpha = 0.5) + ggtitle('Condition')
#ggsave('results/snRNA/Figures/UMAP-condition-and-cre-SuppFig.pdf',
       #height = 5, width = 7.8)
#ggsave('results/snRNA/Figures/UMAP-condition-and-cre-SuppFig.svg',
       #height = 5, width = 7.8)


## cell type markers
gene.names <- c('Pecam1', 'Pdgfra', 'Ptprc', 'Lyve1', 'Pax7', 'Mylk4', 'Chrne', 'Pou5f1', 'Mpz', 'Ano1')
tx2gene.sub <- tx2gene.2[gene.names, ]
DotPlot(scd.all, features = tx2gene.sub$GENEID,  group.by = 'CellTypes',
        cols = c('lightgrey', '#DB3333')) + 
  scale_x_discrete(labels = tx2gene.sub$GENENAME)+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + ggtitle('Cell Type Markers')
#ggsave('results/snRNA/Figures/dotplot-markers-celltypes-SuppFig.pdf',
       #height = 5.5, width = 8)
#ggsave('results/snRNA/Figures/dotplot-markers-celltypes-SuppFig.svg',
       #height = 5.5, width = 8)
