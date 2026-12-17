library(Seurat)
library(harmony)
library(ggplot2)
library(dplyr)

scd.pro.combined <- readRDS("results/snRNA/Rds/scd-alevin-spliced-unspliced-processed.rds")

DimPlot(scd.pro.combined, group.by = 'CellTypes')


scd.myonuclei <- subset(scd.pro.combined, cells = colnames(scd.pro.combined)[scd.pro.combined$CellTypes %in% 
                                                                               c('OSKM+ Myonuclei', 'Myonuclei')])
DimPlot(scd.myonuclei, group.by = 'CellTypes')

nfeatures <- 2000
n.pcs <- 30

scd.myonuclei <- 
  NormalizeData(
    scd.myonuclei,
    assay = 'RNA'
  ) %>% FindVariableFeatures(
    selection.method = 'vst',
    nfeatures = nfeatures,
    verbose = TRUE
  ) %>% ScaleData(
    assay = 'RNA',
    verbose = TRUE
  ) %>% RunPCA(
    assay = 'RNA',
    reduction.name = 'pca_RNA',
    reduction.key = 'pca_RNA_',
    verbose = TRUE,
    npcs = n.pcs
  ) 


scd.myonuclei <- 
  scd.myonuclei %>% RunHarmony(
    group.by.vars='orig.ident',
    reduction.use='pca_RNA',
    assay='RNA', 
    plot_convergence = TRUE,
    verbose=TRUE
  ) 
scd.myonuclei <- 
  scd.myonuclei %>% RunUMAP(
    reduction = 'harmony',
    dims = 1:n.pcs,
    reduction.name='umap_harmony'
  )  %>% FindNeighbors(
    reduction = 'harmony',
    dims = 1:n.pcs,
    force.recalc = TRUE,
    verbose = F
  ) 


## check QC
FeaturePlot(scd.myonuclei, features = 'percent.mt', order = T)
FeaturePlot(scd.myonuclei, features = 'nFeature_RNA', order = T)

tx2gene <- read.table('metadata/salmon_tx2gene.tsv.gz', sep = '\t')
colnames(tx2gene) <- c("TXNAME", "GENEID", "GENENAME")
tx2gene <- tx2gene[,c("GENEID", "GENENAME")]
tx2gene <- tx2gene[!duplicated(tx2gene),]
rownames(tx2gene) <- tx2gene$GENEID

## check marker genes
genename = 'Col22a1'
gene.ensembl <- tx2gene$GENEID[tx2gene$GENENAME == genename]
FeaturePlot(scd.myonuclei, features=c(gene.ensembl),
            order=TRUE, raster = F,
            cols = c( "#D3D3D350", "#A2142F")
) + ggtitle(genename)


## subcluster
scd.myonuclei <- FindClusters(scd.myonuclei, resolution = 0.3)
DimPlot(scd.myonuclei, label = T)

## check cluster quality
VlnPlot(scd.myonuclei, features = 'percent.mt', pt.size = 0)
VlnPlot(scd.myonuclei, features = 'nFeature_RNA', pt.size = 0)

## remove the MTJ cluster
## trim potentially low quality nuclei
scd.myonuclei.sub <- subset(scd.myonuclei, cells = colnames(scd.myonuclei)[!(scd.myonuclei$RNA_snn_res.0.3 == 6) &
                                                                             scd.myonuclei$percent.mt < 7.0])


nfeatures <- 1500
n.pcs <- 30

scd.myonuclei.sub <- 
  NormalizeData(
    scd.myonuclei.sub,
    assay = 'RNA'
  ) %>% FindVariableFeatures(
    selection.method = 'vst',
    nfeatures = nfeatures,
    verbose = TRUE
  ) %>% ScaleData(
    assay = 'RNA',
    verbose = TRUE
  )
  
scd.myonuclei.sub <- RunPCA(scd.myonuclei.sub,
    assay = 'RNA',
    reduction.name = 'pca_RNA',
    reduction.key = 'pca_RNA_',
    verbose = TRUE,
    npcs = n.pcs
  ) 


scd.myonuclei.sub <- 
  scd.myonuclei.sub %>% RunHarmony(
    group.by.vars='orig.ident',
    reduction.use='pca_RNA',
    assay='RNA', 
    plot_convergence = TRUE,
    verbose=TRUE
  ) 
scd.myonuclei.sub <- 
  scd.myonuclei.sub %>% RunUMAP(
    reduction = 'harmony',
    dims = 1:n.pcs,
    reduction.name='umap_harmony'
  )  %>% FindNeighbors(
    reduction = 'harmony',
    dims = 1:n.pcs,
    force.recalc = TRUE,
    verbose = F
  ) 


umap.colors.2 <- c('#65D3CE',
                   '#A6E8A4',
                   '#F2CA50', 
                   '#F29230', 
                   '#C22D47',
                   '#F59EC3',
                   '#8529D0',
                   '#BA94EB',
                   '#9BD1F2',
                   '#6093F2',
                   '#3B58B7',
                   '#117235', '#423330')

DimPlot(scd.myonuclei.sub, group.by = 'condition_and_cre', reduction = 'umap_harmony',
        cols = umap.colors.2)
DimPlot(scd.myonuclei.sub, group.by = 'tetoCre', reduction = 'umap_harmony')

## subcluster
scd.myonuclei.sub <- FindClusters(scd.myonuclei.sub, resolution = 0.2)
DimPlot(scd.myonuclei.sub, label = T)


genename = 'Myh7'
gene.ensembl <- tx2gene$GENEID[tx2gene$GENENAME == genename]
FeaturePlot(scd.myonuclei.sub, features=c(gene.ensembl),
            order=TRUE, raster = T,
            cols = c( "#D3D3D350", "#A2142F")
) + ggtitle(genename)


FiberTypes <- rep('Type IIb', ncol(scd.myonuclei.sub))
FiberTypes[scd.myonuclei.sub$RNA_snn_res.0.2 == 1] <- 'Type IIx'
FiberTypes[scd.myonuclei.sub$RNA_snn_res.0.2 == 2] <- 'Type IIa'
FiberTypes[scd.myonuclei.sub$RNA_snn_res.0.2 == 3] <- 'OSKM+'
FiberTypes[scd.myonuclei.sub$RNA_snn_res.0.2 == 4] <- 'Transition'
FiberTypes[scd.myonuclei.sub$RNA_snn_res.0.2 == 5] <- 'Igfn+'
FiberTypes[scd.myonuclei.sub$RNA_snn_res.0.2 == 6] <- 'Other'
FiberTypes[scd.myonuclei.sub$RNA_snn_res.0.2 == 7] <- 'Other'
FiberTypes[scd.myonuclei.sub$RNA_snn_res.0.2 == 8] <- 'Type I'

scd.myonuclei.sub$FiberTypes <- FiberTypes
DimPlot(scd.myonuclei.sub, label = F, group.by = 'FiberTypes',
        cols = c('#65D3CE',
                 '#A6E8A4',
                 '#F2CA50', 
                 '#F29230', 
                 '#C22D47',
                 '#F59EC3',
                 '#BA94EB',
                 '#9BD1F2',
                 '#6093F2',
                 '#3B58B7',
                 '#117235', '#423330')) +
  theme(text = element_text(size = 16))


saveRDS(scd.myonuclei.sub, "results/snRNA/Rds/scd-myonuclei-alevin-spliced-unspliced-processed.rds")
