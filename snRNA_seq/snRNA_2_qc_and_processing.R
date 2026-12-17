library(Seurat)
library(ggplot2)
library(dplyr)
library(harmony)

scd.pro.combined <- readRDS("results/snRNA/Rds/TEMP/scd-alevin-post-soupx-doublet-QC.rds")

tx2gene <- read.table('metadata/salmon_tx2gene.tsv.gz', sep = '\t')
colnames(tx2gene) <- c("TXNAME", "GENEID", "GENENAME")
tx2gene <- tx2gene[,c("GENEID", "GENENAME")]
tx2gene <- tx2gene[!duplicated(tx2gene),]
rownames(tx2gene) <- tx2gene$GENEID

mt.features <- tx2gene$GENEID[grepl('^mt-', tx2gene$GENENAME)]
scd.pro.combined[["percent.mt"]] <- PercentageFeatureSet(scd.pro.combined, features = mt.features)


VlnPlot(scd.pro.combined, features = c("nFeature_RNA"), alpha = 0.3, pt.size = 0, y.max = 1000) +
  theme(legend.position = 'None') 
VlnPlot(scd.pro.combined, features = c( "nCount_RNA"), alpha = 0.3, pt.size = 0, y.max = 5000) +
  theme(legend.position = 'None') 
VlnPlot(scd.pro.combined, features = c( "percent.mt"), alpha = 0.3, pt.size = 0) +
  theme(legend.position = 'None') 


scd.pro.combined.sub <- subset(scd.pro.combined, cells = colnames(scd.pro.combined)[scd.pro.combined$percent.mt < 8.0 &
                                                                                      scd.pro.combined$nFeature_RNA > 250 &
                                                                                      scd.pro.combined$nCount_RNA < 3000])

scd.pro.combined.sub <- 
  NormalizeData(
    scd.pro.combined.sub,
    assay = 'RNA'
  ) %>% FindVariableFeatures(
    selection.method = 'vst',
    nfeatures = 1500,
    verbose = TRUE
  ) %>% ScaleData(
    assay = 'RNA',
    verbose = TRUE
  ) %>% RunPCA(
    assay = 'RNA',
    reduction.name = 'pca_RNA',
    reduction.key = 'pca_RNA_',
    verbose = TRUE,
    npcs = 30
  ) 


scd.pro.combined.sub <- 
  scd.pro.combined.sub %>% RunHarmony(
    group.by.vars='orig.ident',
    reduction.use='pca_RNA',
    assay='RNA', 
    plot_convergence = TRUE,
    verbose=TRUE
  ) 
scd.pro.combined.sub <- 
  scd.pro.combined.sub %>% RunUMAP(
    reduction = 'harmony',
    dims = 1:30,
    reduction.name='umap_harmony'
  )  %>% FindNeighbors(
    reduction = 'harmony',
    dims = 1:30,
    force.recalc = TRUE,
    verbose = F
  ) 

DimPlot(scd.pro.combined.sub, reduction = 'umap_harmony', group.by = 'orig.ident')

## check QC
FeaturePlot(scd.pro.combined.sub, features=c("nFeature_RNA"),
            pt.size = 0.4, ncol = 1, combine=T,
            order=TRUE, max.cutoff = "q99",raster = F,
            cols = c( "#D3D3D350", "#A2142F") 
)


## add meta data
md.table <- read.csv('metadata/snRNA-metadata.csv')
scd.pro.combined.sub$sample <- scd.pro.combined.sub$orig.ident

## check that they're all in the metadata table 
table(scd.pro.combined.sub$sample %in% md.table$sample)

og.meta <- scd.pro.combined.sub@meta.data
og.meta$barcode <- rownames(scd.pro.combined.sub@meta.data)
combined.md <- merge(og.meta, md.table, by = 'sample', all.x = TRUE)
rownames(combined.md) <- combined.md$barcode
combined.md <- combined.md[colnames(scd.pro.combined.sub),]

## check the order is the same
table(scd.pro.combined.sub$sample == combined.md$sample)
table(colnames(scd.pro.combined.sub) == combined.md$barcode)

## replace metadata with this new combined df
scd.pro.combined.sub@meta.data <- combined.md

## check the merge was correct
table(paste0(scd.pro.combined.sub$orig.ident, "_", scd.pro.combined.sub$name2))

scd.pro.combined.sub$condition_and_cre <- paste0(scd.pro.combined.sub$Treatment,
                                             '_Cre', 
                                             scd.pro.combined.sub$tetoCre)
table(scd.pro.combined.sub$condition_and_cre)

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

DimPlot(scd.pro.combined.sub, group.by = 'condition_and_cre', reduction = 'umap_harmony',
        cols = umap.colors.2)
DimPlot(scd.pro.combined.sub, group.by = 'tetoCre', reduction = 'umap_harmony')

genename = 'Sox2'
gene.ensembl <- tx2gene$GENEID[tx2gene$GENENAME == genename]

FeaturePlot(scd.pro.combined.sub, features=c(gene.ensembl),
            pt.size = 0.2, ncol = 1, combine=T, alpha = 0.5,
            order=TRUE, max.cutoff = "q99",raster = F,
            cols = c( "#D3D3D350", "#A2142F")
) + ggtitle(genename)

## annotate cell types
scd.pro.combined.sub <- FindClusters(scd.pro.combined.sub, resolution = 0.08)
DimPlot(scd.pro.combined.sub, label = T)

CellTypes <- rep('Myonuclei', ncol(scd.pro.combined.sub))
CellTypes[scd.pro.combined.sub$RNA_snn_res.0.08 == 1] <- 'OSKM+ Myonuclei'
CellTypes[scd.pro.combined.sub$RNA_snn_res.0.08 == 2] <- 'FAPs'
CellTypes[scd.pro.combined.sub$RNA_snn_res.0.08 == 3] <- 'ECs'
CellTypes[scd.pro.combined.sub$RNA_snn_res.0.08 == 4] <- 'Myonuclei'
CellTypes[scd.pro.combined.sub$RNA_snn_res.0.08 == 5] <- 'MuSCs'
CellTypes[scd.pro.combined.sub$RNA_snn_res.0.08 == 6] <- 'SMCs'
CellTypes[scd.pro.combined.sub$RNA_snn_res.0.08 == 7] <- 'Immune'
CellTypes[scd.pro.combined.sub$RNA_snn_res.0.08 == 8] <- 'NMJ'
CellTypes[scd.pro.combined.sub$RNA_snn_res.0.08 == 9] <- 'Lymph ECs'
CellTypes[scd.pro.combined.sub$RNA_snn_res.0.08 == 10] <- 'Schwann'
CellTypes[scd.pro.combined.sub$RNA_snn_res.0.08 == 11] <- 'Other'

scd.pro.combined.sub$CellTypes <- CellTypes
DimPlot(scd.pro.combined.sub, group.by = 'CellTypes', label = T,
        cols = c(
                  '#9DBE56', 
                  '#F2CA50', '#F29230', 
                  '#C22D47', 
                  '#F59EC3',
                  '#FF7777',  
                  '#8529D0',
                  '#BA94EB','#9BD1F2',
                  '#6093F2','#3B58B7',
                  '#04D9D5','#117235', 
                  '#BAB6A2', 
                  '#423330'))

saveRDS(scd.pro.combined.sub, "results/snRNA/Rds/scd-alevin-spliced-unspliced-processed.rds")
