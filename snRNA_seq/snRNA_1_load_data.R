library(Seurat)
library(SoupX)
library(dplyr)
library(Matrix)

source('snRNA_seq/snRNA_doubletfinder_function.R')

## load data: one folder per GEO sample (alevin mtx_conversions output)
sn.data.path <- '/path/to/data/'
dir.create('results/snRNA/Rds/TEMP', recursive = TRUE, showWarnings = FALSE)

sample.names <- list.files(sn.data.path)[grepl('Muscle_nuclei', list.files(sn.data.path))]


## gene ID -> gene symbol lookup
tx2gene <- read.table('metadata/salmon_tx2gene.tsv.gz', sep = '\t',
                      col.names = c("TXNAME", "GENEID", "GENENAME"))
id.to.symbol <- setNames(tx2gene$GENENAME, tx2gene$GENEID)
mt.features <- unique(tx2gene$GENEID[grepl('^mt-', tx2gene$GENENAME)])

## print the n genes with the highest soup profile;
## unspliced (-U) and ambiguous (-A) features map to gene ID
PrintTopSoup <- function(sc, n = 10){
  soup <- sc$soupProfile[order(sc$soupProfile$est, decreasing = TRUE)[1:n], ]
  soup$gene <- id.to.symbol[sub('-[UA]$', '', rownames(soup))]
  print(soup)
}


## combine spliced + ambiguous counts with unspliced (-U) counts
CombineSAU <- function(counts){
  spliced <- counts[!(grepl('-A', rownames(counts)) | grepl('-U', rownames(counts))),]
  ambiguous <- counts[grepl('-A', rownames(counts)),]
  rownames(ambiguous) <- gsub('-A', '', rownames(ambiguous))
  unspliced <- counts[grepl('-U', rownames(counts)),]
  rbind(ambiguous + spliced, unspliced)
}


Load.Data.Alevin <- function(sampName){
  
  ## all droplets, including empty ones
  scd.raw <- readRDS(paste0(sn.data.path, 
                            sampName,"/", sampName,"_raw_matrix.rds"))
  ## filtered droplets
  scd.filt <- readRDS(paste0(sn.data.path, 
                             sampName,"/", sampName, "_custom_emptydrops_filter_matrix.rds"))
  
  print(table(rownames(scd.raw) == rownames(scd.filt)))
  
  ## all counts: spliced (gene ID), unspliced (-U) and ambiguous (-A) features
  raw.counts.all <- scd.raw@assays$RNA@counts
  filt.counts.all <- scd.filt@assays$RNA@counts
  filt.counts.spliced <- filt.counts.all[!(grepl('-A', rownames(filt.counts.all)) | 
                                             grepl('-U', rownames(filt.counts.all))),]
  
  
  # Run SoupX ---- 
  sc.all <- SoupChannel(raw.counts.all, filt.counts.all, calcSoupProfile = TRUE)
  
  ## create a new Seurat object with just the spliced counts to do clustering
  scd.filt.spliced <- CreateSeuratObject(counts = filt.counts.spliced, assay = 'RNA')
  
  ## compute rough clustering
  scd.filt.spliced <- NormalizeData(scd.filt.spliced) %>% 
    FindVariableFeatures(selection.method = 'vst',nfeatures = 1000) %>% 
    ScaleData(assay = 'RNA') %>% 
    RunPCA(assay = 'RNA', npcs = 20) %>%
    RunUMAP(dims = 1:20) %>%
    FindNeighbors(dims = 1:20) %>%
    FindClusters(resolution = 0.3)
  
  print(DimPlot(scd.filt.spliced))
  
  ## add clustering information 
  sc.all <- setClusters(sc.all, Idents(scd.filt.spliced))
  # Estimate rho
  sc.all <- autoEstCont(sc.all)
  ## check which genes have highest soup profile
  PrintTopSoup(sc.all)
  # Clean the data
  adj.counts.all <- adjustCounts(sc.all, roundToInt = TRUE)
  
  rm(sc.all, scd.filt.spliced, raw.counts.all)
  
  
  ## rough QC and doublet removal on the (uncorrected) spliced counts
  scd.spliced <- CreateSeuratObject(counts = filt.counts.spliced, assay = "RNA", project = sampName)
  scd.spliced[["percent.mt"]] <- PercentageFeatureSet(scd.spliced, features = mt.features)
  
  scd.spliced <- subset(scd.spliced, cells = colnames(scd.spliced)[scd.spliced$nFeature_RNA > 150 &
                                                                     scd.spliced$percent.mt < 10.0])
  
  ## run DoubletFinder and remove doublets
  scd.spliced <- runDoubletFinder(scd.spliced)
  cells.keep <- colnames(scd.spliced)
  rm(scd.spliced, filt.counts.spliced)
  
  scd.final <- CreateSeuratObject(counts = CombineSAU(filt.counts.all[, cells.keep]),
                                  assay = "RNA", project = sampName)
  scd.final[['adjRNA']] <- CreateAssay5Object(counts = CombineSAU(adj.counts.all[, cells.keep]))
  
  rm(filt.counts.all, adj.counts.all)
  gc()
  
  return(scd.final)
}


for(i in seq_along(sample.names)){
  scd.pro.temp <- Load.Data.Alevin(sample.names[i])
  saveRDS(scd.pro.temp, paste0("results/snRNA/Rds/TEMP/scd-alevin-temp-pro-", i, ".rds"))
  rm(scd.pro.temp)
}

scd.pro.list <- lapply(seq_along(sample.names), function(i)
  readRDS(paste0("results/snRNA/Rds/TEMP/scd-alevin-temp-pro-", i, ".rds")))



## merge seurat objects 
scd.pro.combined <- merge(scd.pro.list[[1]], y = scd.pro.list[-1],
                          add.cell.ids = sample.names)

scd.pro.combined <- JoinLayers(scd.pro.combined)
scd.pro.combined[['adjRNA']] <- JoinLayers(scd.pro.combined[['adjRNA']])

saveRDS(scd.pro.combined, "results/snRNA/Rds/TEMP/scd-alevin-post-soupx-doublet-QC.rds")


## clean up space
rm(scd.pro.list)
gc()
