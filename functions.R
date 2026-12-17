## Helper functions used by the analysis scripts in this repository.
## Source this file from the repository root: source("functions.R")

library(AnnotationDbi)
library(org.Mm.eg.db)
library(GOstats)


RunGO <- function(gene.list){
  
  universal.gene.ids <- Lkeys(org.Mm.egGO)
  
  entrez.ids = mapIds(org.Mm.eg.db, gene.list, "ENTREZID", "SYMBOL")
  
  geneset = unique(entrez.ids)
  
  params <- new("GOHyperGParams", annotation = "org.Mm.eg.db",
                geneIds = geneset, 
                universeGeneIds = universal.gene.ids,
                ontology = "BP", pvalueCutoff = 0.05,
                conditional = TRUE, testDirection = "over")
  
  
  hyper.g.result <- hyperGTest(params)
  hyper.g.summary <- summary(hyper.g.result)
  
  go.adj.pvals <- p.adjust(hyper.g.summary$Pvalue, method = "BH")
  
  hyper.g.summary <- as.data.frame(append(hyper.g.summary, list(AdjPvalue = go.adj.pvals), after = 2))
  hyper.g.summary$logPadj <- -log2(hyper.g.summary$AdjPvalue)
  return(hyper.g.summary)
}


PlotVolcano <- function(degs, l2fc.thresh = 0.5, padj.thresh = 0.05,
                        genes.label.up = NULL, genes.label.down = NULL){
  ggplot(degs, aes(x = log2FoldChange, y = -log10(padj), color= significant)) +
    geom_point(alpha = 0.5) + 
    theme_minimal()+ theme(text = element_text(size = 18)) +
    scale_color_manual(values = c("up" = "red", "down" = "#2465F2", "ns" = "black") )+
    geom_hline(yintercept = -log10(padj.thresh),
               linetype = "dashed") + 
    geom_vline(xintercept = c(-1*l2fc.thresh, l2fc.thresh),
               linetype = "dashed") + 
    ggrepel::geom_label_repel(
      data = degs[degs$geneSymbol %in% genes.label.up,],
      aes(label = geneSymbol),
      nudge_x = 0.5,
      nudge_y = 0.5, size = 5,
      box.padding=.1, point.padding=0.5, segment.color="gray70", show.legend=FALSE, max.overlaps = Inf
    ) +
    ggrepel::geom_label_repel(
      data = degs[degs$geneSymbol %in% genes.label.down,],
      aes(label = geneSymbol),
      nudge_x = -0.5,
      nudge_y = 0.5, size = 5,
      box.padding=.1, point.padding=0.5, segment.color="gray70", show.legend=FALSE, max.overlaps = Inf
    )
}



ComputeDEGs <- function(dds, vsd, metadata, contrast, comp.condition, 
                        ref.condition, tx2gene){
  res.dds <- results(dds, contrast = c(contrast,comp.condition, ref.condition))
  res.dds.filt <- res.dds[!(is.na(res.dds$padj)), ]
  
  ## Normalized counts matrix
  ddsexpr <- counts(dds, normalized=TRUE) 
  
  ## Get ids for untreated (control) and treatment groups
  ut.ids <- which(metadata[,c(contrast)] == comp.condition)
  tr.ids <- which(metadata[,c(contrast)] == ref.condition)
  
  ## Find means for treatment
  mean.ut = rep(NA,dim(ddsexpr)[1])
  mean.tr = rep(NA,dim(ddsexpr)[1])
  for(i in 1:dim(ddsexpr)[1]){ mean.ut[i] = mean(ddsexpr[i,ut.ids]) }
  for(i in 1:dim(ddsexpr)[1]){ mean.tr[i] = mean(ddsexpr[i,tr.ids]) }
  
  ## Add gene info to res
  res_anno <- data.frame(rownames(res.dds), mean.ut, ddsexpr[,ut.ids], mean.tr, ddsexpr[,tr.ids], 
                         res.dds[,c(2,5,6)])
  rownames(res_anno) <- seq(1:dim(res_anno)[1])
  
  colnames(res_anno)[1] <- "GENEID"
  res_anno <- res_anno[!(duplicated(res_anno$GENEID)), ]
  
  tx2gene.temp <- tx2gene[,c("GENEID", "GENENAME")]
  colnames(tx2gene.temp) <- c("GENEID", "geneSymbol")
  res_anno <- merge(res_anno, tx2gene.temp, by = 'GENEID')
  
  colnames(res_anno)[colnames(res_anno) == "mean.ut"] <- paste0("mean.", comp.condition)
  colnames(res_anno)[colnames(res_anno) == "mean.tr"] <- paste0("mean.", ref.condition)
  
  res_anno <- res_anno[order(res_anno$padj),]
  res_anno <- res_anno[!is.na(res_anno$geneSymbol),]
  res_anno <- res_anno[!is.na(res_anno$padj),]
  res_anno <- res_anno[!(duplicated(res_anno)),]
  
  ## round the values
  for(i in 1:ncol(res_anno)){
    if (typeof(res_anno[,i]) == "double"){
      if(!(colnames(res_anno)[i] %in% c("pvalue", "padj", "log2FoldChange")))
        res_anno[,i] <- round(res_anno[,i], 4)
    }
  }
  
  
  return(res_anno)
}


plotPCAlimma <- function (all_batch_vst, metadata, intgroup = "condition", ntop = 500, returnData = FALSE, 
                          pcsToUse = 1:2, norm = F) 
{
  rv <- rowVars(all_batch_vst)
  select <- order(rv, decreasing = TRUE)[seq_len(min(ntop, length(rv)))]
  pca <- prcomp(t(all_batch_vst[select, ]))
  percentVar <- pca$sdev^2/sum(pca$sdev^2)
  
  intgroup.df <- as.data.frame(metadata[, intgroup, drop = FALSE])
  pcs <- paste0("PC", pcsToUse)
  group <- metadata[[intgroup]]
  d <- data.frame(V1 = pca$x[, pcsToUse[1]], V2 = pca$x[, pcsToUse[2]], 
                  group = group, intgroup.df, name = colnames(all_batch_vst))
  colnames(d)[1:2] <- pcs
  ggplot(data = d, aes_string(x = pcs[1], y = pcs[2], color = "group")) + 
    geom_point(size = 4) + 
    theme(text = element_text(size = 16)) +
    xlab(paste0(pcs[1], ": ", round(percentVar[pcsToUse[1]] * 100), "% variance")) + 
    ylab(paste0(pcs[2], ": ", round(percentVar[pcsToUse[2]] * 100), "% variance"))
}

