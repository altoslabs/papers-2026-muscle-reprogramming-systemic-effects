library(ggplot2)
library(cowplot)

dir.create('muscle_aging_pathways/Plots', recursive = TRUE, showWarnings = FALSE)


## GSEA

deg.dir <- 'muscle_aging_pathways/DEGs/'
gsea.combined.res <- read.csv(paste0(deg.dir, 'combined-GSEA.csv'), row.names = 1)

GOIDs <- c('GO:0000959', 'GO:0033108', 'GO:0042775', 'GO:0034976',
           'GO:0000422', 'GO:0000266', 'GO:0006979')

plot.data <- gsea.combined.res[gsea.combined.res$ID %in% GOIDs, ]
plot.data$adjp <- plot.data$qvalue
plot.data$adjp[plot.data$adjp < 0.000001] <- 0.000001

lmt <- 3.0

## rename using the citations
plot.data$comparison[plot.data$comparison == 'Human_aging'] <- 'Human: Lai et al. 2024'
plot.data$comparison[plot.data$comparison == 'Mouse_aging_circ'] <- 'Mouse: Kumar et al. 2024'
plot.data$comparison[plot.data$comparison == 'Mouse_aging_sarco'] <- 'Mouse: SarcoAtlas'
plot.data$comparison[plot.data$comparison == 'Rat_aging'] <- 'Rat: Shavlakadze et al. 2019'
plot.data$comparison[plot.data$comparison == 'Rat_aging_sarco'] <- 'Rat: SarcoAtlas'

plot.data$Description <- factor(plot.data$Description,
                                levels = c('autophagy of mitochondrion',
                                           'response to endoplasmic reticulum stress',
                                           'response to oxidative stress',
                                           'mitochondrial fission',
                                           'mitochondrial RNA metabolic process',
                                           'mitochondrial respiratory chain complex assembly',
                                           'mitochondrial ATP synthesis coupled electron transport'))
ggplot(data = plot.data, aes(x = comparison, y = Description)) +
  geom_point(aes(size = -log10(adjp), color = NES)) +
  scale_color_stepsn(colors=rev(c('#b2182b','#ef8a62','#F5CCB4',
                                  '#f7f7f7',
                                  '#ACD2E9',
                                  '#67a9cf','#2166ac')),
                     n.breaks=9, limits=c(-lmt,lmt), show.limits=T) +
  theme_cowplot() + 
  theme(text = element_text(size = 12)) +
  theme(axis.text.x = element_text(angle = 40, vjust = 1.08, hjust=1.1,
                                   size = 12),
        axis.text.y = element_text(size = 12)) +
  xlab('') + ylab('') + theme(plot.title = element_text(size=12)) +
  ggtitle('Aging GSEA results')
#ggsave('muscle_aging_pathways/Plots/Aging-datasets-GSEA-dotplot.pdf',
       #height = 5, width = 8)


