# muscle-reprogramming-systemic-effects

Analysis code for bulk RNA-seq and single-nucleus RNA-seq (snRNA-seq) of mice with muscle-specific OSKM expression, induced by doxycycline (2-day dox, 2 dox cycles, or 11 dox cycles in old mice). Raw sequencing data are available on GEO under Accession No. GSE342008.

## Repository structure

| Folder / file | Contents |
|---|---|
| `bulkRNA_seq/` | Bulk RNA-seq analysis of quadriceps, heart, liver, brain and white adipose tissue |
| `snRNA_seq/` | snRNA-seq of tibialis anterior |
| `muscle_aging_pathways/` | GSEA of published muscle aging datasets from human, mouse and rat |
| `metadata/` | Sample metadata for each bulk tissue and snRNA-seq, transcript-to-gene table |
| `data/external/` | Published DEGs from studies of muscle after exercise, rapamycin, and calorie restriction. |
| `functions.R` | Helper functions |

## Usage

Before running, set `rna.data.path` (bulk) or `sn.data.path` (snRNA-seq) at the top of each script to the folder that holds the processed GEO data.


## Requirements

R with:

- CRAN: Seurat (v5), SoupX, harmony, dplyr, Matrix, ggplot2, ggrepel, cowplot, patchwork, pheatmap, colorspace, lsa
- Bioconductor: DESeq2, limma, tximport, clusterProfiler, GOstats, AnnotationDbi, org.Mm.eg.db, org.Hs.eg.db, org.Rn.eg.db
- GitHub: DoubletFinder


## Data sources

The files in `data/external/` and `muscle_aging_pathways/DEGs/` come from published studies. They are not covered by this repository's MIT license, which applies to the code only; please cite the original studies if used.

Downloaded as published:

| File | Study |
|---|---|
| `data/external/Furrer-steady-state-WT-trained-vs-untrained.csv` | Furrer et al. (2023) Molecular control of endurance training adaptation in male mouse skeletal muscle. *Nat Metab* 5, 2020–2035. doi:10.1038/s42255-023-00891-y |
| `muscle_aging_pathways/DEGs/SarcoAtlas-mouse-old-28Mo-vs-young-8Mo-EdgeR.tsv`, `muscle_aging_pathways/DEGs/SarcoAtlas-rat-old-24Mo-vs-young-8Mo-EdgeR.tsv` | Ham et al. (2020) The neuromuscular junction is a focal point of mTORC1 signaling in sarcopenia. *Nat Commun* 11, 4510. doi:10.1038/s41467-020-18140-1 |

Differential expression computed for this study from the public data:

| File | Study |
|---|---|
| `data/external/RM-vs-Control-30mo-mice.csv`, `data/external/CR-vs-Control-30mo-mice.csv` | Ham et al. (2022) Distinct and additive effects of calorie restriction and rapamycin in aging skeletal muscle. *Nat Commun* 13, 2025. doi:10.1038/s41467-022-29714-6 |
| `muscle_aging_pathways/DEGs/Kumar-mouse-aging-old-96w-vs-young-26w-male-and-female-ZT0-ZT4.csv` | Kumar et al. (2024) Brain-muscle communication prevents muscle aging by maintaining daily physiology. *Science* 384, 563–572. doi:10.1126/science.adj8533 |
| `muscle_aging_pathways/DEGs/Shavlakadze-rat-aging-old-27Mo-vs-young-6Mo-male.csv` | Shavlakadze et al. (2019) Age-related gene expression signature in rats demonstrate early, late, and linear transcriptional changes from multiple tissues. *Cell Rep* 28, 3263–3273.e3. doi:10.1016/j.celrep.2019.08.043 |
| `muscle_aging_pathways/DEGs/Lai2024-human-aging-old-vs-young-Male-China-snRNA.csv` | Lai et al. (2024) Multimodal cell atlas of the ageing human skeletal muscle. *Nature* 629, 154–164. doi:10.1038/s41586-024-07348-6 |


Citation:
Hong et al. (2026) Partial myofiber reprogramming improves muscle function and induces systemic metabolic remodeling in aged mice. *Science Advances*.
