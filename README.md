# Glioblastoma scRNA-seq: tumour states and microenvironment

**Authors:** Azzeddine ALILICHE, Anais HLUSZKO, Corentin OSTA

This project presents a single-cell RNA sequencing analysis of one glioblastoma sample generated from FFPE tissue using the 10x Genomics Chromium Flex assay. The analysis was performed in R with Seurat and complementary single cell tools. 

The main questions were:

1. **Wich malignant and non-malignant cell populations are present in the sample?**
2. **Which transcriptional states characterise the malignant cells?**
3. **What is the composition of the tumour imune microenvironment?**
4. **Which ligand receptor interactions may connect tumour cells, macrophages and vascular cells?**

## Data

- Public 10x Genomics dataset: *Mixture of Lung Cancer and Glioblastoma FFPE Tissues Dissociated Manually or using gentleMACS Dissociator, Multiplexed Samples, 4 Probe Barcodes* (Chromium Flex, Cell Ranger 7.1.0).
- This project analyses **one sample: the manually dissociated glioblastoma sample associated with probe barcode BC3**.
- [Download th raw feature-barcode matrix](https://cf.10xgenomics.com/samples/cell-exp/7.1.0/4plex_human_lungcancer_glioblastoma_scFFPE_multiplex_Glioblastoma_Manual_BC3/4plex_human_lungcancer_glioblastoma_scFFPE_multiplex_Glioblastoma_Manual_BC3_count_sample_raw_feature_bc_matrix.tar.gz)

Because only one tumour was analysed the cells are not independent biological replicates. The results are descriptive and intended to generate biological hypotheses rather than establish conclusions that can be generalised across patients.

## Analysis workflow

| Step | Quarto Document | Main Methods |
|---|---|---|
| 1. Quality control | `code/Glioblastoma_scRNAseq_1_QC.qmd` | Gene, UMI and mitochondrial filters, doublet detection (with scDblFinder) and removal, LogNarmalize |
| 2. Clustering & annotation | `code/Glioblastoma_scRNAseq_2_Clustering.qmd` | Variable feature selection, PCA, Louvain clustering, UMAP, SingleR, GBmap label transfer and marker based manual curation |
| 3. CNV-based malignant cell classification | `code/Glioblastoma_scRNAseq_3_CNV.qmd` | inferCNV, chr7 gain / chr10 loss score calibrated on non-malignant reference populations |
| 4. Malignant transcriptional states | `code/Glioblastoma_scRNAseq_4_States.qmd` | Neftel et al. 2019 meta-modules scores, cell-cycle scores and GO Biological Process enrichment (g:Profiler) |
| 5. Tumour Microenvironment | `code/Glioblastoma_scRNAseq_5_TME.qmd` | Microglia and BDM associated scores, myeloid reclustering, TAM annotation,GO enrichment and exploratory T/NK-cell marker analysis |
| 6. Cell-cell communication | `code/Glioblastoma_scRNAseq_6_CellChat.qmd` | CellChat inferance of ligand receptor interactions and signalling pathways |
| 7. Synthesis | `Glioblastoma_scRNAseq_Synthesis.qmd` | Key results and conclusion |

The rendered reports (self-contained HTML) are in [`report/`](report/). Start with `Glioblastoma_scRNAseq_Synthesis.html`. GitHub doesn't display HTML files, so download them and open them in a browser.

Each step saves an intermediate object in `data/processed_data/`, which is used by the following analysis.

## Key results

### Quality control and cellular composition

- The raw matrix contained **37 143 features** and **392 837 droplet barcodes**.
- Permissive Seurat filtering initially retained **10 306 candidate barcodes**.
- Cells were required to contain more than 800 detected genes, more than 1 000 UMIs and less than 10% mitochondrial transcripts.
- scDblFinder identified **322 putative doublets**.
- The final dataset contained **3 956 predicted singlets** and **18 988** retained genes.
- Unsupervised analysis with the 2 000 variable genes and 20 principal components identified 11 clusters at Louvain resolution 0.2
- Final annotation combined cluster markers, canonical markers, SingleR, GBmap label transfer and manual curation.

The largest annotated populations were MES-like tumour cells (972), excitatory neurons (719), myeloid cells (641), oligodendrocytes (468) and NPC-like tumour cells (461). 

Smaller population included vascular cells, inhibitory neurons, OPCs, astrocytes and T/NK cells. 

An ambiguous low complexity population was retained as `Unclear` for subsequent CNV evaluation.

### CNV-based malignant cell classification

- inferCNV was run using oligodendrocytes, myeloid cells, T/NK cells and vascular cells as non-malignant reference populations.
- A per-cell score based on the characteristic glioblastoma-associated chr7-gain/chr10-loss pattern was compared with the 99th percentile of the reference-cell distribution.
- This operational classification identified **1 288 malignant** and **2 668 non malignant** cells.
- The malignant profile was found in 97.4% of the NPC-like tumour cluster, 71.1% of the MES-like tumour cluster and 66.9% of the `Unclear` cluster.
- A chromosome 12 expression signal associated with increased `MDM2` expression was observed. This is compatible with a possible MDM2-associated amplification but requires DNA-level validation.

The CNV classification is an RNA-based operational definition of malignancy. It is not equivalent to direct DNA copy-number measurement and may miss malignant cells without a strong chr7-gain/chr10-loss profile.

### Malignant transcriptional states

The 1 288 operationally malignant cells were scored using the glioblastoma meta-modules described by Neftel et al.:
| State | Cells | Percentage of malignant cells | Cycling cells |
|---|---:|---:|---:|
| MES-like | 524 | 40.7% | 8 |
| NPC-like | 415 | 32.2% | 42 |
| AC-like | 330 | 25.6% | 10 |
| OPC-like | 19 | 1.5% | 0 |

- AC-like and MES-like cells formed a transciptional continuum, consistent with tumour-state plasticity.
- NPC-like cells were more distinct and contained most of the cycling cells.
- MES-like marker genes were enriched for hypoxia, angiogenesis and wound healing associated processes.
- The OPC-like group was to small and potentially confounded by normal OPCs close to the CNV threshold, so it was not interpreted further.

### Tumour microenvironment


The non malignant myeloid compartment contained **637 cells**. Microglia and Bone-Marrow-Derived Macrophage associated module scores suggested :

-**394 BDM-like cells (61.9%)**
-**243 microglia like cells (38.1%)**

These labels represent transcriptional similarities rather than experimentally confirmed developmental origins. The two programmes formed a continuum rather than completely separated lineages.

Myeloid reclustering identified:
- 220 activated TAMs
- 108 microglia-like TAMs
- 84 hypoxic TAMs
- 80 MRC1 positive BDMs
- 145 low quality cells affected by ambiant or phagocytosed non myeloid RNA.

The low quality population was excluded from the CellChat analysis. Hypoxic TAMs expressed genes including `ADM`, `VEGFA`, `SLC2A1`, `EGLN3`, `NDRG1` and `ANGPTL4`, whereas the MRC1 positive BDM population expressed an immunoregulatory macrophage associated programme.

Only **45 non malignant T/NK cells** were available. Their analysis was therefore exploratory.

### Predicted cell-cell communication

CellChat was applied to the three main malignant states, four interpretable TAM populations, T/NK cells, vascular cells and oligodendrocytes. The analysis identified **3 066 candidate ligand-receptor interactions across 83 signalling pathways**.

- **SPP1-CD44** was the strongest predicted TAM-to-tumour interaction. Activated, hypoxic and microglia-like TAMs were predicted to signal mainly towards MES-like and AC-like tumour cells, with probabilities of approximately 0.16 / 0.32 depending on the sender population and tumour state.
- **VEGF signalling** was mainly directed towards vascular cells. MES-like tumour cells and hypoxic TAMs were among the strongest predicted sources, supporting an angiogenesis-associated communication programme.
- **OSM signalling** from activated TAMs was statistically detected but quantitatively weak, with communication probabilities of approximately 0.0018 / 0.0028, around two orders of magnitude lower than the strongest SPP1-CD44 interactions.
- **PD-L1-PD-1 signalling** was not retained as a CellChat pathway in this dataset. This does not demonstrate the absence of immune-checkpoint activity, particularly given the small T/NK-cell population and transcript dropout.
- **CD47-SIRPA** was not represented as an interaction in the CellChatDB version used here. Expression of the two genes was compatible with the proposed sender and receiver populations, but the interaction was not tested by CellChat.

Reported permutation p-values of zero indicate values below the resolution of the permutation procedure, they are not exact zero probabilities and do not provide evidence of reproducibility across patients.

## Working biological model

The combined results are consistent with a hypoxia associated tumour myeloid vascular ecosystem. MES-like tumour cells and hypoxic TAMs share hypoxia associated transcriptional programmes and predicted to send VEGF signals towards vascular cells. TAM derived SPP1-CD44 signalling may also connect the myeloid compartment with MES-like and AC-like tumour states.

This model remains a hypothesis. The dataset does not contain spatial information, so the inferred populations are not known to be physicaly adjacent, and ligand receptor coexpression does not demonstrate functional or causal signalling.

## Main limitations

- Only one tumour was analysed, without biological replication.
- The sample was generated from FFPE tissue using a targeted Flex probe panel rather than whole transcriptome sequencing.
- inferCNV estimates large scale copy number alterations from RNA expression and does not directly measure DNA.
- Module scores and marker-based annotations describe transcriptional similarity but do not prove lineage or cellular function.
- GO enrichment is descriptive and partly dependent on the genes used to define each population.
- CellChat predicts communication potential from average ligand and receptor expression, it does not demonstrate spatial proximity, protein activity or causal interaction.
- Small populations, particularly the 45 T/NK cells, have reduced statistical sensitivity.

## Repository structure

```
code/                 Quarto analysis documents, ordered from stap 1 to step 6
data/raw_data/        Raw 10x Genomics feature-barcode matrix
data/gbmap_core/      GBmap h5ad file, preprocessing script and light Seurat reference
data/reference/       inferCNV gene positions and Neftel et al. meta module table
data/infercnv_out     inferCNV output files and heatmaps
data/processed_data/  Intermediate Seurat and CellChat objects saved by each step
report/               Rendered HTML reports
```

## Reproduce the analysis

### Requirements

- R 4.5 or later,
- Quarto and RStudio
- The R packages `Seurat`, `scDblFinder`, `SingleR`, `celldex`, `infercnv`, `CellChat`, `gprofiler2`, `readxl`, `rhdf5`, `Matrix`, `dplyr`, `tidyr`, and `ggplot2`.

The `sessionInfo()` output at the end of each Quarto document records the package versions used for that analysis.

On Windows you also need:

- **Rtools 4.5**, to build CellChat from GitHub (`pak::pak("jinworks/CellChat")`).
- **JAGS 4.x**, for rjags and inferCNV. rjags doesn't work with JAGS 5 yet.
- **Python 3**, while installing inferCNV only, through the `PYTHON` environment variable if R doesn't find it.

### Input files:

1. Download and extract the raw feature-barcode matrix into:
 ```text
   data/raw_data/sample_raw_feature_bc_matrix/
   ```
2. Download the **GBmap core atlas** (`.h5ad`, 8 GB) from [CELLxGENE](https://cellxgene.cziscience.com/collections/999f2a15-3d7e-440b-96ae-2c806799c08c) into `data/gbmap_core/`. Then build the light reference once, from the `code/` folder:
   ```
   Rscript prep_gbmap_ref.R
   ```
3. If `gbmap_core_ref.rds` is not already available, build the reduced Seurat reference once. From the `code/` directory, run:

   ```bash
   Rscript ../data/gbmap_core/prep_gbmap_ref.R
   ```
The gene-order file used by inferCNV and the Neftel et al. supplementary table are stored in `data/reference/`.

### Running the workflow

Render the six Quarto documents in numerical order from the `code/` directory:
```bash
quarto render Glioblastoma_scRNAseq_1_QC.qmd
quarto render Glioblastoma_scRNAseq_2_Clustering.qmd
quarto render Glioblastoma_scRNAseq_3_CNV.qmd
quarto render Glioblastoma_scRNAseq_4_States.qmd
quarto render Glioblastoma_scRNAseq_5_TME.qmd
quarto render Glioblastoma_scRNAseq_6_CellChat.qmd
```
GO enrichment uses the g:Profiler web service and therefore requires an internet connection.

## References

- Neftel C. *et al.* An integrative model of cellular states, plasticity, and genetics for glioblastoma. *Cell* 178, 835–849 (2019).
- Hara T. *et al.* Interactions between cancer cells and immune cells drive transitions to mesenchymal-like states in glioblastoma. *Cancer Cell* 39, 779–792 (2021).
- Ruiz-Moreno C. *et al.* Charting the single-cell and spatial landscape of IDH-wild-type glioblastoma with GBmap. *Neuro-Oncology* (2025).
- Jin S. *et al.* CellChat for systematic analysis of cell–cell communication from single-cell transcriptomics. *Nature Protocols* (2024).
- Hao Y. *et al.* Dictionary learning for integrative, multimodal and scalable single-cell analysis (Seurat v5). *Nature Biotechnology* (2024).
- inferCNV of the Trinity CTAT Project, Broad Institute.
