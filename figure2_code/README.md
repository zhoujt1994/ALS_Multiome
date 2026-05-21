# Figure 2 — Cell-type-specific transcriptional alterations in ALS motor cortex

Code accompanying **Figure 2** and **Extended Data Figure 2** of:

> Bonsall, Kazu, King, Leung, et al. *Single-nucleus multiomic atlas of ALS
> primary motor cortex nominates neuroprotective WDR49-expressing astrocytes.*

This folder covers two DEG/DAR figure panels (`01_DEGs_DARs/`), the GRN
construction pipeline (`02_grn_construction/`), the disease-level PageRank
analyses + AUROC bubble maps + TF cascades (`03_pagerank_disease/`), and the
donor-level PageRank + Cox/KM survival analyses
(`04_pagerank_donor_survival/`). Panels for the rest of Figure 2 (the
differential expression / accessibility analysis itself, motif enrichment,
ATAC tracks for panel 2f, etc.) live in J. Zhou's folder — see the top-level
repository README.

## Panel ↔ notebook map

| Panel | Description | Notebook |
|---|---|---|
| 2b | ASC side-by-side comparative volcano (C9ORF72 vs Sporadic) | `01_DEGs_DARs/diff_gene_volcanoes.ipynb` |
| 2h | Peak LFC vs RNA LFC scatter across cell types | `01_DEGs_DARs/peak_RNA_LFC_scatter.ipynb` |
| 2i | GRN construction schematic (underlying pipeline) | `02_grn_construction/` |
| 2j | TF cascade diagrams for STAT3/FOS in astrocytes | `03_pagerank_disease/pagerank_AUROC_TF_cascade_diagrams.ipynb` |
| 2k | Top-TF PageRank bubble map across cell types (All-ALS) | `03_pagerank_disease/pagerank_AUROC_bubble_map.ipynb` |
| 2l | Kaplan–Meier curve for NRF1 PageRank score in IT L5 | `04_pagerank_donor_survival/cox_pagerank.ipynb` |
| 2m | Cox forest plot for NRF1 PageRank score | `04_pagerank_donor_survival/cox_pagerank.ipynb` |
| ED2b | TF cascade diagrams for ATF2/TFEB in IT L5 | `03_pagerank_disease/pagerank_AUROC_TF_cascade_diagrams.ipynb` |
| ED2c | PageRank bubble map split by subtype (C9ORF72, Sporadic) | `03_pagerank_disease/pagerank_AUROC_bubble_map.ipynb` |
| ED2d | Cox forest plot for NRF1 RNA expression | `04_pagerank_donor_survival/cox_rna_NRF1_forest.ipynb` |

## Pipeline order

`01_DEGs_DARs/` is independent — it consumes the DEG/DAR tables Zhou's pipeline
produces (panel 2h additionally needs the peak-gene correlation pickle from
`02_grn_construction/02b_peaks_to_targets.py`).

The GRN-derived panels (2i, 2j, 2k, 2l, 2m, ED2b, ED2c, ED2d) depend on the
network constructed in `02_grn_construction/` and the disease PageRank scores
from `03_pagerank_disease/disease_pagerank.ipynb`. Run in this order:

```
02_grn_construction/
  01_motif_to_TF_targets.ipynb    # TF ↔ motif ↔ gene mapping (JASPAR + CIS-BP);
                                  # produces per-CT `_gm0001.pkl` (gene mean >0.001)
  02a_motif_to_peaks.ipynb        # FIMO scan of motifs in consensus peaks (per cell type)
  02b_peaks_to_targets.py         # Spearman peak ↔ gene correlations, ±100 kb
  03_assemble_GRN.ipynb           # merge into TF → peak → gene network per cell type
  04_build_GRN_graphs.ipynb       # Tier 1 + Tier 2 edge build, normalize, save
                                  # `network_results/graphs_directed_strict_gm0001/`

03_pagerank_disease/
  disease_pagerank.ipynb                       # per-cell-type, per-subtype PR + AUROC + null model
  pagerank_AUROC_bubble_map.ipynb              # panels 2k, ED2c (consumes the parquet above)
  pagerank_AUROC_TF_cascade_diagrams.ipynb     # panels 2j, ED2b

04_pagerank_donor_survival/
  donor_pagerank.ipynb            # donor-personalized PR for survival input
  cox_pagerank.ipynb              # panels 2l, 2m
  cox_rna_NRF1_forest.ipynb       # panel ED2d
```

## Inputs

All notebooks read paths relative to a single environment variable:

```bash
export ALS_DATA_DIR=/path/to/data
```

Required input artefacts (see Methods of the manuscript and per-notebook headers):

- **`pseudobulk_gene.hdf` / `pseudobulk_peak.hdf`** — donor × cell-type
  pseudobulks (sum of counts; ≥100k RNA UMIs / ≥500k ATAC fragments per
  pseudobulk).
- **`consensus_peaks.bed`** — 479,421 consensus ATAC peaks from MACS3.
- **`05. diffgene/type/results/{ct}-{...}_stats.hdf`** — PyDESeq2 outputs from
  Zhou's differential-analysis folder.
- **`indiv_meta.txt`** — donor metadata: age, sex, disease type, survival
  (months from onset to death).
- **JASPAR + CIS-BP** TF motif PWMs.
- **GENCODE v30** annotation (for ±100 kb peak↔gene linkage).
- **GRN graphs** — produced by `02_grn_construction/03_assemble_GRN.ipynb` to
  `07. GRN/network_results/graphs_directed_strict_gm0001/{ct}_{edges.parquet,genes.npy,ngraph.npz}`.

Raw data are deposited at GEO accession `xxx` (see manuscript Data Availability).

## Environment

Tested with Python 3.10 / 3.11 on Linux. Install:

```bash
pip install -r requirements.txt
```

FIMO (MEME Suite) is required externally for `02a_motif_to_peaks.ipynb`.

## A note on paths

Notebooks were authored in-place and contain hardcoded absolute paths under
two prefixes:

- `/large_storage/zhoulab/leungd/ALS/` — outputs Diana produced
- `/large_storage/zhoulab/zhoujt/project/ALS/` — Zhou's pseudobulks and
  differential-analysis outputs

Replace these with your local equivalents (search-and-replace per file).
Per-notebook headers list the specific files each one expects.

## Layout

```
figure2_code/
├── README.md
├── requirements.txt
├── 01_DEGs_DARs/                # panels 2b, 2h (slim extracts of larger notebooks)
├── 02_grn_construction/         # network build (inputs to all PageRank notebooks)
├── 03_pagerank_disease/         # disease-level PR + bubble maps + TF cascades (2j, 2k, ED2b, ED2c)
└── 04_pagerank_donor_survival/  # donor PR + Cox/KM (2l, 2m, ED2d)
```
