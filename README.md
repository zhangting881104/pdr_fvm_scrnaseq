# Single-cell atlas of PDR fibrovascular membranes

Reproducible analysis code for the study *"Single-cell transcriptomic profiling of fibrovascular membranes in proliferative diabetic retinopathy reveals stromal heterogeneity and candidate anti-fibrotic targets"* (submitted to *BMC Ophthalmology*).

This repository reconstructs the single-cell landscape of human proliferative diabetic retinopathy (PDR) fibrovascular membranes (FVMs) from the public dataset **GSE245561** (4 samples), identifies stromal heterogeneity and a pericyte-to-myofibroblast-like trajectory, and prioritizes candidate anti-fibrotic targets by integrating differential expression, pseudotime correlation, ligand–receptor scoring and drug-target annotation.

> **Note:** This is a secondary, exploratory re-analysis of public data. All findings are hypothesis-generating and require functional validation.

## Contents

| Path | Description |
|---|---|
| `analyze.py` | Main analysis: merge → QC → ComBat → HVG/PCA/Leiden/UMAP → annotation → stromal re-clustering → DPT → target screening → ligand–receptor → figures |
| `fetch_all_data.py` | One-command download of all 4 GSM samples and organization into standard 10x directories |
| `download_samples.py` / `organize_samples.py` | Original stepwise download/organize scripts kept for provenance |
| `drug_targets.csv` | Literature-curated drug-target gene list |
| `results/` | Result tables (CSV) and the 5 figuresused in the manuscript |
| `data/` | Empty placeholder — raw 10x matrices are downloaded here and are **not** committed |

## Requirements

- Python 3.13 (3.9+ should also work)
- Packages: see `requirements.txt`

```bash
python -m venv .venv
source .venv/bin/activate            # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Key libraries: `scanpy`, `anndata`, `numpy`, `pandas`, `scipy`, `scikit-learn`, `matplotlib`, `leidenalg`, `igraph`, `umap-learn`, `harmonypy` (ComBat dependency).

**Performance note:** On large datasets, `scanpy`'s neighbors step uses Numba JIT. Precompiled caches can fail in sandboxed environments. If needed, set a writable cache location:

```bash
export NUMBA_CACHE_DIR=/tmp/numba_cache
```

## Reproduce

### 1. Fetch the data

GSE245561 contains four human PDR FVM samples. The script downloads each sample's `matrix.mtx.gz`, `features.tsv.gz` and `barcodes.tsv.gz` from the GEO FTP direct links (resume-capable) and verifies gzip integrity before organizing them into `samples/<GSM>_<name>/` in standard 10x format.

```bash
python fetch_all_data.py
```

Expected samples:

| GSM | Sample name |
|---|---|
| GSM7845000 | AF-TD-FAW-1 |
| GSM7845001 | AF-TD-FAW-2 |
| GSM7845002 | AF-TD-TED-2 |
| GSM7845003 | AF-TTF-1 |

> GEO can rate-limit bulk downloads. If a file is truncated, simply re-run the script — it resumes with `curl -C -`. Raw matrices are ~15 MB each and are intentionally **not** stored in this repository.

### 2. Run the analysis

```bash
python analyze.py
```

The script writes all outputs into `results/` (overwriting the committed copies) and logs QC metrics and the cluster→celltype map to stdout. Runtime is a few minutes on a laptop.

### 3. Key outputs

- `results/summary.json` — QC metrics, cell counts, pseudotime root, candidate targets
- `results/celltype_fraction.csv` — proportions of the six cell classes
- `results/candidate_targets.csv` — prioritized anti-fibrotic candidates with druggability
- `results/pseudotime_genes.csv` — genes correlated with fibrotic pseudotime
- `results/ligand_receptor_scores.csv` — sender→receiver communication scores
- `results/cluster_counts.csv` — cell counts per Leiden cluster
- `results/cluster_marker_scores.csv` — marker-module scores per cluster
- `results/cluster_markers.csv` — top DE marker genes per cluster
- `results/stromal_markers.csv` — marker genes across stromal subclusters
- `results/figures/fig1`–`fig5` — UMAP atlas, sample origin, marker dot plot, module scores, stromal pseudotime

## Headline results

- 9,928 raw cells → 8,771 after QC; 19 clusters → 6 cell classes (macrophages 26.74%, endothelial 23.93%, pericytes 20.45%, myofibroblasts 10.88%, fibroblasts 10.33%, T cells 7.67%).
- 3,628 stromal cells → 9 subclusters; DPT rooted at a pericyte-like cluster.
- EFEMP1 (r = 0.416) and SFRP4 (r = 0.339) positive, MMP9 (r = −0.256) negative with pseudotime.
- Nine candidates: ACTA2, AEBP1, CCL2, COL3A1, IGFBP3, LUM, MMP9, THBS2, TIMP3. AEBP1 (log2FC = 2.49) reproduces the original study; MIF–CD74 is the top ligand–receptor axis.

## Data availability

Raw data: [GEO GSE245561](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245561). The original study is Corano Scheri et al., *JCI Insight* 2023;8(23):e172062 (PMID 37917183).

## License

MIT — see `LICENSE`.
