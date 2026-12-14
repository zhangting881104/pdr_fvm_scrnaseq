import os
import glob
import json
import gzip
import shutil
import tarfile
import warnings

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
sc.settings.verbosity = 1

BASE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(BASE, "raw")
SAMPLES = os.path.join(BASE, "samples")
RESULTS = os.path.join(BASE, "results")
FIG = os.path.join(RESULTS, "figures")
for d in (RAW, SAMPLES, RESULTS, FIG):
    os.makedirs(d, exist_ok=True)

TAR = os.path.join(BASE, "GSE245561_RAW.tar")

# -----------------------------------------------------------------------------
# 1. Extract and organize 10x files
# -----------------------------------------------------------------------------
sample_dirs = sorted([
    d for d in glob.glob(os.path.join(SAMPLES, "*"))
    if os.path.isdir(d)
    and os.path.exists(os.path.join(d, "matrix.mtx.gz"))
    and os.path.exists(os.path.join(d, "features.tsv.gz"))
    and os.path.exists(os.path.join(d, "barcodes.tsv.gz"))
])

if sample_dirs:
    # Use already organized 10x sample directories
    sample_ids = [(os.path.basename(d), d) for d in sample_dirs]
    adatas = []
    for sid, sdir in sample_ids:
        a = sc.read_10x_mtx(sdir, var_names="gene_symbols", make_unique=True, cache=False)
        a.obs["sample"] = sid
        adatas.append(a)
        print("LOADED", sid, a.shape, flush=True)
else:
    flag = os.path.join(RAW, "extracted.flag")
    if not os.path.exists(flag):
        with tarfile.open(TAR) as t:
            t.extractall(RAW)
        with open(flag, "w") as fh:
            fh.write("ok")

    all_files = glob.glob(os.path.join(RAW, "**", "*"), recursive=True)
    matrices = [f for f in all_files if "matrix.mtx" in os.path.basename(f)]
    print("MATRIX FILES:", matrices, flush=True)
    if not matrices:
        raise SystemExit("No matrix.mtx found")

    sample_ids = []
    for m in matrices:
        bn = os.path.basename(m)
        for suf in ["_matrix.mtx.gz", "_matrix.mtx", ".matrix.mtx.gz", ".matrix.mtx"]:
            if bn.endswith(suf):
                sample_ids.append((bn[:-len(suf)], m))
                break
        else:
            sample_ids.append((bn.split("_matrix")[0], m))

    adatas = []
    for sid, mpath in sample_ids:
        sdir = os.path.join(SAMPLES, sid)
        os.makedirs(sdir, exist_ok=True)
        cands = [f for f in all_files if os.path.basename(f).startswith(sid)]
        def pick(token):
            hits = [f for f in cands if token in os.path.basename(f)]
            return hits[0] if hits else None
        feat = pick("features.tsv") or pick("genes.tsv")
        bar = pick("barcodes.tsv")
        if feat is None or bar is None:
            raise SystemExit(f"missing companion files for {sid}")
        def norm(src, name):
            dst = os.path.join(sdir, name)
            if not os.path.exists(dst):
                if src.endswith(".gz"):
                    shutil.copyfile(src, dst)
                else:
                    with open(src, "rb") as fi, gzip.open(dst, "wb") as fo:
                        shutil.copyfileobj(fi, fo)
            return dst
        norm(mpath, "matrix.mtx.gz")
        norm(feat, "features.tsv.gz")
        norm(bar, "barcodes.tsv.gz")
        a = sc.read_10x_mtx(sdir, var_names="gene_symbols", make_unique=True, cache=False)
        a.obs["sample"] = sid
        adatas.append(a)
        print("LOADED", sid, a.shape, flush=True)

adata = sc.concat(adatas, label="sample_id", index_unique="-")
adata.obs_names_make_unique()
print("CONCATENATED", adata.shape, flush=True)

# -----------------------------------------------------------------------------
# 2. QC
# -----------------------------------------------------------------------------
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
raw_cells = adata.n_obs
adata = adata[(adata.obs["n_genes_by_counts"] >= 200) & (adata.obs["n_genes_by_counts"] <= 9000)].copy()
adata = adata[adata.obs["pct_counts_mt"] < 25].copy()
sc.pp.filter_genes(adata, min_cells=3)

# Remove erythrocyte contamination (hemoglobin-high cells), which otherwise
# forms a false "stromal" cluster and dominates pseudotime with globin genes.
rbc_genes = [g for g in ["HBA1", "HBA2", "HBB", "HBD", "AHSP", "SLC4A1", "CA1", "ALAS2", "EPB42", "KLF1"] if g in adata.var_names]
if rbc_genes:
    rbc_counts = adata[:, rbc_genes].X
    if hasattr(rbc_counts, "toarray"):
        rbc_counts = rbc_counts.toarray()
    rbc_score = np.asarray(rbc_counts).mean(axis=1)
    keep = rbc_score <= 1.0
    n_rbc = int((~keep).sum())
    adata = adata[keep].copy()
    print(f"RBC FILTER: removed {n_rbc} erythrocytes (score>1)", flush=True)

qc_cells = adata.n_obs
print("QC", raw_cells, "->", qc_cells, flush=True)

qc_summary = {
    "raw_cells": int(raw_cells),
    "qc_cells": int(qc_cells),
    "genes": int(adata.n_vars),
    "samples": {sid: int((adata.obs["sample"] == sid).sum()) for sid, _ in sample_ids},
    "median_genes": float(adata.obs["n_genes_by_counts"].median()),
    "median_counts": float(adata.obs["total_counts"].median()),
}

# -----------------------------------------------------------------------------
# 3. Normalize, HVG, PCA, neighbors, Leiden, UMAP
# -----------------------------------------------------------------------------
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata
sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat")
adata = adata[:, adata.var.highly_variable].copy()
# Batch correction across samples (ComBat on log-normalized HVG matrix)
n_samples = adata.obs["sample"].nunique()
if n_samples > 1:
    print(f"BATCH CORRECTION: ComBat on {n_samples} samples", flush=True)
    sc.pp.combat(adata, key="sample")
    adata.X = adata.X.copy()  # ComBat may leave a read-only array
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=50, svd_solver="arpack")
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=40)
sc.tl.leiden(adata, resolution=0.6, key_added="leiden")
sc.tl.umap(adata)

celltype_counts = adata.obs["leiden"].value_counts().sort_index()
print("CLUSTERS", len(celltype_counts), flush=True)
print(celltype_counts, flush=True)

# -----------------------------------------------------------------------------
# 4. Markers for annotation
# -----------------------------------------------------------------------------
sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon", n_genes=50)
markers_df = sc.get.rank_genes_groups_df(adata, group=None)

MARKER_SETS = {
    "Endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5", "KDR", "EGFL7"],
    "Pericyte": ["RGS5", "PDGFRB", "CSPG4", "NOTCH3", "ACTA2", "TAGLN"],
    "Myofibroblast": ["ACTA2", "TAGLN", "COL1A1", "COL3A1", "AEBP1", "THBS2", "CTHRC1", "MFAP5"],
    "Fibroblast": ["COL1A1", "COL3A1", "DCN", "LUM", "PDGFRA", "COL6A3"],
    "Macrophage": ["PTPRC", "CD68", "CD163", "MRC1", "C1QA", "AIF1", "CSF1R"],
    "T_cell": ["CD3D", "CD3E", "TRAC", "IL7R", "CD8A"],
    "B_cell": ["CD79A", "MS4A1", "CD19", "CD79B"],
    "Muller_glia": ["GFAP", "GLUL", "SLC1A3", "RLBP1"],
    "RPE": ["RPE65", "TTR", "BEST1", "RBP1"],
    "Photoreceptor": ["RHO", "GNAT1", "PDE6B", "RCVRN"],
}

# score each cluster by mean expression of marker genes present
cluster_scores = {}
for ct, genes in MARKER_SETS.items():
    present = [g for g in genes if g in adata.raw.var_names]
    if not present:
        continue
    sub = adata.raw[:, present].to_adata().to_df()
    sub.index = adata.obs_names
    means = sub.groupby(adata.obs["leiden"].astype(str)).mean().mean(axis=1)
    cluster_scores[ct] = means

score_df = pd.DataFrame(cluster_scores)
score_df["assigned"] = score_df.idxmax(axis=1)
print("CLUSTER SCORES", flush=True)
print(score_df.round(3).to_string(), flush=True)

# Map cluster -> cell type. Use marker-based automatic annotation.
# NOTE: the old cluster_override.json was built for the single-sample 12-cluster
# run and is intentionally NOT applied here (cluster IDs change after re-clustering).
ct_map = score_df["assigned"].to_dict()

# Guard: if a cluster is dominated by myeloid markers but was scored as Muller_glia
# (APOE is high in macrophages), reassign to Macrophage.
myeloid = [g for g in ["C1QA", "CD68", "AIF1", "PTPRC"] if g in adata.raw.var_names]
muller = [g for g in ["GFAP", "GLUL", "SLC1A3"] if g in adata.raw.var_names]
expr_raw = adata.raw[:, myeloid + muller].to_adata().to_df()
expr_raw.index = adata.obs_names
cluster_expr = expr_raw.groupby(adata.obs["leiden"].astype(str)).mean()
for cl in ct_map:
    if ct_map[cl] == "Muller_glia" and myeloid and muller:
        m_score = cluster_expr.loc[cl, myeloid].mean() if all(g in cluster_expr.columns for g in myeloid) else 0
        g_score = cluster_expr.loc[cl, muller].mean() if all(g in cluster_expr.columns for g in muller) else 0
        if m_score > g_score:
            ct_map[cl] = "Macrophage"
            print(f"REANNOTATE cluster {cl}: Muller_glia -> Macrophage (myeloid {m_score:.2f} > glia {g_score:.2f})", flush=True)

print("CLUSTER -> CELLTYPE MAP:", ct_map, flush=True)
adata.obs["celltype"] = adata.obs["leiden"].astype(str).map(ct_map).fillna("Unknown")
celltype_fraction = (adata.obs["celltype"].value_counts(normalize=True) * 100).round(2)

# module scores
MODULE_SETS = {
    "Fibrosis": ["COL1A1", "COL3A1", "ACTA2", "TAGLN", "FN1", "CTGF", "LOX", "AEBP1", "THBS2", "CTHRC1", "MFAP5", "LUM"],
    "Angiogenesis": ["VEGFA", "KDR", "ESM1", "ANGPT2", "IGFBP3", "PLAUR", "ADAM15"],
    "Inflammation": ["CCL2", "IL1B", "TNF", "CD68", "CCL5"],
}
for name, genes in MODULE_SETS.items():
    present = [g for g in genes if g in adata.raw.var_names]
    if present:
        sc.tl.score_genes(adata, gene_list=present, score_name=f"score_{name}", use_raw=True)

# -----------------------------------------------------------------------------
# 5. Stromal subset, recluster, pseudotime
# -----------------------------------------------------------------------------
stromal_labels = ["Pericyte", "Myofibroblast", "Fibroblast"]
strom = adata[adata.obs["celltype"].isin(stromal_labels)].copy()
# Remove residual immune cells mis-assigned to stromal clusters (B/T/myeloid).
imm_genes = [g for g in ["MS4A1", "CD79A", "BANK1", "IGHM", "CD3D", "CD3E", "TRAC", "CD68", "C1QA", "PTPRC"] if g in strom.raw.var_names]
if imm_genes:
    ie = strom.raw[:, imm_genes].to_adata().to_df()
    ie.index = strom.obs_names
    imm_score = ie.mean(axis=1)
    keep = imm_score <= 1.0
    n_imm = int((~keep).sum())
    strom = strom[keep].copy()
    print(f"STROMAL IMMUNE FILTER: removed {n_imm} immune cells", flush=True)
print("STROMAL CELLS", strom.n_obs, flush=True)

pseudo_genes = pd.DataFrame()
strom_markers = pd.DataFrame()
if strom.n_obs > 50:
    # adata.layers["counts"] holds raw counts saved before normalization
    strom.X = strom.layers["counts"].copy()
    sc.pp.normalize_total(strom, target_sum=1e4)
    sc.pp.log1p(strom)
    strom.raw = strom
    sc.pp.highly_variable_genes(strom, n_top_genes=1000, flavor="seurat")
    strom = strom[:, strom.var.highly_variable].copy()
    sc.pp.scale(strom, max_value=10)
    sc.tl.pca(strom, n_comps=30, svd_solver="arpack")
    sc.pp.neighbors(strom, n_neighbors=15, n_pcs=20)
    sc.tl.leiden(strom, resolution=0.4, key_added="stromal_leiden")
    sc.tl.umap(strom)
    sc.tl.rank_genes_groups(strom, "stromal_leiden", method="wilcoxon", n_genes=50)
    strom_markers = sc.get.rank_genes_groups_df(strom, group=None)

    # Root pseudotime at the pericyte-like cluster: highest RGS5/PDGFRB and
    # lowest fibrosis score. This excludes any residual erythroid cluster.
    per_genes = [g for g in ["RGS5", "PDGFRB", "NOTCH3", "CSPG4"] if g in strom.raw.var_names]
    root_candidates = []
    for cl in sorted(strom.obs["stromal_leiden"].astype(str).unique()):
        mask = strom.obs["stromal_leiden"].astype(str) == cl
        fib = strom.obs.loc[mask, "score_Fibrosis"].mean() if "score_Fibrosis" in strom.obs else 0
        if per_genes:
            e = strom.raw[mask][:, per_genes].to_adata().to_df()
            peri = float(e.values.mean())
        else:
            peri = 0.0
        root_candidates.append((cl, peri, fib))
        print(f"  root candidate cl={cl} pericyte={peri:.2f} fibrosis={fib:.2f}", flush=True)
    # rank by pericyte score descending, fibrosis ascending
    root_candidates.sort(key=lambda x: (-x[1], x[2]))
    root_cl = root_candidates[0][0] if root_candidates else sorted(strom.obs["stromal_leiden"].astype(str).unique())[0]
    print(f"PSEUDOTIME ROOT cluster {root_cl}", flush=True)
    sc.tl.diffmap(strom)
    root_idx = np.flatnonzero(strom.obs["stromal_leiden"].astype(str) == root_cl)[0]
    strom.uns["iroot"] = root_idx
    sc.tl.dpt(strom)
    # correlate genes with pseudotime (vectorized over all HVGs)
    X = strom[:, strom.var_names].to_df()
    pt = pd.to_numeric(strom.obs["dpt_pseudotime"], errors="coerce").astype(float)
    valid = pt.notna()
    Xv = X.loc[valid].astype(float)
    ptv = pt[valid].values
    # standardize columns, skip zero-variance
    Xc = Xv - Xv.mean(axis=0)
    sd = Xc.std(axis=0).replace(0, np.nan)
    Xz = (Xc / sd).fillna(0.0)
    ptz = (ptv - ptv.mean()) / (ptv.std() if ptv.std() > 0 else 1.0)
    cors_arr = (Xz.values.T @ ptz) / max(len(ptv) - 1, 1)
    cors = dict(zip(X.columns, cors_arr))
    # exclude any residual globin/erythroid genes from fibrogenic trajectory
    globins = {"HBA1", "HBA2", "HBB", "HBD", "AHSP", "SLC4A1", "CA1", "ALAS2", "EPB42", "KLF1", "HEMGN", "SPTA1", "RHAG"}
    immune = {"MS4A1", "CD79A", "BANK1", "BLK", "IGHM", "IGHD", "PAX5", "TCL1A", "CD3D", "CD3E", "TRAC", "IL7R", "CD68", "C1QA", "PTPRC", "AIF1"}
    cors = {g: r for g, r in cors.items() if g not in globins and g not in immune}
    pseudo_genes = pd.DataFrame({"gene": list(cors.keys()), "corr_pseudotime": list(cors.values())})
    pseudo_genes = pseudo_genes.reindex(pseudo_genes["corr_pseudotime"].abs().sort_values(ascending=False).index).head(100)
else:
    root_cl = None

strom.write(os.path.join(BASE, "stromal.h5ad"))

# -----------------------------------------------------------------------------
# 6. Candidate target screening
# -----------------------------------------------------------------------------
drug = pd.read_csv(os.path.join(BASE, "drug_targets.csv"))
drug_genes = set(drug["gene"].astype(str))

# Significant genes upregulated in any stromal subcluster
de_up = set()
de_fc = {}
if len(strom_markers):
    sig = strom_markers[(strom_markers["logfoldchanges"] > 0.25) & (strom_markers["pvals_adj"] < 0.05)]
    de_up = set(sig["names"].astype(str))
    de_fc = dict(zip(sig["names"].astype(str), sig["logfoldchanges"]))

# Genes associated with the fibrogenic trajectory
pt_corr = dict(zip(pseudo_genes["gene"], pseudo_genes["corr_pseudotime"])) if len(pseudo_genes) else {}
pt_pos = {g for g, r in pt_corr.items() if abs(r) > 0.2}

candidate = sorted(drug_genes & (de_up | pt_pos))
candidate_pt = sorted(drug_genes & de_up & pt_pos)
print("DE_UP", len(de_up), "DRUG", len(drug_genes), "CANDIDATES", candidate, flush=True)

cand_df = drug[drug["gene"].isin(candidate)].copy()
if len(cand_df):
    cand_df["in_pseudotime"] = cand_df["gene"].isin(candidate_pt)
    cand_df["log2FC_stromal"] = cand_df["gene"].map(de_fc)
    cand_df["corr_pseudotime"] = cand_df["gene"].map(pt_corr)
else:
    cand_df = pd.DataFrame(columns=list(drug.columns) + ["in_pseudotime", "log2FC_stromal", "corr_pseudotime"])

# -----------------------------------------------------------------------------
# 7. Ligand-receptor scoring (simplified)
# -----------------------------------------------------------------------------
LR_PAIRS = [
    ("TGFB1", "TGFBR1"), ("TGFB1", "TGFBR2"), ("PDGFB", "PDGFRB"),
    ("CCL2", "CCR2"), ("SPP1", "ITGAV"), ("VEGFA", "KDR"),
    ("ANGPT2", "TEK"), ("EFNB2", "EPHB4"), ("JAG1", "NOTCH1"),
    ("CXCL12", "CXCR4"), ("MIF", "CD74"), ("LGALS3", "CD69"),
]
ct = adata.obs["celltype"].astype(str)
# Compute per-celltype mean only for the ~24 genes used in LR pairs (memory safe)
lr_genes = sorted({g for pair in LR_PAIRS for g in pair})
lr_genes = [g for g in lr_genes if g in adata.raw.var_names]
if lr_genes:
    lr_expr = pd.DataFrame(
        {g: adata.raw[:, g].to_adata().to_df().iloc[:, 0].values for g in lr_genes},
        index=adata.obs_names,
    )
    ct_means = lr_expr.groupby(ct).mean()
else:
    ct_means = pd.DataFrame()
lr_rows = []
for lig, rec in LR_PAIRS:
    if lig not in ct_means.columns or rec not in ct_means.columns:
        continue
    for sender in ct_means.index:
        for receiver in ct_means.index:
            score = float(ct_means.loc[sender, lig] * ct_means.loc[receiver, rec])
            lr_rows.append({"ligand": lig, "receptor": rec, "sender": sender, "receiver": receiver, "score": score})
lr_df = pd.DataFrame(lr_rows).sort_values("score", ascending=False) if lr_rows else pd.DataFrame()

# -----------------------------------------------------------------------------
# 8. Save outputs
# -----------------------------------------------------------------------------
qc_summary["stromal_cells"] = int(strom.n_obs)
qc_summary["stromal_clusters"] = int(strom.obs["stromal_leiden"].nunique()) if "stromal_leiden" in strom.obs else 0
qc_summary["pseudotime_root_cluster"] = str(root_cl)
qc_summary["candidate_targets"] = candidate
qc_summary["candidate_targets_with_pseudotime"] = candidate_pt

json.dump(qc_summary, open(os.path.join(RESULTS, "summary.json"), "w"), ensure_ascii=False, indent=2)
celltype_counts.to_csv(os.path.join(RESULTS, "cluster_counts.csv"))
celltype_fraction.to_csv(os.path.join(RESULTS, "celltype_fraction.csv"))
score_df.to_csv(os.path.join(RESULTS, "cluster_marker_scores.csv"))
markers_df.to_csv(os.path.join(RESULTS, "cluster_markers.csv"), index=False)
strom_markers.to_csv(os.path.join(RESULTS, "stromal_markers.csv"), index=False)
pseudo_genes.to_csv(os.path.join(RESULTS, "pseudotime_genes.csv"), index=False)
cand_df.to_csv(os.path.join(RESULTS, "candidate_targets.csv"), index=False)
lr_df.to_csv(os.path.join(RESULTS, "ligand_receptor_scores.csv"), index=False)
adata.write(os.path.join(BASE, "adata.h5ad"))

# -----------------------------------------------------------------------------
# 9. Figures
# -----------------------------------------------------------------------------
def savefig(name):
    path = os.path.join(FIG, name)
    plt.tight_layout()
    plt.savefig(path, dpi=160, bbox_inches="tight")
    plt.close()
    return path

sc.pl.umap(adata, color=["celltype"], legend_loc="on data", show=False, title="PDR fibrovascular membrane atlas")
savefig("fig1_umap_celltype.png")

sc.pl.umap(adata, color=["sample"], show=False, title="Sample origin")
savefig("fig2_sample_origin.png")

genes_dot = ["PECAM1", "VWF", "RGS5", "PDGFRB", "ACTA2", "AEBP1", "COL1A1", "DCN", "PTPRC", "CD68", "CD3D", "GFAP"]
genes_dot = [g for g in genes_dot if g in adata.raw.var_names]
sc.pl.dotplot(adata, genes_dot, groupby="celltype", standard_scale="var", show=False)
savefig("fig3_marker_dotplot.png")

if "score_Fibrosis" in adata.obs:
    sc.pl.umap(adata, color=["score_Fibrosis", "score_Angiogenesis", "score_Inflammation"], show=False)
    savefig("fig4_module_scores.png")

if "stromal_leiden" in strom.obs:
    sc.pl.umap(strom, color=["stromal_leiden", "dpt_pseudotime"], show=False)
    savefig("fig5_stromal_pseudotime.png")

print("ANALYSIS_DONE", flush=True)
print(json.dumps(qc_summary, ensure_ascii=False, indent=2), flush=True)
