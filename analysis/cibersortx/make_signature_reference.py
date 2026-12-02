#!/usr/bin/env python3
"""
make_signature_reference.py

Builds the CIBERSORTx single-cell reference file from the first-trimester
human brain atlas of Braun et al. 2023 (Science, doi:10.1126/science.adf1226).

1. Download human_dev.h5ad from https://github.com/linnarsson-lab/developing-human-brain
   and save it as analysis/data/external/human_dev.h5ad (large file).
2. Make the mixture file first (make_cibersortx_mixture.R): only genes that are
   also in the mixture are kept.
3. From the project root:

   # look at the cell metadata: column names and their values
   python analysis/cibersortx/make_signature_reference.py --inspect

   # build the reference (change column names/values to what --inspect shows)
   python analysis/cibersortx/make_signature_reference.py \
       --label-col CellClass --region-col Region --region-values Forebrain Midbrain

Output
  analysis/data/cibersortx_sc_reference.txt
    tab-delimited, genes (symbols) x cells. Header row = cell-type label of each
    cell (CIBERSORTx format). Values = CPM, linear scale (not log).

Our bulk samples are forebrain + midbrain (Cardoso-Moreira et al. 2019), so
cells from both regions are used by default.

Needs: pip install anndata pandas numpy scipy
"""

import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

p = argparse.ArgumentParser()
p.add_argument("--h5ad", default="analysis/data/external/human_dev.h5ad")
p.add_argument("--mixture", default="analysis/data/cibersortx_mixture_TPM.txt")
p.add_argument("--out", default="analysis/data/cibersortx_sc_reference.txt")
p.add_argument("--inspect", action="store_true", help="print metadata and exit")
p.add_argument("--label-col", default="CellClass", help="obs column with cell-type labels")
p.add_argument("--region-col", default="Region", help="obs column to filter on ('' = none)")
p.add_argument("--region-values", nargs="*", default=["Forebrain", "Midbrain"])
p.add_argument("--cells-per-type", type=int, default=200)
p.add_argument("--min-cells", type=int, default=50, help="drop cell types with fewer cells")
p.add_argument("--gene-col", default="", help="var column with gene symbols ('' = auto)")
p.add_argument("--seed", type=int, default=1)
a = p.parse_args()

adata = ad.read_h5ad(a.h5ad, backed="r")   # backed: does not load the matrix into memory
obs = adata.obs

if a.inspect:
    print(f"{adata.n_obs} cells x {adata.n_vars} genes\n")
    for c in obs.columns:
        vc = obs[c].value_counts()
        if len(vc) <= 60:
            print(f"\n== {c} ({len(vc)} values)\n{vc.to_string()}")
        else:
            print(f"\n== {c}: {len(vc)} distinct values")
    print("\nvar columns:", list(adata.var.columns))
    print("var index example:", list(adata.var_names[:5]))
    print("raw counts in .raw:", adata.raw is not None)
    sys.exit(0)

# ---- Select cells: region filter, then up to N random cells per type --------
mask = np.ones(adata.n_obs, dtype=bool)
if a.region_col:
    mask &= obs[a.region_col].astype(str).isin(a.region_values).to_numpy()
labels = obs[a.label_col].astype(str).to_numpy()
print(f"{mask.sum()} cells after region filter")

rng = np.random.default_rng(a.seed)
chosen = []
for lab in sorted(set(labels[mask])):
    idx = np.flatnonzero(mask & (labels == lab))
    if len(idx) < a.min_cells or lab in ("nan", ""):
        print(f"  skip {lab}: {len(idx)} cells")
        continue
    take = rng.choice(idx, size=min(a.cells_per_type, len(idx)), replace=False)
    chosen.append(take)
    print(f"  {lab}: {len(take)} of {len(idx)} cells")
chosen = np.sort(np.concatenate(chosen))

# ---- Load only the chosen cells; use raw counts if the file has them --------
sub = adata[chosen].to_memory()
if sub.raw is not None:
    X, var = sub.raw.X, sub.raw.var
else:
    X, var = sub.X, sub.var
X = sp.csr_matrix(X, dtype=np.float64)

if a.gene_col:
    sym = var[a.gene_col].astype(str)
elif "feature_name" in var.columns:
    sym = var["feature_name"].astype(str)
elif "Gene" in var.columns:
    sym = var["Gene"].astype(str)
else:
    sym = pd.Series(var.index.astype(str), index=var.index)
sym = sym.str.replace(r"_ENSG\d+$", "", regex=True).to_numpy()

# ---- CPM (linear) ------------------------------------------------------------
lib = np.asarray(X.sum(axis=1)).ravel()
lib[lib == 0] = 1
X = sp.diags(1e6 / lib) @ X

# genes x cells; sum duplicated symbols
df = pd.DataFrame.sparse.from_spmatrix(X.T.tocsr(), index=sym).sparse.to_dense()
df = df.groupby(level=0).sum()

# keep genes shared with the mixture file
mix_genes = pd.read_csv(a.mixture, sep="\t", usecols=[0]).iloc[:, 0].astype(str)
shared = df.index.intersection(mix_genes)
print(f"{len(shared)} genes shared with the mixture file (of {df.shape[0]})")
df = df.loc[shared]
df = df.loc[df.sum(axis=1) > 0]

df.columns = labels[chosen]
df.index.name = "GeneSymbol"

Path(a.out).parent.mkdir(parents=True, exist_ok=True)
df.to_csv(a.out, sep="\t", float_format="%.4g")
print(f"Wrote {df.shape[0]} genes x {df.shape[1]} cells to {a.out}")
