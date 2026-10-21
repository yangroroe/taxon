"""% of cells expressing each marker gene per cell type in Terekhova23 (all donors healthy; author L3 labels mapped to the
marker-file cell types). Read-only on the dataset. Output: markers/validation/pctExpressed/Terekhova23.pctExpressed.csv."""
import os
for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]: os.environ[v] = "8"
import numpy as np, pandas as pd, h5py, scipy.sparse as sp, time
D = "/home/ouyangjfc/home/yylim/datasets/pbmc/Terekhova23/rawData/"
M = "/home/ouyangjfc/home/yylim/datasets/pipeline/markers/"
AUTHOR_COL = "L3_celltype"
MAP = {  # Terekhova L3_celltype -> marker-file L2 (or an L1-only group, used for comparison but never a target)
 "CD4T_Naive": "LymT41_CD4Tnaive", "CD4T_Naive-IFN": "LymT41_CD4Tnaive",
 **{f"CD4T_{x}": "LymT42_CD4Tem" for x in ["Tfh", "Th1", "Th2", "Th17", "Th1/Th17", "Th22", "HLA-DR+ memory", "Exhausted-like memory"]},
 **{f"CD4T_{x}": "LymT43_CD4Treg" for x in ["Treg naive", "Treg memory", "Treg KLRB1+RORC+", "Treg cytotoxic"]},
 "CD4T_Temra": "LymT44_CD4Tcyto", "CD4T_Terminal effector": "LymT44_CD4Tcyto",
 "CD8T_Naive": "LymT81_CD8Tnaive", "CD8T_Naive-IFN": "LymT81_CD8Tnaive",
 "CD8T_Tcm CCR4-": "LymT82_CD8Tgzmk", "CD8T_Tcm CCR4+": "LymT82_CD8Tgzmk", "CD8T_Tem GZMK+": "LymT82_CD8Tgzmk",
 "CD8T_Tem GZMB+": "LymT83_CD8Tgzmb", "CD8T_Temra": "LymT83_CD8Tgzmb", "CD8T_NKT-like": "LymT83_CD8Tgzmb", "CD8T_Tmem KLRC2+": "LymT83_CD8Tgzmb",
 "CD8T_Trm": "LymT8_otherL1", "CD8T_HLA-DR+": "LymT8_otherL1", "Mait": "LymT84_CD8Tmait",
 **{f"gdT_{x}": "LymTn2_gdT" for x in ["Vd2 GZMK+", "Vd2 GZMB+", "Vd1 GZMB+", "Vd1 GZMK+", "gd naive"]},
 "DNT_DN T cells": "LymTn1_dnT", "CD8T_Proliferative": "LymT_prolif",
 "NK_CD56bright": "LymNK1_CD56NK", **{f"NK_CD56dim {x}": "LymNK2_CD16NK" for x in ["CD57-", "CD57low", "CD57int", "CD57+"]},
 "NK_Proliferative": "LymNK_prolif",
 "B_Naive": "LymBC1_naiveB", "B_Naive-IFN": "LymBC1_naiveB", "B_Transitional": "LymBC1_naiveB", "B_CD5+ B cells": "LymBC1_naiveB",
 "B_Non-switched memory": "LymBC2_memB", "B_Switched memory": "LymBC2_memB", "B_Atypical memory": "LymBC_atypB",
 "B_Activated": "LymBC_otherL1", "B_Plasma cells": "LymBC3_plasmaB",
 "Myeloid_Classical monocytes": "MyeMn1_CD14Mono", "Myeloid_Non-classical monocytes": "MyeMn2_CD16Mono",
 "Myeloid_pDCs": "MyeDC1_pDC", "Myeloid_cDCs": "MyeDC_cDCs_mixed", "Prog_Progenitor cells": "Other1_HSPC"}
L1 = lambda g: "LymT8" if g.startswith(("LymT8", "LymT84")) else ("LymTn" if g.startswith(("LymTn", "LymT_")) else g.split("_")[0][:5])
MAJOR = lambda g: {"LymT4": "T", "LymT8": "T", "LymTn": "T", "MyeMn": "Mye", "MyeDC": "Mye"}.get(L1(g), L1(g))
STATE = lambda g: g.endswith(("_prolif", "_otherL1"))
TARGET_ALIAS = {"MyeDC2_cDC2": "MyeDC_cDCs_mixed", "MyeDC3_cDC1": "MyeDC_cDCs_mixed", "MyeDC4_ASDC": "MyeDC_cDCs_mixed"}

t0 = time.time()
meta = pd.read_csv(D + "Terekhova23.metadata.full.csv", usecols=["barcode", AUTHOR_COL]).set_index("barcode")
h = h5py.File(D + "pbmc_gex_raw_with_var_obs.h5ad", "r")
obs_names = h["obs"]["_index"].asstr()[:]
var_names = pd.Index(h["var"]["_index"].asstr()[:])
ncount = h["obs"]["nCount_RNA"][:].astype(np.float64)
lab = meta[AUTHOR_COL].reindex(obs_names)
assert lab.notna().all(), int(lab.isna().sum())
unm = sorted(set(lab) - set(MAP)); assert not unm, unm
authors = sorted(set(lab)); ai = pd.Index(authors).get_indexer(lab.values)
a2g = {a: MAP[a] for a in authors}
groups = sorted(set(a2g.values()))

lit = pd.read_csv(M + "pbmcMarkers_literature.csv"); lit["In_literature"] = "yes"
cur = pd.read_csv(M + "pbmcMarkers.csv"); cur = cur[cur.Type != "qc"][["Celltype", "L1", "Type", "Dir", "Gene"]]; cur["In_current"] = "yes"
rows = lit.drop(columns=["In_current"]).merge(cur, on=["Celltype", "Dir", "Gene"], how="outer", suffixes=("", "_cur"))
for c in ["L1", "Type"]: rows[c] = rows[c].fillna(rows[c + "_cur"])
rows = rows.drop(columns=["L1_cur", "Type_cur"]).fillna({"In_literature": "no", "In_current": "no"})
genes = sorted(set(rows.Gene) & set(var_names))
gidx = var_names.get_indexer(genes)
print(f"{len(obs_names):,} cells, {len(groups)} groups, {len(genes)}/{rows.Gene.nunique()} genes present; setup {time.time()-t0:.0f}s", flush=True)

A, K = len(authors), len(genes)
det = np.zeros((A, K)); lsum = np.zeros((A, K)); n = np.bincount(ai, minlength=A).astype(float)
X = h["X"]; ip = X["indptr"]; step = 100000
colmap = np.full(len(var_names), -1); colmap[gidx] = np.arange(K)
for s in range(0, len(obs_names), step):
    e = min(s + step, len(obs_names)); p0, p1 = ip[s], ip[e]
    ind = X["indices"][p0:p1]; dat = X["data"][p0:p1].astype(np.float64)
    rowid = np.repeat(np.arange(e - s), np.diff(ip[s:e + 1]))
    keep = colmap[ind] >= 0
    r, c, v = rowid[keep], colmap[ind[keep]], dat[keep]
    gr = ai[s:e][r]
    np.add.at(det, (gr, c), (v > 0).astype(float))
    np.add.at(lsum, (gr, c), np.log1p(v / ncount[s:e][r] * 1e4))
    if (s // step) % 5 == 0: print(f"  {e:,} cells, {time.time()-t0:.0f}s", flush=True)
apct = pd.DataFrame(det / n[:, None] * 100, index=authors, columns=genes)
gmap = pd.Series(a2g)
dg = pd.DataFrame(det, index=authors).groupby(gmap).sum(); lg = pd.DataFrame(lsum, index=authors).groupby(gmap).sum()
ng = pd.Series(n, index=authors).groupby(gmap).sum()
pct = pd.DataFrame(dg.values / ng.values[:, None] * 100, index=dg.index, columns=genes).loc[groups]
mean = pd.DataFrame(lg.values / ng.values[:, None], index=lg.index, columns=genes).loc[groups]
n = ng.loc[groups].values
members = {g: [a for a in authors if a2g[a] == g] for g in groups}
# % expressed for every marker-file cell type x gene (same layout as the other <ds>.pctExpressed.csv files)
pe = pct.drop(index=[g for g in groups if g.endswith(("_otherL1", "_mixed"))]).stack().rename("pct_expr").reset_index()
pe.columns = ["Celltype", "Gene", "pct_expr"]; pe["n_cells"] = pe.Celltype.map(dict(zip(groups, n.astype(int))))
pe["donors"] = "healthy (all donors)"; pe["label_source"] = "author labels (mapped)"
pe[pe.n_cells >= 50].round({"pct_expr": 1}).to_csv(M + "validation/pctExpressed/Terekhova23.pctExpressed.csv", index=False)

