"""% of cells expressing each marker gene per cell type in Su20 healthy donors (labels: annotL2 from the pbmc-pipeline annotation, not
author labels). Read-only on the dataset; writes markers/validation/pctExpressed/Su20.pctExpressed.csv."""
import numpy as np, pandas as pd, h5py
F = "/home/ouyangjfc/home/yylim/datasets/pbmc/Su20/annot/Su20.annot.h5ad"
M = "/home/ouyangjfc/home/yylim/datasets/pipeline/markers/"
OUT = M + "validation/pctExpressed/Su20.pctExpressed.csv"
h = h5py.File(F, "r")
def obs_col(k):
    g = h["obs"][k]
    if isinstance(g, h5py.Group):
        return pd.Categorical.from_codes(g["codes"][:], g["categories"].asstr()[:])
    return g.asstr()[:]
dis = pd.Series(obs_col("disease")).astype(str)
assert "Healthy" in set(dis), set(dis)
lab = pd.Series(obs_col("annotL2")).astype(str).where(dis.values == "Healthy").values
var = pd.Index(h["var"][h["var"].attrs.get("_index", "_index")].asstr()[:])
nc = h["obs"]["nCount"][:].astype(float)
lit = pd.read_csv(M + "pbmcMarkers_literature.csv")
cur = pd.read_csv(M + "pbmcMarkers.csv"); cur = cur[cur.Type != "qc"]
genes = sorted((set(lit.Gene) | set(cur.Gene)) & set(var))
types = sorted(set(pd.Series(lab).dropna())); ti = pd.Index(types).get_indexer(pd.Series(lab).fillna("__").values)
ok = ti >= 0; n = np.bincount(ti[ok], minlength=len(types))
X = h["X"]; ip = X["indptr"][:]
pct, mean = {}, {}
for g in genes:
    j = var.get_loc(g); a, b = ip[j], ip[j + 1]
    rows = X["indices"][a:b]; v = X["data"][a:b].astype(float)
    t = ti[rows]; m = t >= 0
    pct[g] = np.bincount(t[m], weights=(v[m] > 0).astype(float), minlength=len(types)) / n * 100
    mean[g] = np.bincount(t[m], weights=np.log1p(v[m] / nc[rows][m] * 1e4), minlength=len(types)) / n
P = pd.DataFrame(pct, index=types); MU = pd.DataFrame(mean, index=types)
long = P.stack().rename("pct_expr").to_frame().join(MU.stack().rename("mean_expr")).reset_index()
long.columns = ["Celltype", "Gene", "pct_expr", "mean_expr"]
long["n_cells"] = long.Celltype.map(dict(zip(types, n)))
long = long.round({"pct_expr": 1, "mean_expr": 3})
long = long[long.n_cells >= 50]
long.to_csv(OUT, index=False)
print(f"{len(types)} cell types x {len(genes)} genes -> {OUT}; missing genes: {sorted((set(lit.Gene) | set(cur.Gene)) - set(var))}")
