"""Rough PBMC reference of where cell types sit relative to each other (healthy and disease), from the labelled
PBMC datasets used for pctExpressed (read-only). Per dataset and cell type: UMAP centre (the cell nearest the median),
spread, share of cells, and the 3 nearest cell types by Harmony-PCA centre distance (the same measure as
claude.geneexp nearest_clusters). UMAPs are rotated / scaled differently in every dataset, so the centres are aligned
(generalised Procrustes on shared cell types) before taking the median position and range per type.
Outputs (markers/reference/): layout/<ds>.<state>.layout.csv, pbmcUMAPreference_<state>.csv (positions),
pbmcNeighbours_<state>.csv (how often each type is among another's 3 nearest), pbmcUMAPreference_<state>.png.
Usage: python umapReference.py [--plot-only]"""
import os, sys, glob
for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]: os.environ[v] = "8"
import numpy as np, pandas as pd, h5py
M = "/home/ouyangjfc/home/yylim/datasets/pipeline/markers/"; R = M + "reference/"
sys.path.insert(0, M + "validation"); sys.path.insert(0, "/home/ouyangjfc/home/yylim/datasets/pipeline")
import pctExpressed as P                       # dataset list, label maps, healthy definitions
import cellPipe as cp                          # compartment colours, label placement
MIN_CELLS = 50
ALIAS = {"LymT_prolif": "LymTn3_prolifT", "LymNK_prolif": "LymNK5_prolifNK", "LymBC_intB": "LymBC4_intB"}
D = dict(P.D)
D["Terekhova23"] = ("/home/ouyangjfc/home/yylim/datasets/pbmc/Terekhova23/Terekhova23.raw.h5ad",) + D["Terekhova23"][1:]   # copy with UMAP/PCA
SKIP = {"Gur22", "Ren21"}                      # no UMAP / PCA stored
DISEASE = {"COMBAT22": ("disease", {"COVID", "Flu", "Sepsis"}), "Farhadian22": ("disease", {"HIV"}), "Perez22": ("disease", {"SLE"}),
           "Stephenson22": ("disease", {"Covid"}), "Wilk21": ("disease", {"COVID"}), "Su20": ("disease", {"COVID"})}

def labels(name, state):
    f, lc, mp, tis = D[name]; h = h5py.File(f if f.startswith("/") else P.B + f, "r"); o = h["obs"]
    if isinstance(lc, tuple):
        csv, bc, lcol = lc
        raw = pd.read_csv(csv, usecols=[bc, lcol]).set_index(bc)[lcol].reindex(P.col(o, o.attrs.get("_index", "_index"))).astype(str).values
    else:
        raw = P.col(o, lc)
    lab = (pd.Series(raw) if mp == "identity" else pd.Series(raw).map(mp) if mp is not None else pd.Series(raw).map(P.from_suffix)).astype(object)
    lab[lab.astype(str).str.endswith(("_otherL1", "_mixed")) | lab.isin(["lowQual", "LowQual", "doublet", "nan"])] = np.nan
    if tis is not None: lab[~pd.Series(P.col(o, "tissue")).str.contains(tis).values] = np.nan
    lab = lab.replace(ALIAS)                        # older data names -> current panel names
    if state == "healthy":
        hc, hv = P.HEALTHY[name]
        if hc is not None: lab[~pd.Series(P.col(o, hc)).isin(hv).values] = np.nan
    else:
        dc, dv = DISEASE[name]; lab[~pd.Series(P.col(o, dc)).isin(dv).values] = np.nan
    return h, lab.values

def layout(name, state):
    h, lab = labels(name, state)
    ok = pd.notna(lab)
    if ok.sum() < 1000: return None
    om = h["obsm"]
    ub = "X_umap_harmony" if "X_umap_harmony" in om else "X_umap"
    pb = "X_pca_harmony" if "X_pca_harmony" in om else "X_pca"
    idx = np.where(ok)[0]
    U = om[ub][:][idx, :2].astype(float); Pc = om[pb][:][idx].astype(float); L = lab[idx].astype(str)
    fin = np.isfinite(U).all(axis=1) & np.isfinite(Pc).all(axis=1)          # some cells have no UMAP / PCA
    U, Pc, L = U[fin], Pc[fin], L[fin]
    cnt = pd.Series(L).value_counts(); types = [t for t in cnt.index if cnt[t] >= MIN_CELLS]
    c0 = np.median(U, axis=0); sc_ = np.median(np.linalg.norm(U - c0, axis=1)); U = (U - c0) / sc_     # comparable scale
    rows, pc_cent = [], {}
    for t in types:
        m = L == t; u = U[m]; med = np.median(u, axis=0); cen = u[np.argmin(((u - med) ** 2).sum(axis=1))]
        rows.append(dict(Celltype=t, x=cen[0], y=cen[1], spread=float(np.median(np.linalg.norm(u - cen, axis=1))),
                         n_cells=int(m.sum()), frac=m.sum() / len(L)))
        pc_cent[t] = Pc[m].mean(axis=0)
    out = pd.DataFrame(rows)
    C = np.array([pc_cent[t] for t in types]); dist = np.linalg.norm(C[:, None] - C[None], axis=2); np.fill_diagonal(dist, np.inf)
    out["nearest"] = [";".join(np.array(types)[np.argsort(r)[:3]]) for r in dist]
    out.insert(0, "dataset", name); out["umap"] = ub; out["pca"] = pb
    return out

def procrustes(A, B):
    """Rotation/reflection + scale + shift mapping point set B onto A (rows matched)."""
    ma, mb = A.mean(0), B.mean(0); A0, B0 = A - ma, B - mb
    U_, S, Vt = np.linalg.svd(B0.T @ A0); Rm = U_ @ Vt; s = S.sum() / (B0 ** 2).sum()
    return lambda X: (X - mb) @ Rm * s + ma

def consensus(lays):
    ref = max(lays, key=len).set_index("Celltype")[["x", "y"]]
    for _ in range(5):                                       # generalised Procrustes: align all, re-average, repeat
        al = []
        for l in lays:
            l = l.set_index("Celltype"); com = l.index.intersection(ref.index)
            if len(com) < 4: continue
            f = procrustes(ref.loc[com].values, l.loc[com, ["x", "y"]].values)
            a = l.copy(); a[["x", "y"]] = f(l[["x", "y"]].values); al.append(a.reset_index())
        allp = pd.concat(al); ref = allp.groupby("Celltype")[["x", "y"]].median()
    g = allp.groupby("Celltype")
    res = pd.DataFrame({"x": g.x.median(), "y": g.y.median(), "x_q25": g.x.quantile(.25), "x_q75": g.x.quantile(.75),
                        "y_q25": g.y.quantile(.25), "y_q75": g.y.quantile(.75), "spread": g.spread.median(),
                        "frac_median": g.frac.median(), "n_datasets": g.size()}).round(3)
    return res, allp

def neighbours(lays):
    rows = []
    for l in lays:
        present = set(l.Celltype)
        for r in l.itertuples():
            for nb in r.nearest.split(";"): rows.append((r.Celltype, nb, r.dataset))
    nb = pd.DataFrame(rows, columns=["Celltype", "neighbour", "dataset"])
    both = {(a, b): sum(1 for l in lays if {a, b} <= set(l.Celltype)) for a, b in set(zip(nb.Celltype, nb.neighbour))}
    out = nb.groupby(["Celltype", "neighbour"]).dataset.nunique().rename("n_datasets_nearest").reset_index()
    out["n_datasets_both"] = [both[(a, b)] for a, b in zip(out.Celltype, out.neighbour)]
    out["freq"] = (out.n_datasets_nearest / out.n_datasets_both).round(2)
    return out.sort_values(["Celltype", "freq"], ascending=[True, False])

def plot(res, nbs, state, path):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    pal = cp.annot_palette(res.index) or {}
    fig, ax = plt.subplots(figsize=(16, 14))
    for r in nbs[nbs.freq >= 0.5].itertuples():                       # frequent neighbours = rough trajectory
        if r.Celltype in res.index and r.neighbour in res.index:
            a, b = res.loc[r.Celltype], res.loc[r.neighbour]
            ax.plot([a.x, b.x], [a.y, b.y], color="#999999", lw=0.8 + 2.5 * (r.freq - 0.5), alpha=0.7, zorder=1)
    for t, r in res.iterrows():
        c = pal.get(t, "black")
        ax.plot([r.x_q25, r.x_q75], [r.y, r.y], color=c, lw=3, alpha=0.6, zorder=2)
        ax.plot([r.x, r.x], [r.y_q25, r.y_q75], color=c, lw=3, alpha=0.6, zorder=2)
        ax.scatter(r.x, r.y, s=200 + 4000 * r.frac_median, color=c, edgecolor="black", zorder=3)
    cp._repel_labels(ax, res[["x", "y"]].values, np.array(res.index), fontsize=14, color_of=pal)
    ax.set_title(f"PBMC reference layout ({state}): median position of each cell type across datasets\n"
                 "bars = interquartile range, dot size = median share of cells, grey lines = usual nearest neighbours",
                 fontsize=15)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_frame_on(False)
    fig.savefig(path, dpi=110, bbox_inches="tight"); plt.close(fig)

if __name__ == "__main__":
    os.makedirs(R + "layout", exist_ok=True)
    for state, names in [("healthy", [n for n in D if n not in SKIP]), ("disease", [n for n in DISEASE])]:
        if "--plot-only" not in sys.argv:
            for n in names:
                try:
                    l = layout(n, state)
                    if l is not None: l.to_csv(R + f"layout/{n}.{state}.layout.csv", index=False); print(state, n, len(l), "types", flush=True)
                except Exception as ex: print(state, n, "FAILED", type(ex).__name__, ex, flush=True)
        lays = [pd.read_csv(f) for f in sorted(glob.glob(R + f"layout/*.{state}.layout.csv"))]
        res, _ = consensus(lays); nbs = neighbours(lays)
        res.to_csv(R + f"pbmcUMAPreference_{state}.csv"); nbs.to_csv(R + f"pbmcNeighbours_{state}.csv", index=False)
        plot(res, nbs, state, R + f"pbmcUMAPreference_{state}.png")
        print(state, "reference:", len(res), "types from", len(lays), "datasets", flush=True)
