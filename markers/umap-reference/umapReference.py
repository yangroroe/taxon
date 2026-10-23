"""Rough PBMC reference of where cell types sit relative to each other (healthy donors), from the labelled
PBMC datasets listed below (read-only). Per dataset and cell type: UMAP centre (the cell nearest the median),
spread, share of cells, and the 3 nearest cell types by Harmony-PCA centre distance (the same measure as
claude.geneexp nearest_clusters). UMAPs are rotated / scaled differently in every dataset, so the centres are aligned
(generalised Procrustes on shared cell types) before taking the median position and range per type.
Outputs (markers/umap-reference/): layout/<ds>.healthy.layout.csv, pbmcUMAPreference_healthy.csv (positions),
pbmcNeighbours_healthy.csv (how often each type is among another's 3 nearest), pbmcUMAPreference_healthy.png.
Usage: python umapReference.py [--plot-only]"""
import os, sys, glob
for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]: os.environ[v] = "8"
import numpy as np, pandas as pd, h5py
M = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"; R = M + "umap-reference/"
sys.path.insert(0, os.path.dirname(M.rstrip("/")))
import cellPipe as cp                          # compartment colours, label placement
MIN_CELLS = 50
B = "/home/ouyangjfc/home/yylim/datasets_old/pbmc/"   # labelled datasets (older runs)
SUFFIX = {"naiveB": "LymBC1_naiveB", "memB": "LymBC2_memB", "plasmaB": "LymBC3_plasmaB", "CD56NK": "LymNK1_CD56NK", "CD16NK": "LymNK2_CD16NK",
          "AdapNK": "LymNK3_AdapNK", "ILC": "LymNK4_ILC", "CD4Tnaive": "LymT41_CD4Tnaive", "CD4Tem": "LymT42_CD4Tem", "CD4Treg": "LymT43_CD4Treg",
          "CD4Tcyto": "LymT44_CD4Tcyto", "CD8Tnaive": "LymT81_CD8Tnaive", "CD8Tgzmk": "LymT82_CD8Tgzmk", "CD8Tgzmb": "LymT83_CD8Tgzmb",
          "CD8Tmait": "LymT84_CD8Tmait", "dnT": "LymTn1_dnT", "gdT": "LymTn2_gdT", "pDC": "MyeDC1_pDC", "cDC2": "MyeDC2_cDC2", "cDC1": "MyeDC3_cDC1",
          "CD14Mono": "MyeMn1_CD14Mono", "CD16Mono": "MyeMn2_CD16Mono", "HSPC": "Other1_HSPC", "Platelet": "Other2_Platelet", "RBC": "Other3_RBC",
          "ProlifT": "LymT_prolif", "ProlifNK": "LymNK_prolif", "Mast": "Other4_MastBaso"}
def from_suffix(l): return SUFFIX.get(l.split("_")[-1])
STEPH = {"B_naive": "LymBC1_naiveB", "B_immature": "LymBC1_naiveB", "B_non-switched_memory": "LymBC2_memB", "B_switched_memory": "LymBC2_memB",
         "B_exhausted": "LymBC_atypB", "Plasma_cell_IgA": "LymBC3_plasmaB", "Plasma_cell_IgG": "LymBC3_plasmaB", "Plasma_cell_IgM": "LymBC3_plasmaB",
         "Plasmablast": "LymBC3_plasmaB", "CD14_mono": "MyeMn1_CD14Mono", "CD83_CD14_mono": "MyeMn1_CD14Mono", "CD16_mono": "MyeMn2_CD16Mono",
         "C1_CD16_mono": "MyeMn3_Macro", "CD4.Naive": "LymT41_CD4Tnaive", **{f"CD4.{x}": "LymT42_CD4Tem" for x in ["CM", "EM", "IL22", "Tfh", "Th1", "Th17", "Th2"]},
         "CD4.Prolif": "LymT_prolif", "CD8.Prolif": "LymT_prolif", "CD8.Naive": "LymT81_CD8Tnaive", "CD8.EM": "LymT82_CD8Tgzmk", "CD8.TE": "LymT83_CD8Tgzmb",
         "MAIT": "LymT84_CD8Tmait", "Treg": "LymT43_CD4Treg", "gdT": "LymTn2_gdT", "NK_16hi": "LymNK2_CD16NK", "NK_56hi": "LymNK1_CD56NK",
         "NK_prolif": "LymNK_prolif", "ILC1_3": "LymNK4_ILC", "ILC2": "LymNK4_ILC", "pDC": "MyeDC1_pDC", "DC1": "MyeDC3_cDC1", "DC2": "MyeDC2_cDC2",
         "DC3": "MyeDC2_cDC2", "ASDC": "MyeDC4_ASDC", "HSC_CD38neg": "Other1_HSPC", "HSC_CD38pos": "Other1_HSPC", "HSC_prolif": "Other1_HSPC",
         "Platelets": "Other2_Platelet", "RBC": "Other3_RBC"}
REN = {"B_c01-TCL1A": "LymBC1_naiveB", "B_c02-MS4A1-CD27": "LymBC2_memB", "B_c03-CD27-AIM2": "LymBC2_memB", "B_c04-SOX5-TNFRSF1B": "LymBC_atypB",
       "B_c05-MZB1-XBP1": "LymBC3_plasmaB", "DC_c1-CLEC9A": "MyeDC3_cDC1", "DC_c2-CD1C": "MyeDC2_cDC2", "DC_c4-LILRA4": "MyeDC1_pDC",
       "Mono_c1-CD14-CCL3": "MyeMn1_CD14Mono", "Mono_c2-CD14-HLA-DPB1": "MyeMn1_CD14Mono", "Mono_c3-CD14-VCAN": "MyeMn1_CD14Mono",
       "Mono_c5-CD16": "MyeMn2_CD16Mono", "NK_c01-FCGR3A": "LymNK2_CD16NK", "NK_c02-NCAM1": "LymNK1_CD56NK", "NK_c03-MKI67": "LymNK_prolif",
       "Mega": "Other2_Platelet", "Mast": "Other4_MastBaso", **{f"Neu_c{i}": "MyeMn4_Neu" for i in range(1, 7)},
       "T_CD4_c01-LEF1": "LymT41_CD4Tnaive", **{k: "LymT42_CD4Tem" for k in ["T_CD4_c02-AQP3", "T_CD4_c03-ITGA4", "T_CD4_c04-ANXA2", "T_CD4_c05-FOS",
       "T_CD4_c06-NR4A2", "T_CD4_c07-AHNAK", "T_CD4_c08-GZMK-FOS_h", "T_CD4_c09-GZMK-FOS_l", "T_CD4_c10-IFNG"]},
       "T_CD4_c11-GNLY": "LymT44_CD4Tcyto", "T_CD4_c12-FOXP3": "LymT43_CD4Treg", "T_CD4_c13-MKI67-CCL5_l": "LymT_prolif", "T_CD4_c14-MKI67-CCL5_h": "LymT_prolif",
       "T_CD8_c01-LEF1": "LymT81_CD8Tnaive", "T_CD8_c02-GPR183": "LymT82_CD8Tgzmk", "T_CD8_c03-GZMK": "LymT82_CD8Tgzmk", "T_CD8_c05-ZNF683": "LymT83_CD8Tgzmb",
       "T_CD8_c07-TYROBP": "LymT83_CD8Tgzmb", "T_CD8_c09-SLC4A10": "LymT84_CD8Tmait", "T_CD8_c10-MKI67-GZMK": "LymT_prolif", "T_CD8_c11-MKI67-FOS": "LymT_prolif",
       "T_CD8_c12-MKI67-TYROBP": "LymT_prolif", "T_gdT_c14-TRDV2": "LymTn2_gdT"}
WILK = {"CD14 Monocyte": "MyeMn1_CD14Mono", "CD16 Monocyte": "MyeMn2_CD16Mono", "PB": "LymBC3_plasmaB", "Platelet": "Other2_Platelet",
        "RBC": "Other3_RBC", "gd T": "LymTn2_gdT", "pDC": "MyeDC1_pDC", "Granulocyte": "MyeMn4_Neu"}
GUR = {"Mo": "MyeMn1_CD14Mono", "Mo_CD16": "MyeMn2_CD16Mono", "Treg": "LymT43_CD4Treg", "T_GD": "LymTn2_gdT", "Plasma": "LymBC3_plasmaB",
       "pDC": "MyeDC1_pDC", "Mast_CLC": "Other4_MastBaso"}
TEREKHOVA = {  # Terekhova L3_celltype -> marker-file type (L1-only / mixed groups are dropped)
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
D = {  # dataset: (file, label column, mapping (None = by suffix), tissue filter substring or None)
 "AIDA25": ("AIDA25/AIDA25.raw.h5ad", "annotL2", None, None), "CIMA26": ("CIMA26/CIMA26.raw.h5ad", "annotL2", None, None),
 "COMBAT22": ("COMBAT22/COMBAT22.raw.h5ad", "annotL2", None, None), "Farhadian22": ("Farhadian22/Farhadian22.raw.pbmc.h5ad", "annotL2", None, "PBMC"),
 "Gong25": ("Gong25/Gong25.fluVacY1.h5ad", "annotL2", None, None), "OneK1K": ("OneK1K/OneK1K.raw.h5ad", "annotL2", None, None),
 "Perez22": ("Perez22/Perez22.raw.h5ad", "annotL2", None, None), "Zhang23": ("Zhang23/Zhang23.raw.h5ad", "annotL2", None, None),
 "Stephenson22": ("Stephenson22/Stephenson22.raw.h5ad", "celltype.author", STEPH, None),
 "Ren21": ("Ren21/Ren21.raw.h5ad", "celltype.author", REN, "PBMC"),
 "Wilk21": ("Wilk21/Wilk21.raw.h5ad", "celltype.author", WILK, None), "Gur22": ("Gur22/Gur22.raw.h5ad", "celltype.author", GUR, None),
 # current datasets/ folder: Su20 with this pipeline's labels; Terekhova23 with author labels from its metadata CSV
 "Su20": ("/home/ouyangjfc/home/yylim/datasets/pbmc/Su20/annot/Su20.annot.h5ad", "annotL2", "identity", None),
 "Terekhova23": ("/home/ouyangjfc/home/yylim/datasets/pbmc/Terekhova23/rawData/pbmc_gex_raw_with_var_obs.h5ad",
                 ("/home/ouyangjfc/home/yylim/datasets/pbmc/Terekhova23/rawData/Terekhova23.metadata.full.csv", "barcode", "L3_celltype"),
                 TEREKHOVA, None)}
HEALTHY = {  # dataset: (obs column, values that mean healthy); vaccine studies: pre-vaccination day only
 "COMBAT22": ("disease", {"Healthy"}), "Farhadian22": ("disease", {"Healthy"}), "Perez22": ("disease", {"Healthy"}),
 "Stephenson22": ("disease", {"Healthy"}), "Ren21": ("disease", {"control"}), "Wilk21": ("disease", {"Healthy"}),
 "Gur22": ("disease", {"Control"}), "Gong25": ("timepoint", {"Day0"}), "Zhang23": ("timepoint", {"Day0"}),
 "AIDA25": ("disease", {"Healthy"}), "CIMA26": ("disease", {"Healthy"}), "OneK1K": ("disease", {"Healthy"}),
 "Su20": ("disease", {"Healthy"}), "Terekhova23": (None, None)}   # Terekhova23: all donors healthy
def col(o, c):
    g = o[c]
    if isinstance(g, h5py.Group): return pd.Categorical.from_codes(g["codes"][:], g["categories"].asstr()[:]).astype(str)
    return g.asstr()[:] if g.dtype.kind in "OS" else g[:].astype(str)

ALIAS = {"LymT_prolif": "LymTn3_prolifT", "LymNK_prolif": "LymNK5_prolifNK", "LymBC_intB": "LymBC4_intB"}
D = dict(D)
D["Terekhova23"] = ("/home/ouyangjfc/home/yylim/datasets/pbmc/Terekhova23/Terekhova23.raw.h5ad",) + D["Terekhova23"][1:]   # copy with UMAP/PCA
SKIP = {"Gur22", "Ren21"}                      # no UMAP / PCA stored

def labels(name, state):
    f, lc, mp, tis = D[name]; h = h5py.File(f if f.startswith("/") else B + f, "r"); o = h["obs"]
    if isinstance(lc, tuple):
        csv, bc, lcol = lc
        raw = pd.read_csv(csv, usecols=[bc, lcol]).set_index(bc)[lcol].reindex(col(o, o.attrs.get("_index", "_index"))).astype(str).values
    else:
        raw = col(o, lc)
    lab = (pd.Series(raw) if mp == "identity" else pd.Series(raw).map(mp) if mp is not None else pd.Series(raw).map(from_suffix)).astype(object)
    lab[lab.astype(str).str.endswith(("_otherL1", "_mixed")) | lab.isin(["lowQual", "LowQual", "doublet", "nan"])] = np.nan
    if tis is not None: lab[~pd.Series(col(o, "tissue")).str.contains(tis).values] = np.nan
    lab = lab.replace(ALIAS)                        # older data names -> current panel names
    hc, hv = HEALTHY[name]
    if hc is not None: lab[~pd.Series(col(o, hc)).isin(hv).values] = np.nan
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
    for state, names in [("healthy", [n for n in D if n not in SKIP])]:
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
