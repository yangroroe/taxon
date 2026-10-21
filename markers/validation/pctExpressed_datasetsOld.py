"""% of cells expressing each marker gene per cell type, for the PBMC datasets in datasets_old (read-only).
Healthy donors only (HEALTHY below). Labels: annotL2 from the earlier pipeline (names normalised to the current marker file) or author labels mapped to it.
Writes markers/validation/pctExpressed/<dataset>.pctExpressed.csv. Usage: python pctExpressed_datasetsOld.py [dataset ...]"""
import os, sys, time, numpy as np, pandas as pd, h5py
B = "/home/ouyangjfc/home/yylim/datasets_old/pbmc/"; M = "/home/ouyangjfc/home/yylim/datasets/pipeline/markers/"; V = M + "validation/"
MIN_CELLS = 50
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
D = {  # dataset: (file, label column, mapping (None = by suffix), tissue filter substring or None)
 "AIDA25": ("AIDA25/AIDA25.raw.h5ad", "annotL2", None, None), "CIMA26": ("CIMA26/CIMA26.raw.h5ad", "annotL2", None, None),
 "COMBAT22": ("COMBAT22/COMBAT22.raw.h5ad", "annotL2", None, None), "Farhadian22": ("Farhadian22/Farhadian22.raw.pbmc.h5ad", "annotL2", None, "PBMC"),
 "Gong25": ("Gong25/Gong25.fluVacY1.h5ad", "annotL2", None, None), "OneK1K": ("OneK1K/OneK1K.raw.h5ad", "annotL2", None, None),
 "Perez22": ("Perez22/Perez22.raw.h5ad", "annotL2", None, None), "Zhang23": ("Zhang23/Zhang23.raw.h5ad", "annotL2", None, None),
 "Stephenson22": ("Stephenson22/Stephenson22.raw.h5ad", "celltype.author", STEPH, None),
 "Ren21": ("Ren21/Ren21.raw.h5ad", "celltype.author", REN, "PBMC"),
 "Wilk21": ("Wilk21/Wilk21.raw.h5ad", "celltype.author", WILK, None), "Gur22": ("Gur22/Gur22.raw.h5ad", "celltype.author", GUR, None)}
HEALTHY = {  # dataset: (obs column, values that mean healthy); vaccine studies: pre-vaccination day only
 "COMBAT22": ("disease", {"Healthy"}), "Farhadian22": ("disease", {"Healthy"}), "Perez22": ("disease", {"Healthy"}),
 "Stephenson22": ("disease", {"Healthy"}), "Ren21": ("disease", {"control"}), "Wilk21": ("disease", {"Healthy"}),
 "Gur22": ("disease", {"Control"}), "Gong25": ("timepoint", {"Day0"}), "Zhang23": ("timepoint", {"Day0"}),
 "AIDA25": ("disease", {"Healthy"}), "CIMA26": ("disease", {"Healthy"}), "OneK1K": ("disease", {"Healthy"})}
lit = pd.read_csv(M + "pbmcMarkers_literature.csv"); cur = pd.read_csv(M + "pbmcMarkers.csv"); cur = cur[cur.Type != "qc"]
GENES = sorted(set(lit.Gene) | set(cur.Gene))
def col(o, c):
    g = o[c]
    if isinstance(g, h5py.Group): return pd.Categorical.from_codes(g["codes"][:], g["categories"].asstr()[:]).astype(str)
    return g.asstr()[:] if g.dtype.kind in "OS" else g[:].astype(str)
def run(name):
    t0 = time.time(); f, lc, mp, tis = D[name]; h = h5py.File(B + f, "r"); o = h["obs"]
    raw = col(o, lc)
    lab = pd.Series(raw).map(mp) if mp is not None else pd.Series(raw).map(from_suffix)
    if tis is not None: lab[~pd.Series(col(o, "tissue")).str.contains(tis).values] = np.nan
    hc, hv = HEALTHY[name]; lab[~pd.Series(col(o, hc)).isin(hv).values] = np.nan
    var = pd.Index(col(h["var"], h["var"].attrs.get("_index", "_index")))   # index may be stored as a categorical
    genes = [g for g in GENES if g in var]; gi = var.get_indexer(genes)
    types = sorted(lab.dropna().unique()); ti = pd.Index(types).get_indexer(lab.fillna("__").values)   # -1 = unlabelled
    keep = ti >= 0; n = np.bincount(ti[keep], minlength=len(types)).astype(float)
    det = np.zeros((len(types), len(genes)))
    X = h["X"]
    # Wilk21 stores raw counts in layers/matrix (X may be normalised); prefer it when present
    if "layers" in h and "matrix" in h["layers"]: X = h["layers"]["matrix"]
    enc = dict(X.attrs).get("encoding-type", "dense") if isinstance(X, h5py.Group) else "dense"
    if enc == "csc_matrix":
        ip = X["indptr"][:]
        for k, j in enumerate(gi):
            r = X["indices"][ip[j]:ip[j + 1]]; v = X["data"][ip[j]:ip[j + 1]]
            r = r[v > 0]; t = ti[r]; det[:, k] = np.bincount(t[t >= 0], minlength=len(types))
    else:
        nrow = len(raw); step = 200000; cm = np.full(len(var), -1); cm[gi] = np.arange(len(genes))
        for s in range(0, nrow, step):
            e = min(s + step, nrow)
            if enc == "csr_matrix":
                ip = X["indptr"][s:e + 1]; ind = X["indices"][ip[0]:ip[-1]]; dat = X["data"][ip[0]:ip[-1]]
                rid = np.repeat(np.arange(e - s), np.diff(ip))
            else:
                blk = X[s:e, :][:, gi]; rid, cc = np.nonzero(blk); ind = gi[cc]; dat = blk[rid, cc]
            m = (cm[ind] >= 0) & (dat > 0); t = ti[s:e][rid[m]]; c = cm[ind[m]]; ok = t >= 0
            np.add.at(det, (t[ok], c[ok]), 1)
    P = pd.DataFrame(det / n[:, None] * 100, index=types, columns=genes)
    out = P.stack().rename("pct_expr").reset_index(); out.columns = ["Celltype", "Gene", "pct_expr"]
    out["n_cells"] = out.Celltype.map(dict(zip(types, n.astype(int))))
    out["donors"] = f"healthy ({hc} in {sorted(hv)})"
    out["label_source"] = "pipeline annotL2 (earlier run)" if mp is None else "author labels (mapped)"
    out = out[out.n_cells >= MIN_CELLS].round({"pct_expr": 1})
    out.to_csv(V + f"pctExpressed/{name}.pctExpressed.csv", index=False)
    print(f"{name}: {int(keep.sum()):,} labelled cells, {out.Celltype.nunique()} types, {len(genes)} genes, {time.time()-t0:.0f}s", flush=True)
for name in (sys.argv[1:] or D):
    try: run(name)
    except Exception as ex: print(f"{name}: FAILED {type(ex).__name__}: {ex}", flush=True)
