"""Range of % cells expressing each marker gene in its cell type across datasets (healthy donors only).
Inputs: validation/pctExpressed/<ds>.pctExpressed.csv (one per dataset).
Output: markers/validation/pctExpressed_range.csv."""
import glob, os, numpy as np, pandas as pd
M = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"; V = M + "validation/"
lit = pd.read_csv(M + "pbmcMarkers_literature.csv")[["Celltype", "L1", "Type", "Dir", "Gene", "n_papers"]]
cur = pd.read_csv(M + "pbmcMarkers.csv"); cur = cur[cur.Type != "qc"][["Celltype", "L1", "Type", "Dir", "Gene"]]
rows = lit.merge(cur, on=["Celltype", "Dir", "Gene"], how="outer", suffixes=("", "_c"), indicator=True)
for c in ["L1", "Type"]: rows[c] = rows[c].fillna(rows[c + "_c"])
rows["In_current"] = np.where(rows._merge != "left_only", "yes", "no")
rows = rows.drop(columns=["L1_c", "Type_c", "_merge"])
ds = []
for f in sorted(glob.glob(V + "pctExpressed/*.pctExpressed.csv")):         # one file per dataset
    d = os.path.basename(f).split(".")[0]; v = pd.read_csv(f)
    rows = rows.merge(v[["Celltype", "Gene", "pct_expr"]].rename(columns={"pct_expr": f"pct_{d}"}), on=["Celltype", "Gene"], how="left")
    ds.append(d)
pc = [f"pct_{d}" for d in ds]
rows["n_datasets"] = rows[pc].notna().sum(axis=1)
rows["pct_min"] = rows[pc].min(axis=1).round(0); rows["pct_median"] = rows[pc].median(axis=1).round(0); rows["pct_max"] = rows[pc].max(axis=1).round(0)
rows["pct_range"] = [("" if np.isnan(a) else (f"{a:.0f}%" if a == b else f"{a:.0f}-{b:.0f}%")) for a, b in zip(rows.pct_min, rows.pct_max)]
order = list(dict.fromkeys(lit.Celltype)) + sorted(set(rows.Celltype) - set(lit.Celltype))
rows["_o"] = rows.Celltype.map({c: i for i, c in enumerate(order)}); rows["_t"] = rows.Type.map({"lineage": 0, "marker": 1, "negative": 2})
rows = rows.sort_values(["_o", "_t", "pct_max"], ascending=[True, True, False]).drop(columns=["_o", "_t"])
cols = ["Celltype", "L1", "Type", "Dir", "Gene", "pct_range", "pct_min", "pct_median", "pct_max", "n_datasets"] + pc + ["n_papers", "In_current"]
rows[cols].to_csv(V + "pctExpressed_range.csv", index=False)
print(len(rows), "rows; datasets:", ds, "| rows with data:", int((rows.n_datasets > 0).sum()), "| in both:", int((rows.n_datasets == len(ds)).sum()))
for ct, d in rows[(rows.Dir == "pos") & (rows.n_datasets > 0)].groupby("Celltype", sort=False):
    top = d[d.Type != "lineage"].sort_values("pct_median", ascending=False).head(6)
    print(f"{ct} [{int(d.n_datasets.max())} ds]: " + ", ".join(f"{r.Gene} {r.pct_median:.0f} ({r.pct_range})" for r in top.itertuples()))
