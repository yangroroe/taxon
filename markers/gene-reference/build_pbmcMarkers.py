"""Build markers/pbmcMarkers.csv (the PBMC panel): the cell types and genes below, with evidence from the % of cells
expressing each gene per cell type in the healthy donors of the labelled PBMC datasets (gene-reference/pctExpressed/).
pct_expected = median % in its own cell type; pct_range = min-max across datasets; pct_rival = median % in the closest
competing type (rival_type); check = good / enriched only / low detection (positives), good / weak (negatives).
lit_n_papers / lit_top_dois: Europe PMC papers naming the gene with the cell type and "marker" (gene-reference/literature_hits.py)."""
import glob, os, numpy as np, pandas as pd
M = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"
T, B, NK = "CD3D CD3E", "CD19 CD79A", "KLRD1 KLRF1"
PROLIF = "MKI67 TOP2A STMN1 TYMS"
V = {
 "LymBC1_naiveB":    ("LymBC", "naiveB", B, "IL4R TCL1A", "", ""),
 "LymBC2_memB":      ("LymBC", "memB", B, "CD27 TNFRSF13B", "", "memory genes are lowly detected (~30-40%); call by enrichment over naive B; plasma B separate by MZB1/TNFRSF17"),
 "LymBC3_plasmaB":   ("LymBC", "plasmaB", "MZB1", "TNFRSF13B TNFRSF17", "", "MZB1 is also high in pDC: check LILRA4/IL3RA are low"),
 "LymNK1_CD56NK":    ("LymNK", "CD56NK", NK, "NCAM1 XCL1 XCL2 GZMK KLRC1", "", "FCGR3A is low but present (~20%): not a negative"),
 "LymNK2_CD16NK":    ("LymNK", "CD16NK", NK, "FCGR3A SPON2 FGFBP2", "GZMK", ""),
 "LymNK3_AdapNK":    ("LymNK", "AdapNK", NK, "KLRC2", "", "CMV+ donors only; KLRC2 only modestly enriched (4 datasets); adaptive NK also lose FCER1G"),
 "LymNK4_ILC":       ("LymNK", "ILC", "", "IL7R KIT TNFRSF4", "FCGR3A", "rare; blood ILCs are KLRF1/KLRD1-low (no NK lineage genes); KIT detected in ~25%"),
 "LymNK5_prolifNK":  ("LymNK", "prolifNK", NK, PROLIF, "CD3D", "proliferating NK"),
 "LymT41_CD4Tnaive": ("LymT4", "CD4Tnaive", T + " CD4", "CCR7 SELL LEF1", "CD8A CD8B GZMK CCL5", "CD4 transcript is detected in only ~25-30% of CD4 T cells"),
 "LymT42_CD4Tem":    ("LymT4", "CD4Tem", T + " CD4", "IL7R KLRB1 AQP3", "CD8A CD8B", "no single specific gene (continuum with naive): call by IL7R/KLRB1 with lower CCR7/SELL/LEF1 than naive CD4"),
 "LymT43_CD4Treg":   ("LymT4", "CD4Treg", T + " CD4", "FOXP3 IL2RA RTKN2", "CD8A CD8B", "each gene ~25-45%: call on several enriched together"),
 "LymT44_CD4Tcyto":  ("LymT4", "CD4Tcyto", T + " CD4", "GZMB GZMH NKG7 GNLY FGFBP2", "CD8A CD8B", ""),
 "LymT81_CD8Tnaive": ("LymT8", "CD8Tnaive", "CD3D CD8A CD8B", "CCR7 SELL LEF1 LINC02446", "CD4 GZMK", ""),
 "LymT82_CD8Tgzmk":  ("LymT8", "CD8Tgzmk", "CD3D CD8A CD8B", "GZMK", "CD4 SLC4A10", "GZMK is also high in MAIT: separate by SLC4A10/KLRB1 low and FGFBP2 low"),
 "LymT83_CD8Tgzmb":  ("LymT8", "CD8Tgzmb", "CD3D CD8A CD8B", "GZMB GZMH FGFBP2 GNLY", "CD4 CCR7", ""),
 "LymT84_CD8Tmait":  ("LymT8", "CD8Tmait", "CD3D CD8A", "SLC4A10 TRAV1-2 KLRB1", "CD4 CCR7", "CD8B is low in MAIT (~20%): not a lineage gene"),
 "LymTn1_dnT":       ("LymTn", "dnT", "CD3D", "FXYD2 NUCB2", "CD4 TRDC", "rare, label quality varies (7 datasets); FXYD2 ~20%"),
 "LymTn2_gdT":       ("LymTn", "gdT", "CD3D", "TRDV2 TRGV9 TRDC", "CD4 SLC4A10", "TRDC catches all gd T; TRDV2/TRGV9 only the Vd2 subset"),
 "LymTn3_prolifT":   ("LymTn", "prolifT", "CD3D", PROLIF, "KLRF1", "proliferating T; CD4 vs CD8 from CD4/CD8B"),
 "MyeDC1_pDC":       ("MyeDC", "pDC", "", "IL3RA IRF7 LILRA4 CLEC4C SCT", "CD1C CD14", "JCHAIN/MZB1/GZMB are high in pDC too (overlap with plasma B)"),
 "MyeDC2_cDC2":      ("MyeDC", "cDC2", "", "CD1C CLEC10A FCER1A", "LILRA4 CLEC9A", "CD14 is not a negative: CD14+ DC3 sit within cDC2"),
 "MyeDC3_cDC1":      ("MyeDC", "cDC1", "", "CLEC9A XCR1 CADM1 IDO1 CLNK", "CD1C CD14", "rare (~1-5% of DCs); 4 datasets"),
 "MyeDC4_ASDC":      ("MyeDC", "ASDC", "", "AXL SIGLEC6 PPP1R14A CD22 SCT", "CD14", "AXL+SIGLEC6+ DC; shares LILRA4/IL3RA/SCT with pDC but lacks MZB1/JCHAIN; not labelled in the validation datasets"),
 "MyeMn1_CD14Mono":  ("MyeMn", "CD14Mono", "CD68", "CD14 S100A8 VCAN S100A12", "CDKN1C", ""),
 "MyeMn2_CD16Mono":  ("MyeMn", "CD16Mono", "CD68", "FCGR3A LST1 CDKN1C MS4A7 HES4", "S100A12", "CD14 is a weak negative: intermediate monocytes are CD14+CD16+"),
 "MyeMn3_Macro":     ("MyeMn", "Macro", "CD68", "C1QA C1QB", "", "rare in PBMC (C1Q+ monocytes); measured in 1 dataset"),
 "MyeMn4_Neu":       ("MyeMn", "Neu", "", "CSF3R FCGR3B", "", "not a PBMC type (density-gradient contamination / low-density granulocytes); measured in 1 dataset"),
 "Other1_HSPC":      ("Other", "HSPC", "", "CD34 SPINK2 PRSS57 CYTL1", "CD3D CD14", ""),
 "Other2_Platelet":  ("Other", "Platelet", "", "PF4 PPBP TUBB1 GP9", "", ""),
 "Other3_RBC":       ("Other", "RBC", "", "HBB HBA1 ALAS2", "", ""),
}
QC = ("Other", "quality", "MALAT1 NEAT1 MT-CO2", "quality genes: high in a cluster with low nGene / high pctMT points to lowQual")
DATA_NAMES = {"LymNK_prolif": "LymNK5_prolifNK", "LymT_prolif": "LymTn3_prolifT"}

d = pd.concat([pd.read_csv(f).assign(ds=os.path.basename(f).split(".")[0]) for f in glob.glob(M + "gene-reference/pctExpressed/*.pctExpressed.csv")])
d["Celltype"] = d["Celltype"].replace(DATA_NAMES)
P = d.pivot_table(index=["ds", "Gene"], columns="Celltype", values="pct_expr", aggfunc="max")
L1 = {c: V[c][0] if c in V else c.split("_")[0] for c in P.columns}
FAM = {"LymT4": "T", "LymT8": "T", "LymTn": "T", "LymNK": "NK", "LymBC": "B", "MyeDC": "My", "MyeMn": "My"}
fam = {c: FAM.get(L1[c], c) for c in P.columns}
PROLIF_TYPES = set(DATA_NAMES.values())

def score(ct, gene, typ, dirn):
    if ct not in P.columns or gene not in P.index.get_level_values(1):
        return None
    g = P.xs(gene, level="Gene")
    if dirn == "neg":
        comp = [c for c in P.columns if c != ct]
    elif typ == "lineage":
        comp = [c for c in P.columns if fam[c] != fam[ct] and c not in PROLIF_TYPES]
    else:
        comp = [c for c in P.columns if c != ct and L1[c] == L1[ct]] or [c for c in P.columns if c != ct and fam[c] == fam[ct]]
    rows = g[g[ct].notna()]
    if not len(rows) or not comp:
        return None
    return rows[ct], rows[comp].max(axis=1).median(), rows[comp].median().idxmax()

out = []
for ct, (l1, l2, lin, mk, neg, note) in V.items():
    for typ, dirn, genes in [("lineage", "pos", lin), ("marker", "pos", mk), ("negative", "neg", neg)]:
        for gene in genes.split():
            s = score(ct, gene, typ, dirn)
            row = dict(Celltype=ct, L1=l1, L2=l2, Type=typ, Dir=dirn, Gene=gene, pct_expected="", pct_range="", n_datasets=0,
                       pct_rival="", rival_type="", check="not measured", Note=note)
            if s is not None:
                t, r, rt = s
                med = t.median()
                if dirn == "neg":
                    chk = "good" if med < 10 and r >= 40 else "weak"
                else:
                    chk = "good" if med >= 25 and med - r >= (30 if typ == "lineage" else 15) else ("low detection" if med < 25 else "enriched only")
                row.update(pct_expected=round(med, 1), pct_range=f"{t.min():.0f}-{t.max():.0f}%", n_datasets=len(t),
                           pct_rival=round(r, 1), rival_type=rt, check=chk)
            out.append(row)
for gene in QC[2].split():
    out.append(dict(Celltype="QC_genes", L1=QC[0], L2=QC[1], Type="qc", Dir="pos", Gene=gene, pct_expected="", pct_range="",
                    n_datasets=0, pct_rival="", rival_type="", check="", Note=QC[3]))
mk = pd.DataFrame(out)
lit = M + "gene-reference/literature_hits.csv"
if os.path.exists(lit):
    lh = pd.read_csv(lit)[["Celltype", "Gene", "lit_n_papers", "lit_top_dois"]]
    mk = mk.merge(lh, on=["Celltype", "Gene"], how="left")
    mk.loc[mk.Dir != "pos", ["lit_n_papers", "lit_top_dois"]] = None
    mk["lit_n_papers"] = mk["lit_n_papers"].astype("Int64")
mk.to_csv(M + "pbmcMarkers.csv", index=False)
print(f"pbmcMarkers.csv: {mk[mk.Type != 'qc'].Celltype.nunique()} cell types, {len(mk)} rows, {mk.Gene.nunique()} genes")
print(mk[mk.Type != "qc"].groupby(["Dir", "check"]).size().to_string())
