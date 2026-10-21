"""Draft markers/pbmcMarkers_v2.csv from the literature list + measured detection in 14 healthy PBMC datasets.
pct_expected = median % of cells expressing the gene in that cell type across datasets; pct_range = min-max."""
import glob, os, pandas as pd
M = "/home/ouyangjfc/home/yylim/datasets/pipeline/markers/"; V = M + "validation/"
fr = []
for f in glob.glob(V + "pctExpressed/*.pctExpressed.csv"):
    d = pd.read_csv(f); d["ds"] = os.path.basename(f).split(".")[0]; fr.append(d)
A = pd.concat(fr); G = A.groupby(["Celltype", "Gene"]).pct_expr
MED, MIN, MAX, NDS = G.median(), G.min(), G.max(), G.size()
ALIAS = {"LymBC4_intB": "LymBC_intB", "LymNK5_prolifNK": "LymNK_prolif", "LymTn3_prolifT": "LymT_prolif"}   # names in the data files
LIN = {"LymBC": "CD19 MS4A1 CD79A CD79B", "LymNK": "KLRF1 KLRD1", "LymT4": "CD3D CD3E CD4", "LymT8": "CD3D CD3E CD8A CD8B", "LymTn": "CD3D CD3E"}
# Celltype: (L1, positive markers, negatives, lineage genes override (None = L1 default, "" = none), note)
T = {
 "LymBC1_naiveB": ("LymBC", "TCL1A IL4R FCER2 IGHD YBX3", "CD27 TNFRSF13B AIM2 CD3D CD14", None, ""),
 "LymBC2_memB": ("LymBC", "CD27 TNFRSF13B AIM2 COCH TEX9", "TCL1A IGHD CD3D CD14", None, "memory genes are lowly detected (~15-45%); call by enrichment over naive B"),
 "LymBC3_plasmaB": ("LymBC", "MZB1 JCHAIN TNFRSF17 DERL3 TXNDC5 PRDM1 XBP1", "CD3D CD14", "CD79A", "MS4A1 is often kept by plasmablasts: not a negative"),
 "LymBC4_intB": ("LymBC", "TNFRSF13B AIM2 RALGPS2 BANK1 LINC01857 IGHM IGHD", "CD3D CD14", None, "new: between naive and memory B (keeps IGHM/IGHD, gains TNFRSF13B/AIM2, lower TCL1A); not measured yet"),
 "LymNK1_CD56NK": ("LymNK", "NCAM1 XCL1 XCL2 KLRC1 GZMK SELL", "FCGR3A FGFBP2 CD3D", None, "CD3E transcript is common in CD56bright NK: use CD3D as the T negative"),
 "LymNK2_CD16NK": ("LymNK", "FCGR3A FGFBP2 SPON2 PRF1 GZMB", "XCL1 SPINK2 CD3D", None, ""),
 "LymNK3_AdapNK": ("LymNK", "KLRC2 GZMH", "FCER1G KLRC1 ZBTB16", None, "CMV+ donors only; adaptive NK lose FCER1G and ZBTB16"),
 "LymNK4_ILC": ("LymNK", "KIT IL7R TNFRSF4 TNFRSF18 IL2RA IL1R1 KLRB1", "CD3D FCGR3A", "", "blood ILCs are KLRF1-low: no NK lineage genes"),
 "LymNK5_prolifNK": ("LymNK", "MKI67 TYMS PCLAF STMN1 TOP2A", "CD3D", None, "new: proliferating NK"),
 "LymT41_CD4Tnaive": ("LymT4", "CCR7 SELL TCF7 LEF1 FHIT", "CD8A CD8B GZMK GZMB CCL5 KLRB1", None, "CD4 is detected in only ~20-30% of CD4 T cells"),
 "LymT42_CD4Tem": ("LymT4", "IL7R LTB AQP3 CD40LG KLRB1 GZMK", "CD8A CD8B GZMB FOXP3", None, "covers TCM + TEM; separated from naive by lower CCR7/SELL plus memory genes, a continuum"),
 "LymT43_CD4Treg": ("LymT4", "FOXP3 IL2RA CTLA4 RTKN2 TIGIT IKZF2 FCRL3", "CD8A CD8B GZMB GZMK CCL5", None, "each gene ~15-35%: call on several enriched together; naive Tregs may sit inside CD4 naive"),
 "LymT44_CD4Tcyto": ("LymT4", "GZMH FGFBP2 GNLY NKG7 CST7 GZMA CCL5", "CD8A CD8B CCR7", None, ""),
 "LymT81_CD8Tnaive": ("LymT8", "CCR7 LEF1 SELL TCF7 LINC02446 LRRN3 S100B", "CD4 GZMK GZMB CCL5 GZMH", None, ""),
 "LymT82_CD8Tgzmk": ("LymT8", "GZMK CCL5 DUSP2 LYAR ANXA1", "CD4 FGFBP2 CX3CR1", None, "continuum between naive and GZMB+: genes are only modestly enriched"),
 "LymT83_CD8Tgzmb": ("LymT8", "GZMB GZMH FGFBP2 PRF1 CX3CR1 ZNF683 GNLY", "CD4 CCR7", None, ""),
 "LymT84_CD8Tmait": ("LymT8", "SLC4A10 TRAV1-2 KLRB1 ZBTB16 NCR3 CEBPD RORC", "CD4 CCR7", "CD3D CD3E", "CD8A/CD8B optional: part of MAIT cells are CD8-negative"),
 "LymTn1_dnT": ("LymTn", "FXYD2 MYB CAV1 PTPN3 NUCB2 GPR183", "CD4 CD8A TRDC", None, ""),
 "LymTn2_gdT": ("LymTn", "TRDC TRGC1 TRGC2 TRDV2 TRGV9 KLRC1", "CD4 CD8B SLC4A10", None, ""),
 "LymTn3_prolifT": ("LymTn", "MKI67 TYMS PCLAF TK1 NUSAP1 TOP2A", "KLRF1", None, "new: proliferating T; CD4 vs CD8 from CD4/CD8B"),
 "MyeDC1_pDC": ("MyeDC", "LILRA4 IL3RA CLEC4C SPIB IRF4 TCF4 IRF7", "CD14 CD1C AXL SIGLEC6", "", ""),
 "MyeDC2_cDC2": ("MyeDC", "CD1C FCER1A CLEC10A FCGR2B ENHO", "LILRA4 CLEC9A", "", "CD14 is not a negative: CD14+ DC3 sit within cDC2"),
 "MyeDC3_cDC1": ("MyeDC", "CLEC9A XCR1 CADM1 CLNK IDO1 C1orf54 BATF3", "CD1C FCER1A CD14", "", "rare (~1-5% of DCs)"),
 "MyeDC4_ASDC": ("MyeDC", "AXL SIGLEC6 PPP1R14A CD22 SCT", "CD14", "", "new: AXL+SIGLEC6+ DC; shares LILRA4/IL3RA with pDC; not measured yet"),
 "MyeMn1_CD14Mono": ("MyeMn", "CD14 LYZ S100A8 S100A9 S100A12 VCAN FCN1", "FCGR3A CDKN1C", "", ""),
 "MyeMn2_CD16Mono": ("MyeMn", "FCGR3A CDKN1C LST1 MS4A7 HES4 TCF7L2", "S100A12", "", "CD14 is a weak negative: intermediate monocytes are CD14+CD16+"),
 "MyeMn3_Macro": ("MyeMn", "C1QA C1QB C1QC", "", "", "in PBMC usually C1Q+ CD16 monocytes; measured in 1 dataset"),
 "MyeMn4_Neu": ("MyeMn", "CSF3R FCGR3B CXCR2 CMTM2 CEACAM8 LTF MPO", "CD14 HLA-DRA", "", "low-density neutrophils / precursors; measured in 1 dataset"),
 "Other1_HSPC": ("Other", "CD34 SPINK2 PRSS57 CYTL1 SMIM24 EGFL7", "", "", ""),
 "Other2_Platelet": ("Other", "PPBP PF4 GNG11 TUBB1 GP9 NRGN", "", "", ""),
 "Other3_RBC": ("Other", "HBB HBA1 ALAS2 AHSP HBM CA1", "", "", ""),
 "Other4_MastBaso": ("Other", "CPA3 MS4A2 HDC GATA2 CLC KIT TPSAB1", "CD3E CD14 CD1C", "", "new: basophils (CLC, HDC) and CD34+ mast-cell progenitors (KIT, TPSAB1); rare; not measured yet"),
}
QC = [("proliferation", "MKI67"), ("proliferation", "TOP2A"), ("quality", "MALAT1"), ("quality", "NEAT1"), ("quality", "MT-CO2")]
rows = []
def stat(ct, g):
    k = (ALIAS.get(ct, ct), g)
    if k not in MED.index: return "", "", 0
    a, b = MIN[k], MAX[k]
    return round(MED[k]), (f"{a:.0f}" if round(a) == round(b) else f"{a:.0f}-{b:.0f}"), int(NDS[k])
for ct, (l1, pos, neg, lin, note) in T.items():
    lin = LIN.get(l1, "") if lin is None else lin
    for typ, d, genes in [("lineage", "pos", lin), ("marker", "pos", pos), ("negative", "neg", neg)]:
        for i, g in enumerate(genes.split()):
            e, r, n = stat(ct, g)
            rows.append(dict(Celltype=ct, L1=l1, L2=ct.split("_", 1)[1], Type=typ, Dir=d, Gene=g, pct_expected=e, pct_range=r,
                             n_datasets=n, Note=note if (typ == "marker" and i == 0) else ""))
for l2, g in QC:
    rows.append(dict(Celltype="QC_genes", L1="Other", L2=l2, Type="qc", Dir="pos", Gene=g, pct_expected="", pct_range="", n_datasets=0, Note=""))
v2 = pd.DataFrame(rows)
assert not v2.duplicated(["Celltype", "Gene", "Dir"]).any(), v2[v2.duplicated(["Celltype", "Gene", "Dir"], keep=False)]
old = pd.read_csv(M + "pbmcMarkers.csv")
v2.to_csv(M + "pbmcMarkers_v2.csv", index=False)
print(f"v2: {v2.Celltype.nunique()-1} cell types, {len(v2)} rows ({(v2.Dir=='pos').sum()} pos, {(v2.Dir=='neg').sum()} neg); "
      f"old: {old.Celltype.nunique()-1} types, {len(old)} rows")
print("panel genes (dotplot):", sum(len(dict.fromkeys(g.Gene)) for _, g in v2[v2.Dir == 'pos'].groupby('L1')), "vs old",
      sum(len(dict.fromkeys(g.Gene)) for _, g in old[old.Dir == 'pos'].groupby('L1')))
print("rows without measured %:", int((v2.pct_expected == "").sum()), "| low expected (<20%) positives:",
      v2[(v2.Dir == "pos") & (v2.pct_expected != "") & (pd.to_numeric(v2.pct_expected, errors="coerce") < 20)][["Celltype", "Gene", "pct_expected"]].values.tolist())
