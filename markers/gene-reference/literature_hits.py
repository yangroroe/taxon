"""Literature support for every positive marker in markers/pbmcMarkers.csv: Europe PMC (PubMed + bioRxiv/medRxiv) papers
whose title/abstract name the gene together with the cell type and the word marker. Writes gene-reference/literature_hits.csv
(Celltype, Gene, lit_n_papers, lit_top_dois, lit_top_titles, query), which build_pbmcMarkers.py merges into the marker file.
Usage: python literature_hits.py   (needs internet; about 1 query per second)"""
import json, os, time, urllib.parse, urllib.request
import pandas as pd
M = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"
API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
TERMS = {
 "LymBC1_naiveB": '"naive B cell" OR "naive B cells"', "LymBC2_memB": '"memory B cell" OR "memory B cells"',
 "LymBC3_plasmaB": 'plasmablast OR plasmablasts OR "plasma cell" OR "plasma cells"', "LymBC4_intB": '"intermediate B cell" OR "intermediate B cells"',
 "LymNK1_CD56NK": 'CD56bright OR "CD56 bright" OR "CD56(bright)"', "LymNK2_CD16NK": 'CD56dim OR "CD56 dim" OR "CD16+ NK"',
 "LymNK3_AdapNK": '"adaptive NK"', "LymNK4_ILC": '"innate lymphoid cell" OR "innate lymphoid cells"', "LymNK5_prolifNK": '"proliferating NK"',
 "LymT41_CD4Tnaive": '"naive CD4"', "LymT42_CD4Tem": '"memory CD4" OR "CD4 effector memory" OR "CD4+ effector memory"',
 "LymT43_CD4Treg": '"regulatory T cell" OR "regulatory T cells" OR Treg OR Tregs', "LymT44_CD4Tcyto": '"cytotoxic CD4"',
 "LymT81_CD8Tnaive": '"naive CD8"', "LymT82_CD8Tgzmk": '"GZMK+ CD8" OR "effector memory CD8" OR "CD8 effector memory"',
 "LymT83_CD8Tgzmb": '"cytotoxic CD8" OR "effector CD8" OR "CD8 TEMRA" OR "CD8+ TEMRA"', "LymT84_CD8Tmait": 'MAIT OR "mucosal-associated invariant T"',
 "LymTn1_dnT": '"double-negative T" OR "double negative T"', "LymTn2_gdT": '"gamma delta T" OR "γδ T" OR "gammadelta T"', "LymTn3_prolifT": '"proliferating T"',
 "MyeDC1_pDC": '"plasmacytoid dendritic" OR pDC OR pDCs', "MyeDC2_cDC2": 'cDC2 OR "CD1c+ dendritic"', "MyeDC3_cDC1": 'cDC1 OR "CD141+ dendritic"',
 "MyeDC4_ASDC": 'ASDC OR "AXL+ SIGLEC6+" OR "AS DC"', "MyeMn1_CD14Mono": '"classical monocyte" OR "classical monocytes" OR "CD14+ monocyte" OR "CD14+ monocytes"',
 "MyeMn2_CD16Mono": '"non-classical monocyte" OR "nonclassical monocyte" OR "non-classical monocytes" OR "CD16+ monocyte" OR "CD16+ monocytes"',
 "MyeMn3_Macro": 'macrophage OR macrophages', "MyeMn4_Neu": 'neutrophil OR neutrophils',
 "Other1_HSPC": '"hematopoietic stem" OR "haematopoietic stem" OR HSPC OR HSPCs', "Other2_Platelet": 'platelet OR platelets OR megakaryocyte',
 "Other3_RBC": 'erythrocyte OR erythrocytes OR erythroid',
}

def search(q, size=2):
    url = API + "?" + urllib.parse.urlencode({"query": q, "format": "json", "resultType": "lite", "pageSize": size, "sort": "CITED desc"})
    for i in range(4):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                j = json.load(r)
            return j.get("hitCount", 0), j.get("resultList", {}).get("result", [])
        except Exception:
            if i == 3: raise
            time.sleep(3)

mk = pd.read_csv(M + "pbmcMarkers.csv")
mk = mk[(mk.Dir == "pos") & (mk.Type != "qc")][["Celltype", "Gene"]].drop_duplicates()
rows = []
for r in mk.itertuples():
    q = f'(TITLE:"{r.Gene}" OR ABSTRACT:"{r.Gene}") AND ({TERMS[r.Celltype]}) AND (marker OR markers) AND (SRC:MED OR SRC:PPR)'
    n, res = search(q)
    rows.append(dict(Celltype=r.Celltype, Gene=r.Gene, lit_n_papers=n,
                     lit_top_dois=";".join(x.get("doi", "") for x in res if x.get("doi")),
                     lit_top_titles=" | ".join(x.get("title", "") for x in res), query=q))
    time.sleep(0.4)
out = pd.DataFrame(rows)
out.to_csv(M + "gene-reference/literature_hits.csv", index=False)
print(f"{len(out)} cell type-gene pairs; median {int(out.lit_n_papers.median())} papers; with 0 papers: {(out.lit_n_papers == 0).sum()}")
