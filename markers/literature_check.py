"""Literature check for clusters that fit no cell type of the marker file (pbmc-pipeline skill, annotation step).
Searches Europe PMC (PubMed + bioRxiv/medRxiv preprints) for papers whose title/abstract mention the cluster's
specific genes together, and ranks them by how many of the genes they mention. Results are hypotheses to report to
the maintainer, never labels: the cluster's own expression decides.

  python literature_check.py --genes CPA3 HDC TPSAB1 CD34 [--context "blood OR PBMC"]
  python literature_check.py --markers <ds>.claude.markers.csv --cluster 27.3 [--n-genes 6]   (genes picked from the
         cluster's top markers vs all clusters: high pct_in, low pct_out, no ribosomal / MT / housekeeping genes)
Options: --out file.csv (all hits), --top 10, --context (default: single-cell AND (blood OR PBMC)). Needs internet."""
import argparse, html, json, re, sys, time, urllib.parse, urllib.request
import pandas as pd
API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
SKIP = re.compile(r"^(RPL|RPS|MT-|MRPL|MRPS|HLA-|EEF1|TMSB|ACT[BG]|MALAT1|NEAT1|FTL$|FTH1$|B2M$|TPT1$|GAPDH$|JUN|FOS|IER|DUSP1$|HSP|AC\d|AL\d|AP\d|Z\d)")

def pick_genes(markers_csv, cluster, n=6, min_in=0.25, max_out=0.15):
    m = pd.read_csv(markers_csv, dtype={0: str})
    key = m.columns[0]
    d = m[m[key].astype(str) == str(cluster)].copy()          # vs all clusters and, for subclusters, vs siblings
    if d.empty:
        sys.exit(f"cluster {cluster} not in {markers_csv}")
    try:   # lineage genes only say which lineage the cluster is, not what makes it unusual
        import os
        mk = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "pbmcMarkers.csv"))
        lineage = set(mk.loc[mk.Type == "lineage", "Gene"])
    except Exception:
        lineage = set()
    d = d[~d.gene.str.match(SKIP) & ~d.gene.isin(lineage) & ~d.gene.str.startswith("LINC") & (d.pct_in >= min_in) & (d.pct_out <= max_out)]
    d["spec"] = d.pct_in - d.pct_out
    d = d.sort_values("spec", ascending=False).drop_duplicates("gene")
    return d.gene.head(n).tolist(), d

def search(query, size=50):
    url = API + "?" + urllib.parse.urlencode({"query": query, "format": "json", "resultType": "core", "pageSize": size})
    for i in range(3):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                j = json.load(r)
            return j.get("hitCount", 0), j.get("resultList", {}).get("result", [])
        except Exception as ex:
            if i == 2: raise
            time.sleep(2)

def run(genes, context, top):
    genes = list(dict.fromkeys(genes))
    src = "(SRC:MED OR SRC:PPR)"
    ta = lambda g: f'(TITLE:"{g}" OR ABSTRACT:"{g}")'
    q_genes = lambda gs, where: "(" + " AND ".join(ta(g) if where == "abstract" else f'"{g}"' for g in gs) + ")"
    tried, hits = [], {}
    # all genes together first, then drop one gene at a time, then pairs, until there is something to read
    plans = [genes] + [[g for g in genes if g != x] for x in genes] if len(genes) > 2 else [genes]
    plans += [[a, b] for i, a in enumerate(genes) for b in genes[i + 1:]]
    # genes named in title/abstract (strong) and anywhere in the full text (weak)
    for where in ["abstract", "full text"]:
        for gs in plans:
            q = f"{q_genes(gs, where)} AND {context} AND {src}" if context else f"{q_genes(gs, where)} AND {src}"
            n, res = search(q)
            tried.append((q, n))
            for r in res:
                if r.get("id") not in hits:
                    hits[r.get("id")] = dict(r, _where=where, _query_genes=len(gs))
            if len(hits) >= top and len(gs) < len(genes):
                break
    rows = []
    for r in hits.values():
        text = f"{r.get('title', '')} {r.get('abstractText', '')}"
        found = [g for g in genes if re.search(rf"(?<![A-Za-z0-9]){re.escape(g)}(?![A-Za-z0-9])", text)]
        rows.append(dict(n_genes=len(found), genes_found=";".join(found), matched_in=r["_where"], query_genes=r["_query_genes"], year=r.get("pubYear"),
                         source="preprint" if r.get("source") == "PPR" else "PubMed", title=re.sub("<[^>]+>", "", html.unescape(r.get("title", ""))),
                         journal=(r.get("journalInfo") or {}).get("journal", {}).get("title") or (r.get("bookOrReportDetails") or {}).get("publisher", ""),
                         doi=r.get("doi", ""), pmid=r.get("pmid", ""), cited=r.get("citedByCount", 0)))
    out = pd.DataFrame(rows)
    if len(out):
        out["_w"] = (out.matched_in == "abstract").astype(int)
        out = out.sort_values(["_w", "query_genes", "n_genes", "cited"], ascending=False).drop(columns="_w")   # named in abstract first
    return out, tried

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", nargs="+"); ap.add_argument("--markers"); ap.add_argument("--cluster")
    ap.add_argument("--n-genes", type=int, default=6); ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--context", default='("single-cell" OR "single cell" OR scRNA-seq) AND (blood OR PBMC)')
    ap.add_argument("--out")
    a = ap.parse_args()
    if a.genes:
        genes = a.genes
    elif a.markers and a.cluster:
        genes, d = pick_genes(a.markers, a.cluster, a.n_genes)
        print(f"cluster {a.cluster}: specific genes " + ", ".join(f"{r.gene} {r.pct_in*100:.0f}/{r.pct_out*100:.0f}%" for r in d.head(a.n_genes).itertuples()))
    else:
        ap.error("give --genes or --markers + --cluster")
    out, tried = run(genes, a.context, a.top)
    print("queries:"); [print(f"  {n:>6} hits  {q}") for q, n in tried]
    if a.out: out.to_csv(a.out, index=False)
    if out.empty:
        print("no papers found"); sys.exit()
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
    cols = ["query_genes", "genes_found", "year", "source", "title", "doi"]
    for where, label in [("abstract", "genes named in title/abstract (strong)"), ("full text", "genes only in the full text (weak)")]:
        part = out[out.matched_in == where].head(a.top)
        if len(part):
            print(f"\n{label}:"); print(part[cols].to_string(index=False))
