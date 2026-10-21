# Convenience function to annotate PBMC data
from __future__ import annotations
from typing import Optional, Dict, Any
import numpy as np
import pandas as pd
import scanpy as sc

try:
    from anndata import AnnData
except ImportError:
    AnnData = Any  # fallback typing if anndata isn't installed in this env


def annotPB(
    adata: AnnData, 
    pbMarkers: pd.DataFrame, 
    *, 
    minPctExpr: float = 5.0,   # gene needs to be expressed in at least 5% of cells
    minMarkers: int = 2,       # need at least this many marker genes expressed
    linWeight: float = 0.4,    # weight for lineage genes in scoring
    lowQscore: float = 0.5,    # cells below this score become "lowQual"
    cluster_key: str = "clustR3",  # obs column for cluster labels (categorical)
    inplace: bool = True           # modify adata in place
) -> AnnData:
    """
    Annotate cells using marker-based aggregation with configurable thresholds.

    Parameters
    ----------
    adata : AnnData
        Input single-cell object.
    pbMarkers : DataFrame
        Input dataframe containing marker genes.
    minPctExpr : float, default 5.0
        Minimum percent of cells in a group that must express a gene to count it.
    minMarkers : int, default 2
        Minimum number of marker genes that must pass the expression threshold.
    linWeight : float, default 0.4
        Relative weight of lineage genes in the final score.
    lowQscore : float, default 0.5
        Cells with scores below this are labelled "lowQual".
    cluster_key : str, default "clustR3"
        Column in `adata.obs` defining groups for aggregation.
    inplace : bool, default True
        If True, modify `adata` directly and return it.

    Returns
    -------
    AnnData
        The updated AnnData with new columns in `.obs` and provenance in `.uns`.
    """
    if "Type" in pbMarkers.columns:
        pbMarkers = pbMarkers[pbMarkers["Type"] != "qc"]   # qc rows (mast, proliferation, quality) are not cell types
    if not inplace:
        ad = adata.copy()
    else:
        ad = adata

    if cluster_key not in ad.obs:
        raise KeyError(f"`{cluster_key}` not found in adata.obs")

    if not pd.api.types.is_categorical_dtype(ad.obs[cluster_key]):
        ad.obs[cluster_key] = ad.obs[cluster_key].astype("category")

    # Aggregate
    aggr = sc.get.aggregate(adata, by="clustR3", func=["mean", "count_nonzero"])
    # Extract relevant genes and remove lowly expressed genes
    nCells = adata.obs['clustR3'].value_counts().sort_index()
    aggrExpr = aggr.layers['count_nonzero']
    aggrExpr = pd.DataFrame(aggrExpr, index=aggr.obs_names.tolist(),
                            columns=aggr.var_names.tolist())
    aggrExpr = aggrExpr.loc[:, aggrExpr.columns.intersection(pbMarkers['Gene'].unique())]
    aggrExpr = 100 * aggrExpr.div(nCells.reindex(aggrExpr.index).to_numpy(), axis=0)
    aggrExpr = aggrExpr.loc[:, aggrExpr.max(axis=0) >= minPctExpr]
    # Extract gene expression
    aggrMean = aggr.layers['mean']
    aggrMean = pd.DataFrame(aggrMean, index=aggr.obs_names.tolist(),
                            columns=aggr.var_names.tolist())
    aggrMean = aggrMean.loc[:, aggrExpr.columns]
    # Standardise GEX to [0,1] and calculate CT score per cluster per celltype per gene
    denom = aggrMean.max() - aggrMean.min()
    aggrMean = (aggrMean - aggrMean.min()).div(denom)
    aggrMean.index.name = "Cluster"
    aggrScor = aggrMean.reset_index().melt(id_vars="Cluster", var_name="Gene", value_name="Score")
    aggrScor = aggrScor.merge(pbMarkers, on="Gene", how="inner")
    aggrScor = aggrScor[["Cluster","Celltype","L1","L2","Type","Dir","Gene","Score"]]
    # Combine into single score across genes
    aggrScor.loc[aggrScor["Dir"] == "neg", "Score"] = 1 - aggrScor.loc[aggrScor["Dir"] == "neg", "Score"]
    aggrScor["w1"] = aggrScor.groupby(["Celltype", "Type"])["Gene"].transform("nunique")
    aggrScor["w1"] = 1.0 / aggrScor["w1"]
    aggrScor["w2"] = aggrScor["Type"].map({"lineage": linWeight, "marker": 1-linWeight}).fillna(0.0)
    aggrType = pbMarkers[pbMarkers["Gene"].isin(aggrScor["Gene"].unique())]
    aggrType = aggrType.groupby(["Celltype", "Type"]).size().unstack(fill_value=0).reset_index()
    dropCT   = aggrType.loc[aggrType["marker"] < minMarkers, "Celltype"] # drop celltypes w/o markers
    aggrScor = aggrScor[~aggrScor["Celltype"].isin(dropCT)].reset_index(drop=True)
    missCT   = aggrType.loc[aggrType["lineage"] == 0, "Celltype"] # celltypes w/o lin genes
    aggrScor.loc[aggrScor["Celltype"].isin(missCT), "w2"] = 1.0
    aggrScor["ctScore"] = aggrScor["Score"] * aggrScor["w1"] * aggrScor["w2"]
    aggrScor = aggrScor.groupby(["Cluster", "Celltype"], as_index=False)["ctScore"].sum()
    # Extract top 2 celltype and their scores
    top2 = aggrScor.sort_values(["Cluster", "ctScore"], ascending=[True, False]).groupby("Cluster").head(2)
    top2["rank"] = top2.groupby("Cluster")["ctScore"].rank(method="first", ascending=False)
    top2 = top2.pivot(index="Cluster", columns="rank", values=["Celltype", "ctScore"]).reset_index()
    top2.columns = ["Cluster", "topCelltype", "nextCelltype", "topScore", "nextScore"]
    top2 = top2[["Cluster", "topCelltype", "topScore", "nextCelltype", "nextScore"]]
    tord = adata.obs["clustR3"].cat.categories.tolist()
    top2["Cluster"] = top2["Cluster"].astype(str)
    top2 = top2.set_index("Cluster").reindex(tord).reset_index()
    # Append autoAnnot into adata
    lut = top2.set_index("Cluster")
    key = adata.obs["clustR3"].astype(str)
    adata.obs["topAnnot"] = key.map(lut["topCelltype"])
    adata.obs["topScore"] = key.map(lut["topScore"])
    adata.obs["secAnnot"] = key.map(lut["nextCelltype"])
    adata.obs["secScore"] = key.map(lut["nextScore"])
    adata.obs["topAnnot"] = (
        adata.obs["topAnnot"] + "_"
        + (adata.obs["topScore"] * 1000).astype(int).astype(str).str.zfill(4)
        + "_" + adata.obs["clustR3"].astype(str))
    adata.obs["secAnnot"] = (
        adata.obs["secAnnot"] + "_"
        + (adata.obs["secScore"] * 1000).astype(int).astype(str).str.zfill(4)
        + "_" + adata.obs["clustR3"].astype(str))
    # Final L1 and L2 celltype
    adata.obs["annotL1"] = adata.obs["topAnnot"].str.split("_").str[0].str[:-1]
    adata.obs["annotL2"] = adata.obs["topAnnot"].str.split("_").str[1]
    adata.obs.loc[adata.obs["topScore"] < lowQscore, ["annotL1", "annotL2"]] = "lowQual"
    
    for col in ["topScore", "secScore"]:
        adata.obs[col] = pd.to_numeric(adata.obs[col], errors="coerce")
    for col in ["topAnnot", "secAnnot", "annotL1", "annotL2"]:
        adata.obs[col] = adata.obs[col].astype(str)

    return ad


__all__ = ["annotPB"]


