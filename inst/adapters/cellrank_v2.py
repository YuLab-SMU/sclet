"""pywork v2 CellRank adapter: velocity mtx + clusters + embedding -> fate results.

Contract v2: multiple heterogeneous outputs — a JSON terminal-state vector,
a parquet cells x lineages absorption-probability matrix (`ids = "input"`),
and a parquet lineage-driver table (`ids = "self"`). AnnData is assembled
inside Python from format-neutral mtx/csv inputs.

Standalone debug:
    PYTHONPATH=$(Rscript -e 'cat(pywork::pywork_python_lib())') \\
    python cellrank_v2.py --contract contract.json   # in a prepared jobdir
"""
import csv
import json
import time
from pathlib import Path


def _as_csr(path, n_cells, n_genes):
    import scipy.io as sio
    import scipy.sparse as sp
    M = sio.mmread(str(path))
    if not sp.issparse(M):
        M = sp.csr_matrix(M)
    M = M.tocsr()
    if M.shape == (n_genes, n_cells):
        M = M.T.tocsr()
    elif M.shape != (n_cells, n_genes):
        raise ValueError(f"Unexpected matrix shape {M.shape} for {path}")
    return M


def run(job):
    import numpy as np
    import pandas as pd
    import anndata as ad
    import scanpy as sc
    import scvelo as scv
    import cellrank as cr

    t0 = time.time()
    p = job.params
    d = Path(job.inputs["counts"])
    genes = [r[0].strip() for r in
             csv.reader((d / "features.tsv").read_text().splitlines(),
                        delimiter="\t")]
    cells = [r[0].strip() for r in
             csv.reader((d / "barcodes.tsv").read_text().splitlines(),
                        delimiter="\t")]
    n_cells, n_genes = len(cells), len(genes)
    s = _as_csr(d / "spliced.mtx", n_cells, n_genes)
    u = _as_csr(d / "unspliced.mtx", n_cells, n_genes)
    v = _as_csr(d / "velocity.mtx", n_cells, n_genes)
    clusters = pd.read_csv(job.inputs["clusters"])["cluster"].astype(str).values
    emb = pd.read_csv(job.inputs["emb"], index_col=0).loc[cells, :]
    reduction_key = "X_" + str(p["reduction_name"]).lower()

    obs = pd.DataFrame({"clusters": pd.Categorical(clusters)}, index=cells)
    var = pd.DataFrame(index=genes)
    adata = ad.AnnData(X=s, obs=obs, var=var)
    adata.layers["spliced"] = s
    adata.layers["unspliced"] = u
    adata.layers["velocity"] = v
    adata.obsm[reduction_key] = np.asarray(emb, dtype=float)
    print("CELLRANK_READ_S", round(time.time() - t0, 3), flush=True)

    sc.pp.neighbors(adata, use_rep=reduction_key)
    scv.pp.moments(adata, n_pcs=None, n_neighbors=None)
    scv.tl.velocity_graph(adata)

    vk = cr.kernels.VelocityKernel(adata)
    vk.compute_transition_matrix()
    g = cr.estimators.GPCCA(vk)
    g.compute_eigendecomposition()
    g.compute_schur(method="krylov")
    g.compute_macrostates()
    g.predict_terminal_states()
    g.compute_fate_probabilities()
    print("CELLRANK_FATE_S", round(time.time() - t0, 3), flush=True)

    term_states = [str(x) for x in g.terminal_states]
    abs_probs = g.fate_probabilities
    # AnnData-like object holding cells x lineages
    X = getattr(abs_probs, "X", abs_probs)
    import scipy.sparse as sp
    if sp.issparse(X):
        X = X.toarray()
    abs_mat = np.asarray(X)
    lineages = list(abs_probs.names) if hasattr(abs_probs, "names") else None

    drivers = None
    try:
        g.compute_lineage_drivers()
        drivers = g.lineage_drivers.copy()
        if "gene" not in drivers.columns:
            drivers.insert(0, "gene", drivers.index.astype(str))
    except Exception as e:
        print("CELLRANK_NO_DRIVERS", type(e).__name__, flush=True)

    # R-side validator checks column IDs = input IDs for absorption_probs;
    # lineage names are carried in the JSON metadata artifact.
    return {
        "terminal_states": term_states,
        "meta": {"lineages": lineages, "n_cells": n_cells},
        "absorption_probs": pd.DataFrame(abs_mat, index=cells,
                                         columns=[str(i) for i in range(abs_mat.shape[1])]),
        "lineage_drivers": drivers if drivers is not None else pd.DataFrame({"gene": []}),
    }
