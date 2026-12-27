"""pywork v2 RegVelo adapter: spliced/unspliced + prior GRN -> velocity + stats.

Contract v2: multiple heterogeneous outputs —
  * `velocity` (genes x input-ID columns, `ids = "input_cols"` parquet);
  * `cell_vectors` (JSON: latent_time / velocity_confidence /
    directional_uncertainty);
  * `rowdata` (JSON: named per-gene vectors);
  * `meta` (JSON: regulators / genes).
AnnData is assembled inside Python from format-neutral mtx/csv inputs.

Standalone debug:
    PYTHONPATH=$(Rscript -e 'cat(pywork::pywork_python_lib())') \\
    python regvelo_v2.py --contract contract.json   # in a prepared jobdir
"""
import csv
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


def _first_col(df, candidates):
    hit = [c for c in candidates if c in df.columns]
    return df[hit[0]].to_numpy(dtype=float) if hit else None


def run(job):
    import numpy as np
    import pandas as pd
    import anndata as ad
    import scanpy as sc
    import scvelo as scv
    import torch

    p = job.params
    t0 = time.time()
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
    regulators = Path(job.inputs["regulators"]).read_text().splitlines()
    reduction = p.get("reduction")
    prior = pd.read_csv(job.inputs["prior_grn"], index_col=0)
    W = prior.to_numpy(dtype="float32")

    obs = pd.DataFrame(index=cells)
    var = pd.DataFrame(index=genes)
    adata = ad.AnnData(X=s, obs=obs, var=var)
    adata.layers["spliced"] = s
    adata.layers["unspliced"] = u
    if reduction:
        emb = pd.read_csv(job.inputs["emb"], index_col=0).loc[cells, :]
        adata.obsm["X_" + reduction.lower()] = np.asarray(emb, dtype=float)
    print("REGVELO_READ_S", round(time.time() - t0, 3), flush=True)

    seed = p.get("seed")
    if seed is not None:
        np.random.seed(int(seed))
        torch.manual_seed(int(seed))

    try:
        from regvelo import REGVELOVI
    except ImportError:
        from regvelo._model import REGVELOVI

    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    if reduction:
        sc.pp.neighbors(adata, use_rep="X_" + reduction.lower())
    else:
        sc.pp.pca(adata)
        sc.pp.neighbors(adata)
    scv.pp.moments(adata, n_pcs=None, n_neighbors=None)

    for kw in ({"spliced_layer": "Ms", "unspliced_layer": "Mu"},
               {"spliced_layer": "spliced", "unspliced_layer": "unspliced"},
               {}):
        try:
            REGVELOVI.setup_anndata(adata, **kw)
            break
        except Exception:
            continue

    base = {
        "W": W,
        "regulators": regulators,
        "lam": float(p.get("lam", 1)),
        "lam2": float(p.get("lam2", 0)),
    }
    base.update(p.get("model_params") or {})
    model = None
    for drop in ((), ("lam2",), ("lam", "lam2"), ("W", "lam", "lam2")):
        kw = {k: v for k, v in base.items() if k not in drop}
        try:
            model = REGVELOVI(adata, **kw)
            break
        except Exception:
            continue
    if model is None:
        raise RuntimeError("Could not construct REGVELOVI with any parameter combination")

    train_kw = {"max_epochs": int(p.get("max_epochs", 1500))}
    if p.get("batch_size") is not None:
        train_kw["batch_size"] = int(p["batch_size"])
    model.train(**train_kw)
    print("REGVELO_TRAIN_S", round(time.time() - t0, 3), flush=True)

    add = getattr(model, "add_regvelo_outputs_to_adata", None)
    if callable(add):
        for args in ((), (adata,)):
            try:
                res = add(*args)
                if hasattr(res, "layers"):
                    adata = res
                break
            except Exception:
                continue
    if "velocity" not in adata.layers and hasattr(model, "get_velocity"):
        try:
            adata.layers["velocity"] = model.get_velocity()
        except Exception:
            pass

    velocity = None
    for name in ("velocity", "velocity_regvelo", "regvelo_velocity",
                 "velocities", "velocity_u", "velocity_unspliced"):
        if name in adata.layers:
            velocity = adata.layers[name]
            break
    if velocity is None:
        raise RuntimeError("RegVelo did not produce a velocity layer")
    import scipy.sparse as sp
    if sp.issparse(velocity):
        velocity = velocity.toarray()
    vel_df = pd.DataFrame(np.asarray(velocity), index=cells, columns=genes)

    cell_vectors = {
        "latent_time": _first_col(adata.obs,
                                  ["latent_time_regvelo", "regvelo_latent_time",
                                   "fit_t", "latent_time"]),
        "velocity_confidence": _first_col(adata.obs,
                                          ["velocity_confidence",
                                           "velocity_confidence_regvelo"]),
        "directional_uncertainty": _first_col(adata.obs,
                                              ["directional_uncertainty",
                                               "directional_uncertainty_regvelo"]),
    }
    rowdata = {}
    for nm in ("alpha", "alpha_1", "beta", "gamma", "fit_t"):
        val = _first_col(adata.var,
                         [nm, nm + "_regvelo", "regvelo_" + nm])
        if val is not None:
            rowdata[nm] = val.tolist()
    return {
        "velocity": vel_df.T,   # genes x input-ID columns
        "cell_vectors": cell_vectors,
        "rowdata": rowdata,
        "meta": {"regulators": regulators, "genes": genes},
    }
