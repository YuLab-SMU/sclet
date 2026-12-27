"""pywork v2 pySCENIC adapter: sparse expression + reference files -> AUC matrix.

Contract v2: no argparse, no write_manifest, no .ids sidecars. The AUC
output is feature (regulon) x input-ID (cell) columns, using the
`ids = "input_cols"` contract. Multi-stage checkpoints live in
`job.checkpoints` (opaque to pywork): when the contract declares
`resume_from`, R copies prior checkpoints there so `run(job)` can skip
completed GRNBoost2 / motif-pruning stages.

Standalone debug:
    PYTHONPATH=$(Rscript -e 'cat(pywork::pywork_python_lib())') \\
    python scenic_v2.py --contract contract.json   # in a prepared jobdir
"""
import builtins
import time
from pathlib import Path


def run(job):
    import csv
    import pandas as pd
    import scipy.io as sio
    import scipy.sparse as sp
    import arboreto.algo
    import pyscenic.utils
    import pyscenic.prune
    import pyscenic.aucell
    import ctxcore.rnkdb

    params = job.params
    n_workers = int(params.get("num_workers", 1))
    seed = int(job.seed or 123)
    t_start = time.time()

    # 1. Expression matrix: mtx directory (genes x cells) -> cells x genes
    #    sparse DataFrame. Format-neutral: no anndata version coupling.
    d = Path(job.inputs["expr"])
    X = sio.mmread(str(d / "matrix.mtx")).tocsc().T.tocsr()  # cells x genes
    genes = [row[0].strip() for row in
             csv.reader((d / "features.tsv").read_text().splitlines(),
                        delimiter="\t")]
    cells = [row[0].strip() for row in
             csv.reader((d / "barcodes.tsv").read_text().splitlines(),
                        delimiter="\t")]
    ex_df = pd.DataFrame.sparse.from_spmatrix(X, index=cells, columns=genes)
    print("SCENIC_READ_S", round(time.time() - t_start, 3), flush=True)

    # Load TFs and keep only those present in the expression matrix.
    tfs = [line.strip() for line in Path(job.inputs["tfs"]).read_text().splitlines()
           if line.strip()]
    tfs = [t for t in tfs if t in genes]
    if not tfs:
        raise RuntimeError("No TFs overlap with the genes in the expression matrix.")

    cp = Path(job.checkpoints)
    cp.mkdir(exist_ok=True)
    adj_path = cp / "grn_adjacency.parquet"
    motif_path = cp / "motifs.parquet"

    # 2. GRNBoost2 inference (resumable via checkpoint).
    adj = pd.read_parquet(adj_path) if adj_path.exists() else None
    if adj is None:
        print("SCENIC_GRNBOOST2_START", flush=True)
        t0 = time.time()
        client = None
        if n_workers > 1:
            try:
                import dask.distributed as ddist
                cluster = ddist.LocalCluster(
                    n_workers=1, threads_per_worker=n_workers,
                    processes=False, dashboard_address=None)
                client = ddist.Client(cluster)
            except Exception as e:
                print("SCENIC_DASK_UNAVAILABLE", type(e).__name__, flush=True)
        kw = {"expression_data": ex_df, "tf_names": tfs, "seed": seed}
        if client is not None:
            kw["client_or_address"] = client
        adj = arboreto.algo.grnboost2(**kw)
        adj.to_parquet(adj_path)
        print("SCENIC_GRNBOOST2_S", round(time.time() - t0, 3), flush=True)

    # 3. Co-expression modules + motif pruning to regulons (resumable).
    min_genes = int(params.get("min_genes", 20))
    modules = builtins.list(pyscenic.utils.modules_from_adjacencies(
        adj, ex_df, min_genes=min_genes))
    motif_df = pd.read_parquet(motif_path) if motif_path.exists() else None
    if motif_df is None:
        print("SCENIC_PRUNE_START", flush=True)
        t0 = time.time()
        py_dbs = builtins.list()
        dbs = job.inputs["databases"]
        if isinstance(dbs, str):
            dbs = [dbs]
        for f in dbs:
            db_name = Path(f).stem
            py_dbs.append(ctxcore.rnkdb.FeatherRankingDatabase(
                fname=f, name=db_name))
        motif_df = pyscenic.prune.prune2df(
            py_dbs, modules, job.inputs["motifs"],
            num_workers=n_workers,
            # "local" avoids spawning a worker subprocess tree inside the
            # detached pywork job (reliable cancel/kill, no chunk-size-0
            # failure when num_workers == 1).
            client_or_address="local")
        motif_df.to_parquet(motif_path)
        print("SCENIC_PRUNE_S", round(time.time() - t0, 3), flush=True)

    # 4. Regulons + AUCell scoring. Returns cells x regulons; transposed so
    #    columns are the cell IDs required by ids = "input_cols".
    regs = pyscenic.prune.df2regulons(motif_df)
    print("SCENIC_AUCELL_START", flush=True)
    t0 = time.time()
    auc_mtx = pyscenic.aucell.aucell(
        ex_df, regs, num_workers=n_workers, seed=seed)
    print("SCENIC_AUCELL_S", round(time.time() - t0, 3), flush=True)
    # pySCENIC returns a cells x regulons DataFrame; contract wants
    # regulons x cell-ID columns.
    return {"auc": auc_mtx.T}
