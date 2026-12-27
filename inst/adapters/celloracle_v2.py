"""pywork v2 CellOracle adapter: mtx + clusters + embedding + base GRN -> shift.

Contract v2: no argparse, no write_manifest, no .ids sidecars. The AnnData
object is assembled inside Python from format-neutral mtx / TSV / CSV inputs
so no h5ad version coupling exists between R and the target Python env.
Returns a cells x k shift matrix bound to input IDs (`ids = "input"`).

Standalone debug:
    PYTHONPATH=$(Rscript -e 'cat(pywork::pywork_python_lib())') \\
    python celloracle_v2.py --contract contract.json   # in a prepared jobdir
"""
import csv
import time
from pathlib import Path


def run(job):
    import numpy as np
    import pandas as pd
    import scipy.io as sio
    import scipy.sparse as sp
    import anndata as ad
    import scanpy as sc
    import celloracle as co

    t0 = time.time()
    p = job.params
    d = Path(job.inputs["counts"])
    X = sio.mmread(str(d / "matrix.mtx")).tocsc().T.tocsr()  # cells x genes
    genes = [r[0].strip() for r in
             csv.reader((d / "features.tsv").read_text().splitlines(),
                        delimiter="\t")]
    cells = [r[0].strip() for r in
             csv.reader((d / "barcodes.tsv").read_text().splitlines(),
                        delimiter="\t")]
    clusters = pd.read_csv(job.inputs["clusters"], sep=None, engine="python")
    emb = pd.read_csv(job.inputs["emb"], index_col=0)

    obs = pd.DataFrame({"clusters": clusters["cluster"].astype(str).values},
                       index=cells)
    var = pd.DataFrame(index=genes)
    adata = ad.AnnData(X=X, obs=obs, var=var)
    red = str(p["reduction_name"])
    emb_key = "X_" + red.lower()
    adata.obsm[emb_key] = np.asarray(emb.loc[cells, :], dtype=float)
    print("CELLORACLE_READ_S", round(time.time() - t0, 3), flush=True)

    sc.pp.normalize_total(adata, target_sum=10000)
    sc.pp.log1p(adata)
    sc.pp.neighbors(adata, use_rep=emb_key)

    base_grn = pd.read_csv(job.inputs["base_grn"], index_col=0)
    oracle = co.Oracle()
    oracle.import_anndata_as_raw_count(
        adata, cluster_column_name="clusters", embedding_name=emb_key)
    oracle.import_TF_data(TF_info_matrix=base_grn)
    oracle.perform_PCA()
    n = adata.n_obs
    if n < 10:
        raise RuntimeError(f"CellOracle needs at least 10 cells, got {n}")
    oracle.knn_imputation(
        n_pca_dims=int(emb.shape[1]), k=min(50, n - 1), balanced=True,
        b_sight=min(3000, n - 1), b_maxl=min(1500, n - 1), n_jobs=1)

    links = oracle.get_links(
        cluster_name_for_GRN_unit="clusters", alpha=10, verbose_level=0)
    links.filter_links(p=0.001, weight="coef_abs", threshold_number=2000)
    oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
    oracle.fit_GRN_for_simulation(
        alpha=10, use_cluster_specific_TFdict=True)

    perturb = {str(p["target_gene"]): float(p["perturbation_value"])}
    oracle.simulate_shift(perturb_condition=perturb, n_propagation=3)
    oracle.estimate_transition_prob(
        n_neighbors=max(2, min(200, n - 2)), knn_random=True, sampled_fraction=1)
    oracle.calculate_embedding_shift(sigma_corr=0.05)
    print("CELLORACLE_RUN_S", round(time.time() - t0, 3), flush=True)

    # celloracle 0.20.0 keeps the shift in oracle.delta_embedding (cells x 2)
    return {"shift": np.asarray(oracle.delta_embedding)}
