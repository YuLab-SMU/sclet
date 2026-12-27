"""pywork v2 cell2location adapter: ref.h5ad + spatial.h5ad -> deconv matrix.

Contract v2: no argparse, no write_manifest, no .ids sidecars. The runner
writes the returned (DataFrame, spot_ids) to the contract path, checks row
IDs against inputs/cell_ids.txt, and emits manifest.json.

Standalone debug:
    PYTHONPATH=$(Rscript -e 'cat(pywork::pywork_python_lib())') \\
    python c2l_v2.py --contract contract.json   # in a prepared jobdir
"""
import time


def run(job):
    import numpy as np
    import pandas as pd
    import anndata as ad
    import pytorch_lightning as pl
    import cell2location
    from cell2location.models import RegressionModel, Cell2location

    t_start = time.time()
    adata_ref = ad.read_h5ad(job.inputs["ref"])
    adata_sp = ad.read_h5ad(job.inputs["spatial"])
    t_read = time.time() - t_start
    print("C2L_READ_S", round(t_read, 3), flush=True)

    labels_key = job.params.get("labels_key", "labels")
    batch_key = job.params.get("batch_key", "batch")
    if labels_key not in adata_ref.obs.columns:
        raise RuntimeError(f"labels key '{labels_key}' not in ref obs")
    has_batch = batch_key in adata_ref.obs.columns
    pl.seed_everything(int(job.seed or 1))
    device = job.device or "cpu"
    max_epochs = int(job.params.get("max_epochs", 250))

    t0 = time.time()
    if has_batch:
        RegressionModel.setup_anndata(
            adata_ref, batch_key=batch_key, labels_key=labels_key)
    else:
        RegressionModel.setup_anndata(adata_ref, labels_key=labels_key)
    mod_ref = RegressionModel(adata_ref)
    mod_ref.train(max_epochs=max_epochs, accelerator=device)
    mod_ref.export_posterior(
        adata_ref, sample_kwargs=dict(num_samples=1000, batch_size=2500))
    inf_df = adata_ref.varm["means_per_cluster_mu_fg"]
    print("C2L_REF_S", round(time.time() - t0, 3), flush=True)

    t0 = time.time()
    Cell2location.setup_anndata(adata_sp)
    mod_sp = Cell2location(
        adata_sp, cell_state_df=inf_df,
        N_cells_per_location=30, detection_alpha=20)
    mod_sp.train(max_epochs=max_epochs * 10, accelerator=device)
    mod_sp.export_posterior(
        adata_sp, sample_kwargs=dict(num_samples=1000, batch_size=2500))
    print("C2L_SP_S", round(time.time() - t0, 3), flush=True)

    w_df = adata_sp.obsm["q05_cell_abundance_w_sf"]
    # c2l stores this as a pd.DataFrame (spots x cell states) with columns
    # named "q05cell_abundance_w_sf_<label>"; keep names + spot ids.
    if not isinstance(w_df, pd.DataFrame):
        w_df = pd.DataFrame(w_df, index=np.asarray(adata_sp.obs_names, dtype=str))
    spot_ids = np.asarray(adata_sp.obs_names, dtype=str)
    w_df.index = spot_ids
    return {"deconv": (w_df, spot_ids)}
