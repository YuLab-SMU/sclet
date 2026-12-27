"""pywork v2 scVI adapter: h5ad (+batch in obs) -> latent matrix bound to input IDs.

Contract v2: no argparse, no write_manifest, no .ids sidecars. The runner
writes the returned (matrix, obs_names) to contract path, checks row IDs
against inputs/cell_ids.txt and emits manifest.json.

Standalone debug:
    PYTHONPATH=$(Rscript -e 'cat(pywork::pywork_python_lib())') \\
    python scvi_v2.py --contract contract.json   # in a prepared jobdir
"""
import time


def run(job):
    import anndata as ad
    import pytorch_lightning as pl
    try:
        from scvi.model import SCVI
        import scvi
    except ImportError:  # older scvi-tools layout
        import scvi.model
        SCVI = scvi.model.SCVI

    t0 = time.time()
    adata = ad.read_h5ad(job.inputs["data"])
    t_read = time.time() - t0
    print("SCVI_READ_S", round(t_read, 3), flush=True)

    batch_key = job.params.get("batch_key", "batch")
    if batch_key not in adata.obs.columns:
        raise RuntimeError(f"batch key '{batch_key}' not in obs")
    pl.seed_everything(int(job.seed or 1))

    t0 = time.time()
    SCVI.setup_anndata(adata, batch_key=batch_key)
    model = SCVI(adata)
    # max_epochs=None -> scvi-tools heuristic, identical to sclet's basilisk path
    train_kwargs = {"accelerator": job.device or "cpu"}
    epochs = job.params.get("epochs")
    if epochs is not None:
        train_kwargs["max_epochs"] = int(epochs)
    model.train(**train_kwargs)
    print("SCVI_TRAIN_S", round(time.time() - t0, 3), flush=True)
    return {"latent": (model.get_latent_representation(), adata.obs_names)}
