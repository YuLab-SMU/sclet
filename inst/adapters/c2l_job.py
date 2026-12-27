"""pywork cell2location adapter: ref.h5ad + spatial.h5ad -> deconv csv.gz.

Contract (pywork schema v1):
  inputs/ref.h5ad        AnnData, X=counts (csr), obs['labels']=cell types,
                         obs['batch']=optional batch; obs_names = ref cell IDs
  inputs/spatial.h5ad    AnnData, X=counts (csr); obs_names = spot IDs
  inputs/cell_ids.txt    spot IDs, one per line (output row order)
  inputs/var_names.txt   common genes, one per line

  artifacts/deconv.csv.gz   spots x cell types abundance (q05_cell_abundance_w_sf)
  artifacts/deconv.ids      spot IDs in row order
  manifest.json             contract manifest

Usage:
  python c2l_job.py --ref inputs/ref.h5ad --sp inputs/spatial.h5ad \
      --out artifacts/deconv.csv.gz --ids artifacts/deconv.ids \
      --manifest manifest.json --max-epochs 250 --device cpu --seed 1

Standalone debug: PYTHONPATH=$(Rscript -e 'cat(pywork::pywork_python_lib())')
python <this script> ... (the helpers come from pywork).
"""
import json, time
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

from pywork.cli import base_parser
from pywork.manifest import write_manifest, sha256_file, rel_path


def main():
    ap = base_parser("cell2location adapter (pywork contract)")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--sp", required=True)
    ap.add_argument("--labels-key", default="labels")
    ap.add_argument("--batch-key", default="batch")
    ap.add_argument("--out", required=True)
    ap.add_argument("--ids", required=True)
    ap.add_argument("--max-epochs", type=int, default=250)
    a = ap.parse_args()

    t_start = time.time()

    adata_ref = ad.read_h5ad(a.ref)
    adata_sp = ad.read_h5ad(a.sp)
    t_read = time.time() - t_start

    if a.labels_key not in adata_ref.obs.columns:
        raise SystemExit(f"labels key '{a.labels_key}' not in ref obs")
    has_batch = a.batch_key in adata_ref.obs.columns

    import pytorch_lightning as pl
    pl.seed_everything(int(a.seed))

    import cell2location
    from cell2location.models import RegressionModel, Cell2location

    t0 = time.time()
    # Stage 1: reference regression (same recipe as sclet's basilisk path)
    if has_batch:
        RegressionModel.setup_anndata(
            adata_ref, batch_key=a.batch_key, labels_key=a.labels_key)
    else:
        RegressionModel.setup_anndata(adata_ref, labels_key=a.labels_key)

    mod_ref = RegressionModel(adata_ref)
    mod_ref.train(max_epochs=a.max_epochs, accelerator=a.device)

    mod_ref.export_posterior(
        adata_ref,
        sample_kwargs=dict(num_samples=1000, batch_size=2500))
    inf_df = adata_ref.varm["means_per_cluster_mu_fg"]
    t_ref = time.time() - t0

    # Stage 2: spatial mapping
    t0 = time.time()
    Cell2location.setup_anndata(adata_sp)
    mod_sp = Cell2location(
        adata_sp, cell_state_df=inf_df,
        N_cells_per_location=30, detection_alpha=20)
    mod_sp.train(max_epochs=a.max_epochs * 10, accelerator=a.device)

    mod_sp.export_posterior(
        adata_sp,
        sample_kwargs=dict(num_samples=1000, batch_size=2500))
    t_sp = time.time() - t0

    w_df = adata_sp.obsm["q05_cell_abundance_w_sf"]
    # c2l stores this as a pd.DataFrame (spots x cell states) with columns
    # named "q05cell_abundance_w_sf_<label>"; keep names + spot ids.
    if not isinstance(w_df, pd.DataFrame):
        w_df = pd.DataFrame(w_df, index=np.asarray(adata_sp.obs_names, dtype=str))
    spot_ids = np.asarray(adata_sp.obs_names, dtype=str)
    w_df.index = spot_ids
    out_path = Path(a.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    w_df.to_csv(out_path, compression="gzip")
    Path(a.ids).write_text("\n".join(spot_ids) + "\n")

    try:
        import importlib.metadata as im
        c2l_ver = im.version("cell2location")
        scvi_ver = im.version("scvi-tools")
    except Exception:
        c2l_ver = getattr(cell2location, "__version__", "unknown")
        scvi_ver = "unknown"

    write_manifest(
        a.manifest,
        adapter="cell2location",
        adapter_version=a.adapter_version,
        device=a.device,
        packages={"cell2location": c2l_ver, "scvi-tools": scvi_ver},
        params={"max_epochs": a.max_epochs, "epochs_sp": a.max_epochs * 10,
                "seed": a.seed, "labels_key": a.labels_key,
                "batch_key": a.batch_key if has_batch else None},
        inputs={
            "ref_h5ad": {"path": rel_path(a.ref), "sha256": sha256_file(a.ref),
                         "n_rows": int(adata_ref.n_obs),
                         "n_cols": int(adata_ref.n_vars)},
            "spatial_h5ad": {"path": rel_path(a.sp), "sha256": sha256_file(a.sp),
                             "n_rows": int(adata_sp.n_obs),
                             "n_cols": int(adata_sp.n_vars)},
        },
        outputs=[{
            "name": "deconv",
            "path": rel_path(out_path),
            "id_file": Path(a.ids).name,
            "subset_ok": False,
            "dims": {"n_rows": int(w_df.shape[0]),
                     "n_cols": int(w_df.shape[1])},
        }],
        timings={"read_s": round(t_read, 3),
                 "ref_train_s": round(t_ref, 3),
                 "sp_train_s": round(t_sp, 3),
                 "total_s": round(time.time() - t_start, 3)},
    )
    print("JOB_DONE", json.dumps({"deconv": list(w_df.shape)}))


if __name__ == "__main__":
    main()
