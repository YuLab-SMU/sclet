"""pywork scVI adapter: h5ad (+batch in obs) -> latent csv.gz + ids + manifest.

Contract (pywork schema v1):
  inputs/data.h5ad      AnnData with X=counts, obs['batch']=batch labels,
                        obs_names = cell IDs (same order as inputs/cell_ids.txt)
  inputs/cell_ids.txt   expected cell IDs, one per line (written by R side)
  inputs/var_names.txt  feature IDs, one per line

  artifacts/latent.csv.gz   cells x latent_dim dense matrix, row.names = cell IDs
  artifacts/latent.ids      cell IDs in row order (must equal cell_ids.txt set)
  manifest.json             contract manifest

Uses pywork's injected helpers (pywork.cli / pywork.manifest) — available
on PYTHONPATH for every pywork job, no path setup needed.

Usage:
  python scvi_job.py --data inputs/data.h5ad --out artifacts/latent.csv.gz \
      --ids artifacts/latent.ids \
      --epochs 200 --device cuda --seed 1

Standalone debug: PYTHONPATH=$(Rscript -e 'cat(pywork::pywork_python_lib())')
python <this script> ... (the helpers come from pywork).
"""
import time, json
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

from pywork.cli import base_parser
from pywork.manifest import write_manifest, sha256_file, rel_path


def main():
    ap = base_parser("scVI adapter (pywork contract)")
    ap.add_argument("--data", required=True)
    ap.add_argument("--batch-key", default="batch")
    ap.add_argument("--out", required=True, help="latent csv.gz path")
    ap.add_argument("--ids", required=True, help="latent .ids path")
    ap.add_argument("--epochs", type=int, default=None,
                    help="max_epochs; omit to use scvi-tools' heuristic")
    a = ap.parse_args()

    t_start = time.time()
    adata = ad.read_h5ad(a.data)
    t_read = time.time() - t_start

    import pytorch_lightning as pl
    try:
        from scvi.model import SCVI
        import scvi
    except ImportError:  # older scvi-tools layout
        import scvi.model
        SCVI = scvi.model.SCVI
    try:
        import importlib.metadata as im
        scvi_ver = im.version("scvi-tools")
    except Exception:
        scvi_ver = getattr(scvi, "__version__", "unknown")

    if a.batch_key not in adata.obs.columns:
        raise SystemExit(f"batch key '{a.batch_key}' not in obs")
    pl.seed_everything(int(a.seed))

    t0 = time.time()
    SCVI.setup_anndata(adata, batch_key=a.batch_key)
    model = SCVI(adata)
    # max_epochs=None -> scvi-tools heuristic, identical to sclet's basilisk path
    train_kwargs = {"accelerator": a.device}
    if a.epochs is not None:
        train_kwargs["max_epochs"] = a.epochs
    model.train(**train_kwargs)
    t_train = time.time() - t0

    lat = model.get_latent_representation()  # cells x latent_dim, obs order
    ids = np.asarray(adata.obs_names, dtype=str)

    out_path = Path(a.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(lat, index=ids,
                      columns=[f"scVI_{i}" for i in range(lat.shape[1])])
    df.to_csv(out_path, compression="gzip")

    Path(a.ids).write_text("\n".join(ids) + "\n")

    write_manifest(
        a.manifest,
        adapter="scvi",
        adapter_version=a.adapter_version,
        device=a.device,
        packages={"scvi": scvi_ver, "pytorch_lightning": pl.__version__},
        params={"epochs": a.epochs if a.epochs is not None else "heuristic",
                "seed": a.seed, "batch_key": a.batch_key},
        inputs={"h5ad": {"path": rel_path(a.data),
                         "sha256": sha256_file(a.data),
                         "n_rows": int(adata.n_obs), "n_cols": int(adata.n_vars)}},
        outputs=[{
            "name": "latent",
            "path": rel_path(out_path),
            "id_file": Path(a.ids).name,
            "subset_ok": False,
            "dims": {"n_rows": int(lat.shape[0]), "n_cols": int(lat.shape[1])},
        }],
        timings={"read_s": round(t_read, 3),
                 "train_s": round(t_train, 3),
                 "total_s": round(time.time() - t_start, 3)},
    )
    print("JOB_DONE", json.dumps({"latent": lat.shape}))


if __name__ == "__main__":
    main()
