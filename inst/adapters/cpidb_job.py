"""pywork CellPhoneDB adapter: counts.csv + meta.csv -> pvalues/means tables.

Contract (pywork schema v1):
  inputs/counts.csv     genes x cells dense CSV (header = cell barcodes,
                        first column = gene symbols, no row names)
  inputs/meta.csv       cell,cell_type columns (no index)
  inputs/cell_ids.txt   cell barcodes (provenance)
  inputs/var_names.txt  gene symbols in counts.csv row order

  artifacts/pvalues.txt  CPDB statistical_analysis_pvalues table (TSV)
  artifacts/means.txt    CPDB statistical_analysis_means table (TSV)
  manifest.json          contract manifest

Outputs are NOT cell-keyed (rows = ligand-receptor interactions, columns =
cell-type pairs), so no .ids sidecars are produced — the contract's
id_file = NULL path.

Usage:
  python cpidb_job.py --counts inputs/counts.csv --meta inputs/meta.csv \
      --outdir artifacts/cpdb --manifest manifest.json \
      --threads 4 --iterations 1000 --pvalue 0.05 [--cpdb-db PATH]

Standalone debug: PYTHONPATH=$(Rscript -e 'cat(pywork::pywork_python_lib())')
python <this script> ... (the helpers come from pywork).
"""
import csv, json, time, shutil
from pathlib import Path

from pywork.cli import base_parser
from pywork.manifest import write_manifest, sha256_file, rel_path


def main():
    ap = base_parser("CellPhoneDB adapter (pywork contract)")
    ap.add_argument("--counts", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--outdir", default="artifacts/cpdb")
    ap.add_argument("--cpdb-db", default=None,
                    help="path to cellphonedb.zip; default ~/.cpdb/cellphonedb.zip")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--iterations", type=int, default=1000)
    ap.add_argument("--pvalue", type=float, default=0.05)
    ap.add_argument("--counts-data", default="hgnc_symbol")
    a = ap.parse_args()

    t_start = time.time()
    out_dir = Path(a.outdir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Read dimensions from the header and line count only: CellPhoneDB
    # reads the counts file itself, so loading it here would double peak
    # memory for nothing.
    with open(a.counts, "r", newline="") as f:
        header = next(csv.reader([f.readline()]))
        n_genes = sum(1 for line in f if line.strip())
    n_cells = len(header) - 1  # first field is the gene-name column
    with open(a.meta, "r", newline="") as f:
        meta_header = next(csv.reader([f.readline()]))
        n_meta_rows = sum(1 for line in f if line.strip())
    n_meta_cols = len(meta_header)
    t_read = time.time() - t_start

    from cellphonedb.utils import db_utils
    from cellphonedb.src.core.methods import cpdb_statistical_analysis_method

    cpdb_dir = Path.home() / ".cpdb"
    db_file = Path(a.cpdb_db) if a.cpdb_db else cpdb_dir / "cellphonedb.zip"
    if not db_file.exists():
        cpdb_dir.mkdir(parents=True, exist_ok=True)
        print("Downloading CellPhoneDB database...")
        db_utils.download_database(str(cpdb_dir), "v5.0.0")
        db_file = cpdb_dir / "cellphonedb.zip"

    t0 = time.time()
    cpdb_statistical_analysis_method.call(
        cpdb_file_path=str(db_file),
        meta_file_path=str(a.meta),
        counts_file_path=str(a.counts),
        counts_data=a.counts_data,
        output_path=str(out_dir.resolve()),
        threads=a.threads,
        iterations=a.iterations,
        pvalue=a.pvalue,
        output_suffix="pywork",
    )
    t_run = time.time() - t0

    # CPDB writes statistical_analysis_{pvalues,means}_pywork.txt (TSV);
    # promote them to stable artifact names.
    suffix = "pywork"
    pvals_src = out_dir / f"statistical_analysis_pvalues_{suffix}.txt"
    means_src = out_dir / f"statistical_analysis_means_{suffix}.txt"
    if not (pvals_src.exists() and means_src.exists()):
        raise SystemExit(
            f"CellPhoneDB did not produce result tables under {out_dir}")
    pvals_dst = Path("artifacts/pvalues.txt")
    means_dst = Path("artifacts/means.txt")
    shutil.copyfile(pvals_src, pvals_dst)
    shutil.copyfile(means_src, means_dst)

    try:
        import importlib.metadata as im
        cpidb_ver = im.version("cellphonedb")
    except Exception:
        cpidb_ver = "unknown"

    write_manifest(
        a.manifest,
        adapter="cellphonedb",
        adapter_version=a.adapter_version,
        device="cpu",
        params={"threads": a.threads, "iterations": a.iterations,
                "pvalue": a.pvalue, "counts_data": a.counts_data,
                "cpdb_db": str(db_file)},
        inputs={
            "counts_csv": {"path": rel_path(a.counts),
                           "sha256": sha256_file(a.counts),
                           "n_rows": int(n_genes), "n_cols": int(n_cells)},
            "meta_csv": {"path": rel_path(a.meta),
                         "sha256": sha256_file(a.meta),
                         "n_rows": int(n_meta_rows),
                         "n_cols": int(n_meta_cols)},
        },
        outputs=[
            {"name": "pvalues", "path": rel_path(pvals_dst),
             "dims": {"n_rows": int(sum(1 for _ in open(pvals_dst)) - 1)}},
            {"name": "means", "path": rel_path(means_dst),
             "dims": {"n_rows": int(sum(1 for _ in open(means_dst)) - 1)}},
        ],
        timings={"read_s": round(t_read, 3),
                 "cpdb_s": round(t_run, 3),
                 "total_s": round(time.time() - t_start, 3)},
    )
    print("JOB_DONE", json.dumps({"pvalues": str(pvals_dst),
                                  "means": str(means_dst)}))


if __name__ == "__main__":
    main()
