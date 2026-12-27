"""pywork v2 CellPhoneDB adapter: counts/mtx dir + meta.csv -> pvalues/means.

Contract v2: no argparse, no write_manifest, no .ids sidecars. The runner
hands `job.inputs` and `job.params` and expects a dict of output paths.
CellPhoneDB 5.0.0 reads the standard mtx directory natively (`_read_mtx`),
avoiding both the dense CSV (~50x slower) and the anndata version mismatch
between zellkonverter (0.11.4) and the CPDB env (0.10.7).
CellPhoneDB writes its own TSV files: passthrough pattern.

Standalone debug:
    PYTHONPATH=$(Rscript -e 'cat(pywork::pywork_python_lib())') \\
    python cpidb_v2.py --contract contract.json   # in a prepared jobdir
"""
import time
from pathlib import Path


def run(job):
    from cellphonedb.utils import db_utils
    from cellphonedb.src.core.methods import cpdb_statistical_analysis_method

    cpdb_dir = Path.home() / ".cpdb"
    db_file = Path(job.params["cpdb_db"]) if job.params.get("cpdb_db") else \
        cpdb_dir / "cellphonedb.zip"
    if not db_file.exists():
        cpdb_dir.mkdir(parents=True, exist_ok=True)
        print("Downloading CellPhoneDB database...", flush=True)
        db_utils.download_database(str(cpdb_dir), "v5.0.0")
        db_file = cpdb_dir / "cellphonedb.zip"

    out_dir = Path("artifacts/cpdb")
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    cpdb_statistical_analysis_method.call(
        cpdb_file_path=str(db_file),
        meta_file_path=str(job.inputs["meta"]),
        counts_file_path=str(job.inputs["counts"]),
        counts_data=job.params.get("counts_data", "hgnc_symbol"),
        output_path=str(out_dir.resolve()),
        threads=int(job.params.get("threads", 4)),
        iterations=int(job.params.get("iterations", 1000)),
        pvalue=float(job.params.get("pvalue", 0.05)),
        output_suffix="pywork",
    )
    print("CPDB_RUN_S", round(time.time() - t0, 3), flush=True)

    pvals = out_dir / "statistical_analysis_pvalues_pywork.txt"
    means = out_dir / "statistical_analysis_means_pywork.txt"
    if not (pvals.exists() and means.exists()):
        raise RuntimeError(f"CellPhoneDB did not produce result tables under {out_dir}")
    return {"pvalues": pvals, "means": means}
