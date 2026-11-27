# Basilisk / Python environment notes

Moved out of `AGENTS.md` on 2026-10-21 — these are facts and pins, not
instructions a reader needs on every task. Read this file when you touch
`R/basilisk.R`, a Python-backed action, or a Python env.

Every pin below was paid for by a failure. Do not "clean up" a version number
because it looks arbitrary.

## Environment declaration

- **`packages` are pip-installed; `channels` is a no-op** (basilisk ≥ 1.24).
  Non-PyPI or conda-only packages go in `pip = c(...)`. Assert pins by
  introspecting `env@packages` rather than trusting the declaration.
- sclet's eight basilisk envs (declared in `R/basilisk.R`, listed once in
  `sclet_env_registry()` together with the modules each must import) live under
  `<root>/<envname>-<spec hash>/`; root is `SCLET_ENV_ROOT`, else
  `BASILISK_EXTERNAL_DIR/sclet-envs`, else `R_user_dir("sclet","cache")/envs`.
  They are built lazily on first use: `sclet_basilisk_run()` calls
  `sclet_env_path(env, create = TRUE)` and hands the directory to
  `basiliskStart()` as a plain path (basilisk's `obtainEnvironmentPath()` returns
  a string unchanged — no lookup, no create). There is no `.onLoad` shim any
  more; basilisk's namespace is never modified.
- **"Built" = `<envdir>/.sclet-built` exists.** It is written only after
  `setupBasiliskEnv()` AND the import check succeed, under basilisk's exported
  `lockExternalDir()` (flock: no stale locks after a kill -9). A directory with
  no marker is adopted if its modules import (this is how envs built before the
  marker are picked up, nothing is rebuilt) and otherwise removed and rebuilt.
  `sclet_env_check()` is the read-only report.
- **The path is keyed on the env spec, not the package version** (see
  AGENTS.md); a DESCRIPTION bump moves nothing. Changing a pin moves that env's
  directory and rebuilds it once — e.g. dropping cell2location from
  `sclet_gpu_env` (D3) orphans the old `sclet_gpu_env-<hash>` directory.
- Every env must contain `pandas`: `sclet_basilisk_run()` runs
  `sclet_pandas_compat()` in the worker before any callback.
- Velocity tests execute in `velociraptor/1.22.0/env/`, not sclet's own env.

## Driving Python from R

- **Errors surface wrapped**: read the inner `error:` of
  `checkForRemoteErrors`; the full traceback is in
  `reticulate::py_last_error()`.
- **`full.activation = TRUE`** for conda envs, or libstdc++ ordering gives
  GLIBCXX errors.
- **Callbacks must be package-scope.** They are serialized to the worker;
  closures capturing S4 objects break.
- `basiliskRun` may be called repeatedly on one proc — do not assume a fresh
  interpreter.
- **`convert = FALSE`** when threading Python objects through multi-step
  libraries; call `py_to_r()` only on the final result.
- **Shims in the shared wrapper**, each guarded by `hasattr`: pandas
  `get_values` → `to_numpy`; `np.object` → `object`. Import and env-setup
  failures are wrapped as typed errors (`sclet_glibcxx_not_found`,
  `sclet_env_setup_failed`) carrying repair text, so a reader is told what to
  do rather than shown a traceback.

## pySCENIC pins

`prune2df(rnkdbs, modules, motif_annotations, ...)` with
`client_or_address = "custom_multiprocessing"`. The full pinned set:

```
setuptools==80.9.0
arboreto==0.1.6
dask==2024.2.1
distributed==2024.2.1
dask-expr==0.5.3
pyarrow==20.0.0
```

The dask family is pinned as one unit: mixing versions across
`dask`/`distributed`/`dask-expr` produces import errors that name none of them.

## Throwaway envs on this machine

Find an existing env before concluding a dependency is missing. `uv` creates
throwaway venvs:

```bash
uv venv --python 3.12
uv pip install <pkg>          # no activation
./.venv/bin/python script.py  # use the interpreter directly
```

Hardlink warnings under `/tmp` are harmless. `uv` needs no proxy override; if a
download times out, apply the machine's global proxy rule
(`127.0.0.1:7897`) rather than concluding the package is unavailable.

## Check that a spec resolves before anyone builds it (2026-11-27)

Two environments had never been built on the dev machine, and both specs were
unsatisfiable: `pytorch=2.5.1` (basilisk rewrites a single `=` to `==` and hands
the result to pip, and PyPI's `pytorch` is a placeholder) and `pandas=2.2.2` next
to `celloracle==0.20.0` (`pandas<=1.5.3`). A pin nobody builds has not been paid
for, so it has not been tested either. The check costs seconds:

```bash
uv venv --python 3.10 /tmp/x
uv pip install --dry-run --python /tmp/x/bin/python <every pin, == form>
```

`dry-run` proves the set resolves, not that the package imports; the acceptance
test is still an `import` (`sclet_env_check()`).

Things that only a real build showed, in the order they appeared:

1. This basilisk passes `packages` AND `pip` to ONE `pip install` call, so a
   requirement cannot be ordered after its own build dependencies. Anything that
   needs numpy at build time (celloracle -> velocyto) goes in `post_install` in
   `sclet_env_registry()`, which runs after the base environment exists, with
   `--no-build-isolation`. `post_install` is part of the spec fingerprint;
   `post_install_env` is not.
2. velocyto is compiled with `-ffast-math`, so gcc calls glibc's vectorised
   `log10` and setuptools links no `-lm`: `undefined symbol: _ZGVdN4v_log10`.
   `LDFLAGS="-Wl,--no-as-needed -lmvec -lm"` fixes it (Linux only; libmvec is
   glibc). `-lm` alone does not: the linker script marks libmvec AS_NEEDED.
3. **pip's wheel cache does not key on compiler flags.** The first (broken) build
   cached a velocyto wheel and the second build reused it, so the fix looked like
   it did not work. The post-install step passes `--no-cache-dir`.
4. A throwaway `uv` venv can pass where basilisk's pyenv-based venv fails: uv's
   Python already has libm loaded, pyenv's does not. Confirm with the real
   build (`SCLET_ENV_ROOT=<tmp> sclet_env_path(<env>, create = TRUE)`), not only
   with uv.

## Version bumps do not require a rebuild

**Historical (2026-10-21); superseded** — sclet's paths are now keyed on the env
spec, so a version bump moves nothing and this symlink trick is not needed. Kept
for the `cp -a` / baked-in-paths warnings, which still apply.

The old env path was keyed by package version, and basilisk treats a missing
directory as "not built yet" — so bumping DESCRIPTION *looks* like it demands
a fresh ~10-minute build. It does not, when the bump carries no dependency
change.

What was done for 1.0.2 -> 1.1.0 (2026-10-21):

```bash
cd ~/.cache/R/basilisk/1.24.0/sclet
ln -s 1.0.2 1.1.0          # one symlink, no copy
```

Verified end to end: `obtainEnvironmentPath()` resolves through it,
`dir.exists()` is TRUE, a basilisk worker launches, and cellrank 2.0.7 /
scvelo 0.3.4 import inside it (`sys.prefix` reports the 1.0.2 realpath, which is
correct — the symlink is a name, not a copy).

Two things that did NOT work and should not be repeated:

- **`cp -a` is the wrong tool here.** It copied 7 GB, and because it does not
  preserve hardlinks across the tree the copy was a full second copy, not a
  deduplicated one. Deleted immediately.
- **Editing the copied env's baked-in paths is a trap.** `pyvenv.cfg` and
  `bin/activate` carry absolute paths, and so does the shebang of every console
  script in `bin/` — patching them is a long list of edits with no benefit over
  a symlink. Do not go down that route.

Only rebuild when the pins actually change (`R/basilisk.R`), not when only the
package version does.
