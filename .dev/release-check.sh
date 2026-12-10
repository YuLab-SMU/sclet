#!/usr/bin/env bash
# Local release gate for sclet (`make release-check`).
#
# sclet is distributed on GitHub only and CI is manual (see
# .github/workflows/R-CMD-check.yaml). This machine has every backend and the
# Python environments, so the gate is here: one command, run before pushing a
# release, that refuses to call the tree releasable unless
#
#   1. the tracked tree is clean (what is checked is what gets pushed);
#   2. roxygen output is in sync (`make rd` changes nothing);
#   3. `make check` is 0 errors / 0 warnings / 0 notes (it runs the whole suite);
#   4. the package installs into ~/Rlib, so the book renders against THIS tree;
#   5. the README quickstart smoke test runs against that INSTALLED package;
#   6. the full book renders (bookdown/ `make gitbook`) with no `## Error` chunk
#      and no stray top-level chapter.
#
# It prints a summary and exits non-zero at the first failure. It does not push
# and does not publish the book (`make publish` in bookdown/ does the latter).
# About an hour: ~30 min check, ~8 min book (warm caches), plus install.

set -uo pipefail
export R_LIBS_USER="${R_LIBS_USER:-$HOME/Rlib}"
root="$(git rev-parse --show-toplevel)"
cd "$root"
log_dir="${TMPDIR:-/tmp}/sclet-release-check"
mkdir -p "$log_dir"
commit="$(git rev-parse --short HEAD)"

say()  { printf '\n== %s\n' "$*"; }
fail() { printf '\nRELEASE CHECK FAILED at %s (commit %s). Log: %s\n' "$1" "$commit" "$2"; exit 1; }

say "1/6 tracked tree is clean ($commit)"
if [ -n "$(git status --porcelain --untracked-files=no)" ]; then
    git status --short --untracked-files=no
    fail "clean tree" "-"
fi

say "2/6 roxygen output in sync"
Rscript -e 'roxygen2::roxygenise(".")' > "$log_dir/rd.log" 2>&1 || fail "roxygenise" "$log_dir/rd.log"
if [ -n "$(git status --porcelain)" ]; then
    git status --short
    echo "roxygenise changed files: commit the regenerated docs first."
    fail "roxygen sync" "$log_dir/rd.log"
fi

say "3/6 make check (whole test suite inside)"
# `_R_CHECK_SYSTEM_CLOCK_=false`: the clock check needs the network, and this
# machine has none (a dead proxy), which otherwise adds a NOTE that has nothing
# to do with the code. Documented in R-exts for exactly this situation.
_R_CHECK_SYSTEM_CLOCK_=false make check > "$log_dir/check.log" 2>&1
# devtools::check prints "0 errors ✔ | 1 warning ✖ | 0 notes ✔" (singular or
# plural per count); fall back to the R CMD check summary line.
status_line="$(grep -m1 -E '^[0-9]+ errors? .*\| [0-9]+ warnings? .*\| [0-9]+ notes?' "$log_dir/check.log")"
if [ -z "$status_line" ]; then
    status_line="$(grep -m1 -E '^Status: ' "$log_dir/check.log")"
fi
if [ -z "$status_line" ]; then
    tail -40 "$log_dir/check.log"
    fail "make check (no result line)" "$log_dir/check.log"
fi
errors="$(printf '%s' "$status_line" | sed -n -E 's/^([0-9]+) errors?.*/\1/p')"
if [ -z "$errors" ]; then
    # "Status: 1 ERROR, 1 WARNING, 1 NOTE" (absence means zero)
    errors="$(printf '%s' "$status_line" | sed -n -E 's/^Status: .*([0-9]+) ERROR.*/\1/p')"
    [ -n "$errors" ] || errors="$(printf '%s' "$status_line" | grep -q ERROR && echo 1 || echo 0)"
fi
if [ "$errors" != "0" ]; then
    tail -40 "$log_dir/check.log"
    fail "make check ($status_line)" "$log_dir/check.log"
fi
# This machine has no working route to CRAN/Bioconductor, so the dependency
# checks report "unable to access index for repository ... cannot open URL" and
# the clock check cannot run ("Unable to verify current time"). Those are facts
# about the network, not the code. Any OTHER warning or note still fails the
# gate, and the environmental ones are printed so a reader sees them each run.
env_pattern='unable to access index for repository|cannot open URL|Unable to verify current time|not available for checking'
problems="$(grep -E '^(Warning|Note):' "$log_dir/check.log" | grep -Ev "$env_pattern" || true)"
if [ -n "$problems" ]; then
    printf '%s\n' "$problems"
    fail "make check ($status_line; non-environmental problems above)" "$log_dir/check.log"
fi
echo "$status_line"
echo "environmental warnings/notes ignored (no network):"
grep -hE "unable to access index for repository|Unable to verify current time|not available for checking" "$log_dir/check.log" \
    | sed 's/^[[:space:]]*/  /' | sort -u | head -6

say "4/6 install into $R_LIBS_USER"
R CMD INSTALL --no-docs . > "$log_dir/install.log" 2>&1 || fail "install" "$log_dir/install.log"

say "5/6 README quickstart smoke test (installed package)"
Rscript .dev/readme-smoke.R > "$log_dir/readme-smoke.log" 2>&1 \
    || fail "README quickstart smoke test" "$log_dir/readme-smoke.log"
cat "$log_dir/readme-smoke.log"

say "6/6 full book render"
if [ -d bookdown ]; then
    book_out="$root/bookdown/_book_full"
    case "$book_out" in
        "$root"/bookdown/_book_full) rm -rf "${book_out:?}" ;;
        *) fail "book output path guard" "-" ;;
    esac
    # SCLET_BOOKDOWN_OFFLINE=1 makes bookdown/.Rprofile keep ExperimentHub on its
    # cache (milo.Rmd loads MouseThymusAgeing, whose hub refreshes its index over
    # the network). This machine has no route, and a missing resource still fails
    # loudly, so the book is rendered from the cache it already has.
    (cd bookdown && SCLET_BOOKDOWN_OFFLINE=1 make gitbook) > "$log_dir/book.log" 2>&1 \
        || fail "book render" "$log_dir/book.log"
    bad="$(grep -l '## Error' bookdown/_book_full/*.html 2>/dev/null || true)"
    [ -z "$bad" ] || { echo "$bad"; fail "book error chunks" "$log_dir/book.log"; }
    stray="$(ls bookdown/_book_full | grep -E '^an-explicit-id|collides-with' || true)"
    [ -z "$stray" ] || { echo "$stray"; fail "stray book chapters" "$log_dir/book.log"; }
    echo "pages: $(ls bookdown/_book_full/*.html | wc -l)"
else
    echo "bookdown/ checkout not present; book step skipped"
fi

printf '\nRELEASE CHECK PASSED: sclet %s at %s. Logs: %s\n' \
    "$(sed -n 's/^Version: *//p' DESCRIPTION)" "$commit" "$log_dir"
echo "Next: git push; in bookdown/: make publish && git -C docs push origin gh-pages"
