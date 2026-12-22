#!/usr/bin/env python3
"""Extract the analysis registry from the current sclet source.

Stage 0 of the 2026-12 redesign: transcribe reality into one table instead of
rewriting it. The output (inst/registry/analyses.R) is a *draft* to be audited
by hand; tests/testthat/test-registry-completeness.R keeps it honest from then
on.

Extraction rules, all of them mechanical:

  * an accessor is a top-level function that either calls
    sclet_get_analysis_by_type() itself, or delegates to another accessor;
  * its `type =` argument names the record type; delegation is resolved
    transitively, so `get_detest()` inheriting from `get_de()` still lands on
    a type;
  * a `has_*` function is paired with the getter of the same suffix;
  * a writer is a top-level function whose body calls sclet_set_state_record()
    or sclet_set_analysis_state(); the record type is its `type` argument;
  * an artifact is a name inside the `artifacts = list(...)` of a writer.

Usage:  python3 .dev/tools/extract-registry.py [--json out.json]

Read-only: it never writes into R/ or inst/ by itself.
"""

import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
R_DIR = ROOT / "R"

DEF_RE = re.compile(r"^([A-Za-z_.][A-Za-z0-9_.]*)\s*<-\s*function\s*\(", re.M)
ACCESSOR_RE = re.compile(r"^(get_|Get)[A-Za-z0-9_]*$")


def strip_noise(text):
    """Blank out strings and comments, keeping byte offsets stable."""
    out = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if c == "#":
            while i < n and text[i] != "\n":
                out.append(" ")
                i += 1
            continue
        if c in "\"'":
            quote = c
            out.append(" ")
            i += 1
            while i < n:
                if text[i] == "\\":
                    out.append("  ")
                    i += 2
                    continue
                out.append(" ")
                if text[i] == quote:
                    i += 1
                    break
                i += 1
            continue
        out.append(c)
        i += 1
    return "".join(out)


def match_paren(clean, start):
    depth = 0
    for i in range(start, len(clean)):
        if clean[i] == "(":
            depth += 1
        elif clean[i] == ")":
            depth -= 1
            if depth == 0:
                return i
    return -1


def split_top_args(clean, start, end):
    """Top-level comma split of a call's arguments; offsets index both texts."""
    pieces, depth, cur = [], 0, start + 1
    i = start + 1
    while i < end:
        c = clean[i]
        if c in "([{":
            depth += 1
        elif c in ")]}":
            depth -= 1
        elif c == "," and depth == 0:
            pieces.append((cur, i))
            cur = i + 1
        i += 1
    pieces.append((cur, end))
    return pieces


def call_arg_texts(raw, clean, fn_name):
    """(raw_arg_text,) tuples for every call to fn_name in this body."""
    out = []
    for m in re.finditer(re.escape(fn_name) + r"\s*\(", clean):
        open_paren = m.end() - 1
        close = match_paren(clean, open_paren)
        if close < 0:
            continue
        out.append([raw[a:b] for a, b in split_top_args(clean, open_paren, close)])
    return out


def named_arg(args, name):
    for a in args:
        m = re.match(r"\s*" + name + r"\s*=\s*", a, re.S)
        if m:
            return a[m.end():].strip()
    return None


def positional_arg(args, skip=0):
    for a in args:
        head = a.split("(")[0]
        if re.search(r"[^=<>!]=(?!=)", head):
            continue
        if skip:
            skip -= 1
            continue
        return a.strip()
    return None


def unquote(s):
    if s is None:
        return None
    s = s.strip()
    m = re.match(r'^["\'](.*)["\']$', s, re.S)
    return m.group(1) if m else s


def artifact_names(raw, clean):
    names = []
    for m in re.finditer(r"artifacts\s*=\s*list\s*\(", clean):
        open_paren = m.end() - 1
        close = match_paren(clean, open_paren)
        if close < 0:
            continue
        for a, b in split_top_args(clean, open_paren, close):
            mm = re.match(r"\s*([A-Za-z_.][A-Za-z0-9_.]*)\s*=", raw[a:b])
            if mm:
                names.append(mm.group(1))
    return names


def top_level_defs():
    """name -> {raw, clean, file} for every top-level function definition."""
    defs = {}
    order = []
    for path in sorted(R_DIR.glob("*.R")):
        raw = path.read_text(encoding="utf-8", errors="replace")
        clean = strip_noise(raw)
        hits = [(m.group(1), m.start()) for m in DEF_RE.finditer(clean)]
        for idx, (name, start) in enumerate(hits):
            end = hits[idx + 1][1] if idx + 1 < len(hits) else len(clean)
            if name in defs:                     # duplicate definition
                name = name + "#dup"
            defs[name] = {
                "raw": raw[start:end],
                "clean": clean[start:end],
                "file": path.name,
                "start": start,
            }
            order.append(name)
    return defs, order


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default=None)
    opts = ap.parse_args()

    defs, _ = top_level_defs()
    all_names = set(defs)

    accessors = {n for n in all_names if ACCESSOR_RE.match(n)}

    # direct type declarations. Three reading paths exist in the pre-redesign
    # source and all three are transcribed here so the table describes reality:
    #   sclet_get_analysis_by_type(object, type = "T", ...)   (newest)
    #   sclet_get_active_state(object, "T")                   (older hand-written)
    #   sclet_get_state_record(object, "T", ...)              (older hand-written)
    direct = {}
    TYPE_HELPERS = ("sclet_get_analysis_by_type", "sclet_get_active_state",
                    "sclet_get_state_record")
    for name in accessors:
        d = defs[name]
        args = None
        resolved_type = None
        for helper in TYPE_HELPERS:
            calls = call_arg_texts(d["raw"], d["clean"], helper)
            if not calls:
                continue
            for candidate in calls:
                typ = unquote(named_arg(candidate, "type"))
                if typ is None:
                    typ = unquote(positional_arg(candidate, skip=1))
                if typ and re.match(r"^[a-z_0-9]+$", typ):
                    args = candidate
                    resolved_type = typ
                    break
            if args is not None:
                break
        if args is None:
            continue
        direct[name] = {
            "get": name,
            "type": resolved_type,
            "legacy_key": unquote(named_arg(args, "legacy_key")),
            "legacy_state_type": unquote(named_arg(args, "legacy_state_type")),
            "default_id": unquote(named_arg(args, "default_id")),
            "default_method": named_arg(args, "default_method"),
            "method": unquote(named_arg(args, "method")),
            "analysis_key": unquote(named_arg(args, "analysis_key")),
            "file": d["file"],
        }

    # delegation edges: accessor -> other accessors called in its body
    edges = {}
    for name in accessors:
        d = defs[name]
        called = {m.group(1) for m in re.finditer(
            r"\b((?:get_|Get)[A-Za-z0-9_]*)\s*\(", d["clean"])}
        called.discard(name)
        edges[name] = called & all_names

    def resolve(name, depth=0):
        if name in direct:
            return direct[name]
        if depth > 6:
            return None
        for target in sorted(edges.get(name, ())):
            row = resolve(target, depth + 1)
            if row:
                inherited = dict(row)
                inherited["get"] = name
                inherited["delegates_to"] = target
                inherited["file"] = defs[name]["file"]
                return inherited
        return None

    rows = {}
    unresolved = []
    for name in sorted(accessors):
        row = resolve(name)
        if row is None:
            unresolved.append(name)
            continue
        rows[name] = row

    # pair has_*
    for name, row in rows.items():
        if name.startswith("get_"):
            hname = "has_" + name[len("get_"):]
            row["has"] = hname if hname in all_names else None
        else:
            row["has"] = None

    # writers
    writers = {}
    for name, d in defs.items():
        for fn in ("sclet_set_state_record", "sclet_set_analysis_state"):
            for args in call_arg_texts(d["raw"], d["clean"], fn):
                typ = unquote(named_arg(args, "type"))
                if typ is None:
                    typ = unquote(positional_arg(args, skip=1))
                if not typ or not re.match(r"^[a-z_0-9]+$", typ):
                    continue
                entry = writers.setdefault(name, {"type": typ, "artifacts": []})
                entry["type"] = typ
                entry["artifacts"] = sorted(set(artifact_names(d["raw"], d["clean"])))
                if typ == "type":
                    # sclet_set_analysis_state() passes `type = type` -- the
                    # helper's own parameter, not a record type.
                    del writers[name]

    by_type = {}
    for fn, info in writers.items():
        by_type.setdefault(info["type"], []).append(fn)

    for row in rows.values():
        row["run"] = sorted(set(by_type.get(row["type"], [])))
        found = set()
        for fn in row["run"]:
            found |= set(writers[fn]["artifacts"])
        row["artifacts"] = sorted(found)

    payload = {
        "accessors": [rows[k] for k in sorted(rows)],
        "unresolved_accessors": unresolved,
        "writers": {k: v for k, v in sorted(writers.items())},
        "types_in_use": sorted(set(
            [r["type"] for r in rows.values() if r["type"]] +
            [v["type"] for v in writers.values()])),
    }

    if opts.json:
        Path(opts.json).write_text(json.dumps(payload, indent=2), encoding="utf-8")
        print(f"wrote {opts.json}: {len(rows)} accessors, "
              f"{len(writers)} writers, {len(unresolved)} unresolved")
    else:
        json.dump(payload, sys.stdout, indent=2, default=str)
        sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
