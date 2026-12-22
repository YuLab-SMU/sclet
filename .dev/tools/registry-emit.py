#!/usr/bin/env python3
"""Emit inst/registry/analyses.R from the extraction JSON plus the hand audit.

Stage 0 of the 2026-12 redesign. The audit table below is the part a human owns:
accessor names, retirement flags and the order of `sclet_state_types()` cannot be
recovered from the source mechanically, because the source has four different
ways of reading a record and no single place that says which one is canonical.
"""
import json
import sys

# type -> (label, primary accessor, extra accessors, status)
AUDIT = {
    "preprocess": ("preprocessing", None, [], "active"),
    "reduction": ("dimensionality reduction", None, [], "active"),
    "graph": ("neighbour graph", "get_graph", [], "active"),
    "clustering": ("clustering", None, [], "active"),
    "annotation": ("cell-type annotation", "get_annotation", [], "retired"),
    "integration": ("batch integration", "get_integration", [], "active"),
    "trajectory": ("trajectory inference", "get_trajectory", ["get_cellrank"], "active"),
    "aggregation": ("metacell aggregation", "get_supercell", [], "active"),
    "milo": ("differential abundance", "get_milo", [], "active"),
    "sample_embedding": ("sample embedding", "get_sample_embedding", [], "active"),
    "sample_embedding_stability": ("sample embedding stability",
                                   "get_sample_embedding_stability", [], "active"),
    "sample_trajectory": ("sample-level trajectory", "get_sample_trajectory", [], "active"),
    "sample_trajectory_association": ("sample trajectory association",
                                      "get_sample_trajectory_association", [], "active"),
    "da": ("differential abundance (legacy)", None, [], "retired"),
    "communication": ("cell-cell communication", "get_cci",
                      ["get_cellchat", "get_cellphonedb", "get_nichenet"], "active"),
    "mapping": ("reference mapping", "get_mapping", [], "active"),
    "detest": ("differential expression", "get_detest", [], "active"),
    "enrichment": ("enrichment", "get_enrichment", [], "active"),
    "velocity": ("RNA velocity", "get_velocity", [], "active"),
    "scenic": ("regulon inference", "get_scenic", [], "active"),
    "geneset_scoring": ("gene-set scoring", "get_geneset_scoring", [], "active"),
    "spatial": ("spatial analysis", "get_spatial",
                ["get_colocalization", "get_spatial_niche"], "active"),
    "perturbation": ("in-silico perturbation", "get_perturbation", [], "active"),
    "priority": ("perturbation priority", "get_perturbation_priority", [], "active"),
    "rare_cells": ("rare-cell detection", "get_rare_cells", [], "active"),
    "multimodal": ("multimodal analysis", None, [], "active"),
    "cnv": ("copy-number inference", None, [], "active"),
    "malignancy": ("malignant-cell calling", "get_malignancy", [], "active"),
    "phenotype": ("phenotype association", None, [], "active"),
    "ai_evidence": ("AI evidence", None, [], "active"),
    "ai_design_confirmation": ("AI design confirmation", None, [], "active"),
    "design_audit": ("design audit", "GetDesignAudit", [], "active"),
    "normalization_check": ("normalization sensitivity", "GetNormalizationCheck", [], "active"),
    "composition_check": ("composition check", "GetCompositionCheck", [], "active"),
    "communication_compare": ("communication comparison",
                              "GetCommunicationComparison", [], "active"),
}

# Order is part of the existing contract: sclet_validate_state_type() lists
# these in this order in its error message.
ORDER = [
    "preprocess", "reduction", "graph", "clustering", "annotation", "integration",
    "trajectory", "aggregation", "milo", "sample_embedding",
    "sample_embedding_stability", "sample_trajectory",
    "sample_trajectory_association", "da", "communication", "mapping", "detest",
    "enrichment", "velocity", "scenic", "geneset_scoring", "spatial",
    "perturbation", "priority", "rare_cells", "multimodal", "cnv", "malignancy",
    "phenotype", "ai_evidence", "ai_design_confirmation", "design_audit",
    "normalization_check", "composition_check", "communication_compare",
]


def q(s):
    return 'NULL' if s is None else '"%s"' % s


def chr_c(items):
    if not items:
        return "character()"
    return "c(%s)" % ", ".join('"%s"' % i for i in items)


def main():
    data = json.load(open(sys.argv[1]))
    writers = {}
    for fn, info in data["writers"].items():
        writers.setdefault(info["type"], []).append(fn)
    artifacts = {}
    for fn, info in data["writers"].items():
        artifacts.setdefault(info["type"], set()).update(info["artifacts"])

    assert set(ORDER) == set(AUDIT), set(ORDER) ^ set(AUDIT)

    lines = []
    for t in ORDER:
        label, get, extra, status = AUDIT[t]
        lines.append(f'        {t} = list(')
        lines.append(f'            label = "{label}",')
        lines.append(f'            accessor = {q(get)},')
        lines.append(f'            extra_accessors = {chr_c(extra)},')
        lines.append(f'            writers = {chr_c(sorted(writers.get(t, [])))} ,')
        lines.append(f'            artifacts = {chr_c(sorted(artifacts.get(t, set())))},')
        if status != "active":
            lines.append(f'            status = "{status}"')
        else:
            lines.append('            status = "active"')
        lines.append('        ),')
    print("\n".join(lines).replace(") ,", "),"))


if __name__ == "__main__":
    main()
