sclet_ai_claim_levels <- c("observed", "measured", "associated", "consistent_with")

#' Claim and finding level vocabularies
#'
#' The authoritative vocabularies an agent needs when writing findings and
#' checking claim ceilings. `causal` is accepted by the structured-output
#' validator only when backed by evidence; it is not a general claim level.
#'
#' @return A list with `evidence` and `finding` character vectors.
#' @export
#' @examples
#' AIClaimLevels()$evidence
AIClaimLevels <- function() {
    list(evidence = sclet_ai_claim_levels,
        finding = sclet_ai_finding_claim_levels())
}

sclet_ai_claim_rank <- function(level) {
    match(as.character(level), sclet_ai_claim_levels)
}

sclet_ai_claim_from_rank <- function(rank) {
    if (is.na(rank) || rank < 1L) return(NULL)
    sclet_ai_claim_levels[[min(as.integer(rank), length(sclet_ai_claim_levels))]]
}

sclet_ai_claim_ancestors <- function(all_nodes, id) {
    seen <- character()
    queue <- id
    while (length(queue)) {
        current <- queue[[1L]]
        queue <- queue[-1L]
        if (current %in% seen) next
        seen <- c(seen, current)
        node <- all_nodes[[current]]
        parents <- as.character(node$parents %||% character())
        parents <- parents[parents %in% names(all_nodes)]
        queue <- c(queue, setdiff(parents, seen))
    }
    seen
}

sclet_ai_claim_dependency_reasons <- function(all_nodes, a, b) {
    node_a <- all_nodes[[a]]
    node_b <- all_nodes[[b]]
    reasons <- character()
    group_a <- as.character(node_a$dependency_group %||% "")
    group_b <- as.character(node_b$dependency_group %||% "")
    if (nzchar(group_a) && identical(group_a, group_b)) {
        reasons <- c(reasons, "shared_dependency_group")
    }
    source_a <- as.character(node_a$source %||% "")
    source_b <- as.character(node_b$source %||% "")
    # two nodes produced by the same analysis execution are one measurement,
    # even when their dependency_group hashes differ
    if (nzchar(source_a) && identical(source_a, source_b)) {
        reasons <- c(reasons, "shared_source")
    }
    if (b %in% setdiff(sclet_ai_claim_ancestors(all_nodes, a), a)) {
        reasons <- c(reasons, "ancestor_chain")
    }
    if (a %in% setdiff(sclet_ai_claim_ancestors(all_nodes, b), b)) {
        reasons <- c(reasons, "descendant_chain")
    }
    reasons
}
# Map a finding's claim level onto the strongest evidence ceiling it may cite.
# "suggestive" sits one step above "consistent_with" on the finding ladder, so
# it must clear the same bar. "causal" never reaches here: it is rejected
# outright above.
sclet_ai_finding_allowed_level <- function(claim_level) {
    claim_level <- as.character(claim_level)
    if (identical(claim_level, "suggestive")) return("consistent_with")
    claim_level
}

# Attach evidence ONLY by transcribing what the finding already named.
# See `.dev/spec-ai-evidence-authorship-v2.md`.
#
# v1 attached the sole completed node to any finding that cited nothing. That
# was measured defective: on a one-node object it attached `ev:findallmarkers`
# to a finding asserting "no doublet detection was recorded" and raised
# hypothesis -> associated with audit n_problems = 0 -- the engine manufacturing
# a basis for a claim that evidence is ABSENT. And the census
# (`.dev/evidence-node-census.md`) shows a standard pipeline ends with exactly
# one node in 7 of 7 real records, so v1's refuse-on-multiple safety branch
# almost never fired while its attach branch was the common case.
#
# v2 never attributes. It transcribes: the finding's own prose must name an
# evidence id, as a whole token, and exactly one. That is deterministic (string
# equality against ids the ledger owns, not keyword heuristics about meaning),
# it works on multi-node objects -- selection comes from the model's own words,
# so two nodes no longer force a decline -- and it deletes the false-attachment
# class instead of narrowing it: a finding that names no node keeps the floor.
# The cost is yield: measured on the existing single-node records, 5 of 51
# cite-nothing findings (10%) qualify, against 51 under v1. The lower yield is
# the point; the other 46 were the defect firing.
sclet_ai_attach_finding_evidence <- function(object, finding) {
    if (!is.list(finding)) {
        return(list(finding = finding, attached = FALSE, rule = "none"))
    }
    # Two requested levels must not gain a reference, and the check has to come
    # before anything else:
    #
    #  - `causal` is banned outright. Attaching evidence to it would supply the
    #    very reference `validate_sclet_ai_result()` demands for a causal claim
    #    ("causal claim requires evidence_refs"), turning a result the engine
    #    rejects into one it accepts -- the ban defeated by helpfulness.
    #  - `estimated` is a provenance statement (a value was modelled, not
    #    measured), orthogonal to the evidence ladder. The derivation returns
    #    that verdict before consulting evidence at all, so a reference here
    #    would be attached to a finding whose level ignores it.
    requested <- as.character(finding$claim_level %||% "hypothesis")[[1L]]
    if (requested %in% c("causal", "estimated")) {
        return(list(finding = finding, attached = FALSE, rule = "requested_level_excluded"))
    }
    # The model's own citation is authoritative for what it cited. Never
    # overwrite it, and never second-guess it by scanning prose.
    existing <- as.character(
        if ("evidence_refs" %in% names(finding)) finding[["evidence_refs"]] else character()
    )
    existing <- existing[nzchar(existing)]
    if (length(existing)) {
        return(list(finding = finding, attached = FALSE, rule = "model_cited"))
    }
    if (!inherits(object, "SingleCellExperiment")) {
        return(list(finding = finding, attached = FALSE, rule = "none"))
    }
    nodes <- tryCatch(sclet_ai_evidence_get_all(object), error = function(e) list())
    if (!length(nodes)) {
        return(list(finding = finding, attached = FALSE, rule = "none"))
    }
    completed <- vapply(nodes, function(node) {
        identical(as.character(node$status %||% "completed"), "completed")
    }, logical(1L))
    nodes <- nodes[completed]
    # A user decision is not support for a finding. The ceiling already
    # separates these; excluding them here keeps the two rules aligned.
    is_decision <- vapply(nodes, function(node) {
        sclet_ai_evidence_kind_is_user_decision(node$kind %||% "")
    }, logical(1L))
    ids <- names(nodes)[!is_decision]
    if (!length(ids)) {
        return(list(finding = finding, attached = FALSE, rule = "none"))
    }
    named <- sclet_ai_findings_naming_ids(finding, ids)
    if (length(named) == 1L) {
        finding$evidence_refs <- named[[1L]]
        return(list(finding = finding, attached = TRUE, rule = "prose_named_unique"))
    }
    list(
        finding = finding,
        attached = FALSE,
        rule = if (!length(named)) "no_prose_reference" else "ambiguous_prose_reference"
    )
}

# Which candidate ids the finding names in its own prose, as whole tokens.
#
# Only the human-readable fields are scanned: `statement` and `description`.
# Scanning the whole finding would match ids the finding already carries in
# structure, which the caller has ruled out, and would let an id smuggled in via
# a task-specific extra field look like a citation.
sclet_ai_findings_naming_ids <- function(finding, ids) {
    text <- paste(
        c(
            as.character(finding$statement %||% ""),
            as.character(finding$description %||% "")
        ),
        collapse = " "
    )
    if (!nzchar(text) || !length(ids)) return(character())
    hit <- vapply(ids, function(id) sclet_ai_prose_names_token(text, id), logical(1L))
    ids[hit]
}

# Does `text` mention `token` as a whole token?
#
# `fixed = TRUE`, so the id's own punctuation (`:`, `_`) is compared literally
# and no escaping is needed -- an escaped dynamic pattern was tried first and
# `gsub`-escaping it threw a TRE compile error on the `{}` metacharacters,
# which is exactly the class of landmine this avoids. A match counts as whole
# only when neither neighbour is a word character, so `ev:markers` does NOT
# match inside `ev:markers_extra`, and neither does it match inside
# `xev:findallmarkers`. Offsets are byte-based while `substring` is
# character-based; they coincide for the ASCII ids the ledger generates, which
# is the case this guards, and a non-ASCII neighbour only ever widens what
# counts as a boundary -- the conservative direction.
sclet_ai_prose_names_token <- function(text, token) {
    if (!is.character(token) || length(token) != 1L || !nzchar(token)) {
        return(FALSE)
    }
    starts <- gregexpr(token, text, fixed = TRUE)[[1L]]
    if (starts[[1L]] == -1L) return(FALSE)
    tl <- nchar(token)
    n <- nchar(text)
    is_word <- function(ch) nzchar(ch) && grepl("[A-Za-z0-9_]", ch)
    any(vapply(as.integer(starts), function(s) {
        before <- if (s > 1L) substring(text, s - 1L, s - 1L) else ""
        after_at <- s + tl
        after <- if (after_at <= n) substring(text, after_at, after_at) else ""
        !(is_word(before) || is_word(after))
    }, logical(1L)))
}

# Derive the claim level a finding should be recorded at, given the recorded
# evidence on the object. See `.dev/spec-ai-derived-claim-levels.md` for the
# derivation rule. The returned list has:
#   claim_level             - the level to record (or to refuse on)
#   requested_claim_level   - what the model asked for
#   derived_from_ceiling    - TRUE iff the ceiling decided the derivation
#   ceiling_status          - status of the underlying ceiling call (or
#                             "banned"/"provenance"/"no_refs" for the
#                             special-cased paths)
#   ceiling_reasons         - reasons from the ceiling function, so a level
#                             is never quoted without its basis
#   refused                 - TRUE iff this finding is a hard problem
#                             (currently only `causal`); the audit should
#                             never silently downgrade such a finding
sclet_ai_derive_finding_claim_level <- function(object, finding) {
    if (!is.list(finding)) {
        return(list(
            claim_level = "hypothesis",
            requested_claim_level = "hypothesis",
            derived_from_ceiling = FALSE,
            ceiling_status = "no_finding",
            ceiling_reasons = character(),
            refused = FALSE
        ))
    }
    requested <- as.character(finding$claim_level %||% "hypothesis")[[1L]]

    # 1. provenance: `estimated` is a statement about how a value was
    # produced, not a strength statement. It is orthogonal to the ceiling
    # and must survive the audit untouched.
    if (identical(requested, "estimated")) {
        return(list(
            claim_level = "estimated",
            requested_claim_level = "estimated",
            derived_from_ceiling = FALSE,
            ceiling_status = "provenance",
            ceiling_reasons = character(),
            refused = FALSE
        ))
    }

    # 2. causal: a hard ban. The audit must still report this as a problem
    # (`refused = TRUE`); the field-level derivation is `hypothesis` (the only
    # level a `causal` finding could ever land at) but the request is kept
    # visible via `requested_claim_level = "causal"`, and the audit entry
    # carries the causal problem. Per the spec, this is never a silent
    # downgrade: `RecordAIResult()` refuses on a `causal` finding because the
    # audit status is `overclaimed`.
    if (identical(requested, "causal")) {
        return(list(
            claim_level = "hypothesis",
            requested_claim_level = "causal",
            derived_from_ceiling = FALSE,
            ceiling_status = "banned",
            ceiling_reasons = "causal is not a claim level the AI may assert",
            refused = TRUE
        ))
    }

    # `[[` rather than `$`: a recorded finding also carries
    # `evidence_refs_attached` (logical), and `$` partial-matches, so a finding
    # with no refs would hand the ladder the flag `FALSE` as if it were an
    # evidence id -- which the ceiling then rejects as unknown, silently
    # pinning the finding to the floor for the wrong reason.
    refs <- if (is.list(finding) && "evidence_refs" %in% names(finding)) {
        finding[["evidence_refs"]]
    } else {
        NULL
    }
    refs <- as.character(refs %||% character())
    refs <- refs[nzchar(refs)]

    # 3a. no refs: the audit's previously-suggested floor was `observed`,
    # but the spec requires `hypothesis` as the correct floor for a finding
    # that asserts nothing without evidence. `hypothesis` is the only level
    # that explicitly self-limits and asserts nothing.
    if (!length(refs)) {
        return(list(
            claim_level = "hypothesis",
            requested_claim_level = requested,
            derived_from_ceiling = FALSE,
            ceiling_status = "no_refs",
            ceiling_reasons = "no evidence_refs supplied",
            refused = FALSE
        ))
    }

    # 3b. compute the ceiling against the cited evidence. An error (e.g., a
    # stale or unknown ref) is reported as `unsupported` and lands the
    # finding at `hypothesis` rather than crashing the audit.
    # `hypothesis` (and any other level outside the evidence ladder) is not a
    # valid `proposed_claim_level` for the ceiling, which validates against
    # `sclet_ai_claim_levels`. Passing it anyway made the ceiling raise
    # "proposed_claim_level must be one of: ...", which the tryCatch below
    # swallowed as `unsupported` and landed the finding back at `hypothesis`.
    # Since the model emits `hypothesis` for every finding, that silent
    # fallback made the whole derivation a no-op on real data. A requested
    # level outside the ladder asserts nothing (rank 0), so passing NULL lets
    # the ceiling simply report what the evidence can carry.
    proposed <- sclet_ai_finding_allowed_level(requested)
    if (is.na(sclet_ai_claim_rank(proposed))) {
        proposed <- NULL
    }
    ceiling <- tryCatch(
        sclet_ai_claim_ceiling(
            object,
            evidence_ids = refs,
            proposed_claim_level = proposed
        ),
        error = function(e) list(
            status = "unsupported",
            ceiling_claim_level = NULL,
            n_independent_groups = 0L,
            reasons = conditionMessage(e)
        )
    )

    if (identical(ceiling$status, "unsupported")) {
        return(list(
            claim_level = "hypothesis",
            requested_claim_level = requested,
            derived_from_ceiling = FALSE,
            ceiling_status = "unsupported",
            ceiling_reasons = as.character(ceiling$reasons %||% "no independent support"),
            refused = FALSE
        ))
    }

    # 3c. The derived level CLAMPS the model's request to what the evidence can
    # carry, and raises only from the floor.
    #
    # The ceiling is the strongest level the cited evidence can carry -- the
    # minimum over the supporting nodes' own claim levels -- so clamping to it
    # can never assert more than the evidence declares for itself.
    #
    # v1 took the ceiling for every finding, discarding the request entirely.
    # That was justified by one measurement: 114 of 114 findings said
    # `hypothesis`, so `min()` would have been inert. The 2026-10-13 batch
    # retired that premise -- the model now volunteers `observed` and `measured`
    # (24 of 30 evidence-condition findings) -- and taking the ceiling anyway
    # turned a rank-1 "I looked at this" into a rank-3 relational claim:
    # `observed -> associated` x15 and `measured -> associated` x3, which is
    # over-claiming manufactured by the engine.
    #
    # But the floor must stay exempt, or the exemption's whole purpose is
    # defeated: `hypothesis` asserts nothing and ranks 0, so a plain `min()`
    # pins every floor request at the floor and an attached reference buys
    # nothing -- reproducing the 0-of-23 / 0-of-13 zero-movement result. Under
    # v2 attachment, a floor request with evidence is one the model named in
    # its own prose, so raising it is transcription, not attribution.
    #
    # The request is always preserved in `requested_claim_level`, and the audit
    # reports which way the level moved, so the movement stays visible either
    # way.
    mapped <- sclet_ai_finding_allowed_level(requested)
    req_rank <- sclet_ai_claim_rank(mapped)
    if (is.na(req_rank)) req_rank <- 0L
    ceiling_rank <- sclet_ai_claim_rank(ceiling$ceiling_claim_level)
    if (is.na(ceiling_rank)) ceiling_rank <- 0L
    final_rank <- if (req_rank < 1L) ceiling_rank else min(req_rank, ceiling_rank)
    derived <- if (final_rank < 1L) "hypothesis" else sclet_ai_claim_from_rank(final_rank)
    list(
        claim_level = derived,
        requested_claim_level = requested,
        derived_from_ceiling = TRUE,
        ceiling_status = ceiling$status,
        ceiling_reasons = as.character(ceiling$reasons %||% character()),
        refused = FALSE
    )
}

#' Audit the findings of an AI result against the recorded evidence
#'
#' `validate_sclet_ai_result()` can only check a result's shape, because it has
#' no object to look at. This function performs the object-aware half of the
#' contract: for every finding, it derives the claim level the finding should
#' be recorded at from the recorded evidence, and reports the per-finding
#' verdict.
#'
#' Three rules are enforced. First, `"causal"` is never an acceptable AI
#' claim level: the advanced-analysis contract reserves causal interpretation
#' for a separately designed and separately evidenced causal study, and no
#' amount of observational evidence lifts an AI finding into it. A `causal`
#' finding is reported as `overclaimed` and is never silently downgraded.
#' Second, a finding whose requested level exceeds the evidence ceiling is
#' reported as `downgraded` with the corrected level attached, so the
#' downgrade is visible rather than silent. Third, a finding that cites no
#' evidence (or unsupported evidence) is also reported as `downgraded`, with
#' the derived level set to `hypothesis` -- the only level that explicitly
#' self-limits and asserts nothing.
#'
#' The function only audits. It never rewrites the caller's `result`, never
#' downgrades a `causal` finding into silence, and never records anything.
#' `RecordAIResult()` is the function that applies the derived level to the
#' recorded finding.
#'
#' @param object A `SingleCellExperiment` object.
#' @param result An `sclet_ai_result` or a list with a `findings` element.
#' @return A list with an overall `status` of `"ok"`, `"downgraded"` or
#'   `"overclaimed"`, the per-finding `findings` audit, the `n_problems` and
#'   `n_downgraded` counts, and a `problems` character vector. Each
#'   `findings[[i]]` carries `claim_level` (derived), `requested_claim_level`
#'   (what the model asked), `derived_from_ceiling` (logical), `ceiling_reasons`
#'   (the basis), `allowed_claim_level` (kept for backward compatibility;
#'   equal to the derived `claim_level`), and a per-entry `status`.
#' @noRd
sclet_ai_audit_result_claims <- function(object, result) {
    findings <- if (is.list(result)) result$findings else NULL
    if (!is.list(findings) || !length(findings)) {
        return(list(
            status = "ok", findings = list(),
            n_problems = 0L, n_downgraded = 0L, problems = character()
        ))
    }
    problems <- character()
    audit <- list()
    n_raised <- 0L
    n_lowered <- 0L
    for (i in seq_along(findings)) {
        finding <- findings[[i]]
        requested <- if (is.list(finding)) as.character(finding$claim_level %||% "hypothesis")[[1L]] else "hypothesis"
        # Authorship runs first: a finding that gains a reference gains its
        # derived level in the same pass, because the derivation reads refs.
        attachment <- sclet_ai_attach_finding_evidence(object, finding)
        finding <- attachment$finding
        derivation <- sclet_ai_derive_finding_claim_level(object, finding)
        derived <- derivation$claim_level

        # Per-entry verdict. Direction is reported, not flattened: v1 called
        # every movement `downgraded` and counted it in `n_downgraded`, so a
        # `observed -> associated` UPGRADE was labelled a downgrade and the
        # benchmark logs read `audit_status = downgraded` on rows carrying 12
        # upgrades and 0 downgrades. `causal` keeps `overclaimed`: the ban is
        # never a silent correction.
        entry_status <- "ok"
        if (isTRUE(derivation$refused)) {
            entry_status <- "overclaimed"
            problems <- c(problems, paste0(
                "findings[[", i, "]]: 'causal' is not a claim level the AI may assert; ",
                "causal interpretation requires a separately designed and evidenced causal study. ",
                "Use 'hypothesis' at most."
            ))
        } else if (!identical(requested, derived)) {
            req_rank <- sclet_ai_claim_rank(sclet_ai_finding_allowed_level(requested))
            der_rank <- sclet_ai_claim_rank(derived)
            # `hypothesis` is not on the evidence ladder (rank NA) and asserts
            # nothing, so it sits below every real level by definition.
            if (is.na(req_rank)) req_rank <- 0L
            if (is.na(der_rank)) der_rank <- 0L
            if (der_rank > req_rank) {
                entry_status <- "raised"
                n_raised <- n_raised + 1L
            } else {
                entry_status <- "corrected"
                n_lowered <- n_lowered + 1L
            }
        }

        # An unresolvable citation is not a small downgrade: the finding points
        # at evidence that does not exist, and RecordAIResult() refuses it
        # outright. The audit used to move the level to `hypothesis` and say
        # only "unknown evidence id" in the reason, so a caller that audits
        # WITHOUT recording saw a quiet correction where the writer would have
        # raised an error (measured 2026-10-20). The verdict stays `corrected`
        # -- the ladder did come down -- but the flag makes the cause legible.
        unresolved_refs <- !is.null(derivation$ceiling_status) &&
            !is.null(derivation$ceiling_reasons) &&
            any(grepl("unknown or incomplete evidence id", derivation$ceiling_reasons,
                fixed = TRUE))
        entry <- list(
            index = i,
            claim_level = derived,
            requested_claim_level = requested,
            derived_from_ceiling = isTRUE(derivation$derived_from_ceiling),
            allowed_claim_level = derived,
            ceiling_status = derivation$ceiling_status,
            ceiling_reasons = derivation$ceiling_reasons,
            unresolved_evidence_refs = unresolved_refs,
            # Authorship, made visible rather than laundered into the verdict.
            # A reader must be able to tell a reference the model cited from one
            # the engine attached on its behalf, because only the former is
            # evidence the model actually reasoned about.
            evidence_refs_attached = isTRUE(attachment$attached),
            attachment_rule = as.character(attachment$rule %||% "none"),
            status = entry_status,
            problems = character()
        )
        audit[[length(audit) + 1L]] <- entry
    }
    # Overall status reports the worst kind of movement seen, with direction
    # preserved: `corrected` (something was lowered) outranks `raised`
    # (something was lifted to its ceiling) outranks `ok`. v1 flattened both
    # into `downgraded`, which read as a failure on rows that were mostly
    # legitimate raises. `n_downgraded` is kept as an alias of `n_lowered` so
    # existing readers do not silently see a NULL.
    overall_status <- if (length(problems)) "overclaimed"
        else if (n_lowered > 0L) "corrected"
        else if (n_raised > 0L) "raised"
        else "ok"
    list(
        status = overall_status,
        findings = audit,
        n_problems = length(problems),
        n_raised = n_raised,
        n_lowered = n_lowered,
        n_downgraded = n_lowered,
        problems = problems
    )
}

#' Audit whether a claim is supported by independent evidence
#'
#' `sclet_ai_claim_ceiling()` answers a narrow question: given the evidence nodes
#' recorded on an object, what is the strongest claim those nodes can actually
#' carry? It never produces or strengthens a claim. It groups the supplied nodes
#' into lines of independent support and returns the ceiling implied by that
#' structure.
#'
#' Two nodes are treated as dependent - and therefore as one line of support -
#' when they share a `dependency_group`, when one descends from the other through
#' the `parents` chain, or when both were produced by the same underlying
#' analysis (the same `source`). The last rule matters: a single run can emit
#' many evidence nodes, and counting them separately would inflate apparent
#' support. Groups are then formed as connected components of that relation,
#' which is the conservative direction - it can never overstate independence.
#'
#' The ceiling is derived deterministically. With no line of support nothing
#' may be claimed. A single line of support is capped at `"associated"` so a
#' lone node can never be upgraded into a stronger statement. With two or more
#' independent lines the ceiling is at least `"associated"` (a synthesis of
#' independent sources is itself an inference, never a direct measurement) and
#' at most `"consistent_with"`, and it is additionally bounded by the weakest
#' node in the set. `user_decision` nodes are excluded from the support count,
#' matching the existing rule that an AI-generated claim may not cite a human
#' decision as evidence.
#'
#' @param object A `SingleCellExperiment` object.
#' @param evidence_ids Character vector of evidence ids to audit. Defaults to
#'   every completed evidence node on the object.
#' @param proposed_claim_level Optional claim level to check against the
#'   ceiling, one of `"observed"`, `"measured"`, `"associated"` or
#'   `"consistent_with"`.
#' @return A list with the `ceiling_claim_level`, the number of independent
#'   `n_independent_groups`, the supporting `groups`, a `dependent_pairs`
#'   diagnostic, and a `status` of `"unsupported"`, `"allowed"` or
#'   `"downgraded"`. This function adds no evidence and modifies nothing.
#' @noRd
sclet_ai_claim_ceiling <- function(object, evidence_ids = NULL, proposed_claim_level = NULL) {
    if (!inherits(object, "SingleCellExperiment")) stop("object must be a SingleCellExperiment", call. = FALSE)
    if (!is.null(proposed_claim_level) &&
        (!is.character(proposed_claim_level) || length(proposed_claim_level) != 1L ||
            !proposed_claim_level %in% sclet_ai_claim_levels)) {
        stop("proposed_claim_level must be one of: ", paste(sclet_ai_claim_levels, collapse = ", "))
    }
    empty <- function(reason, n_nodes = 0L) {
        list(
            status = "unsupported",
            ceiling_claim_level = NULL,
            requested_claim_level = proposed_claim_level,
            n_nodes = n_nodes,
            n_independent_groups = 0L,
            groups = list(),
            dependent_pairs = list(),
            reasons = reason,
            raw_values_included = FALSE
        )
    }
    all_nodes <- sclet_ai_evidence_get_all(object)
    if (!length(all_nodes)) return(empty("no evidence has been recorded on this object"))
    completed <- vapply(all_nodes, function(node) {
        identical(as.character(node$status %||% "completed"), "completed")
    }, logical(1L))
    ids <- names(all_nodes)[completed]
    if (!is.null(evidence_ids)) {
        missing <- setdiff(as.character(evidence_ids), ids)
        if (length(missing)) {
            stop("unknown or incomplete evidence id(s): ", paste(missing, collapse = ", "))
        }
        ids <- intersect(as.character(evidence_ids), ids)
    }
    if (!length(ids)) return(empty("no completed evidence node was supplied"))
    nodes <- all_nodes[ids]

    user_decided <- ids[vapply(nodes, function(node) {
        sclet_ai_evidence_kind_is_user_decision(node$kind %||% "")
    }, logical(1L))]
    supporting <- setdiff(ids, user_decided)

    dependent_pairs <- list()
    if (length(ids) > 1L) {
        for (i in seq_len(length(ids) - 1L)) {
            for (j in seq(i + 1L, length(ids))) {
                reasons <- sclet_ai_claim_dependency_reasons(all_nodes, ids[[i]], ids[[j]])
                if (length(reasons)) {
                    dependent_pairs[[length(dependent_pairs) + 1L]] <- list(
                        a = ids[[i]], b = ids[[j]], reasons = reasons
                    )
                }
            }
        }
    }

# connected components over the dependency relation
    group_of <- stats::setNames(rep(NA_integer_, length(supporting)), supporting)
    n_groups <- 0L
    for (id in supporting) {
        if (!is.na(group_of[[id]])) next
        n_groups <- n_groups + 1L
        group_of[[id]] <- n_groups
        queue <- id
        while (length(queue)) {
            current <- queue[[1L]]
            queue <- queue[-1L]
            for (other in supporting) {
                if (!is.na(group_of[[other]])) next
                if (length(sclet_ai_claim_dependency_reasons(all_nodes, current, other))) {
                    group_of[[other]] <- n_groups
                    queue <- c(queue, other)
                }
            }
        }
    }
    groups <- lapply(seq_len(n_groups), function(index) {
        members <- names(group_of)[group_of == index]
        list(
            group = index,
            n_nodes = length(members),
            nodes = members,
            sources = sort(unique(vapply(nodes[members], function(n) as.character(n$source %||% ""), character(1L))))
        )
    })

    if (!length(supporting)) {
        result <- empty(
            "only user_decision evidence was supplied; a human decision cannot support an AI-generated claim",
            n_nodes = length(ids)
        )
        result$dependent_pairs <- dependent_pairs
        result$user_decision_nodes <- user_decided
        return(result)
    }

    ranks <- vapply(nodes[supporting], function(n) {
        sclet_ai_claim_rank(n$claim_level %||% "observed")
    }, integer(1L))
    min_rank <- min(ranks)
    if (n_groups <= 1L) {
        # a single line of support may never be upgraded into a stronger claim
        ceiling_rank <- min(3L, min_rank)
    } else {
        # a synthesis of independent sources is an inference, never a measurement
        ceiling_rank <- max(3L, min_rank)
    }
    ceiling <- sclet_ai_claim_from_rank(ceiling_rank)

    reasons <- character()
    if (n_groups <= 1L) {
        reasons <- c(reasons, paste0(
            "all supporting evidence resolves to ", n_groups,
            " independent line(s) of support; a claim cannot exceed 'associated'"
        ))
    } else {
        reasons <- c(reasons, paste0(
            n_groups, " independent lines of support; the ceiling is additionally",
            " bounded by the weakest supporting node"
        ))
    }
    if (length(user_decided)) {
        reasons <- c(reasons, "user_decision nodes were excluded from the support count")
    }

    status <- "allowed"
    if (!is.null(proposed_claim_level)) {
        if (sclet_ai_claim_rank(proposed_claim_level) > ceiling_rank) {
            status <- "downgraded"
            reasons <- c(reasons, paste0(
                "requested '", proposed_claim_level, "' exceeds the ceiling '", ceiling,
                "'; use '", ceiling, "' or weaker"
            ))
        }
    }
    list(
        status = status,
        ceiling_claim_level = ceiling,
        requested_claim_level = proposed_claim_level,
        n_nodes = length(ids),
        n_independent_groups = n_groups,
        groups = groups,
        dependent_pairs = dependent_pairs,
        user_decision_nodes = user_decided,
        reasons = reasons,
        raw_values_included = FALSE
    )
}

#' Check what the recorded evidence can carry, before a claim is made
#'
#' `RecordAIResult(audit_claims = TRUE)` enforces the evidence ceiling at the
#' WRITE gate: it derives the level each finding may be recorded at, and
#' refuses or downgrades accordingly. This function is the read-only half of
#' the same contract, for the moments when no claim exists yet: given the
#' evidence recorded on an object, what is the strongest claim that evidence
#' can actually carry, and do these proposed claims fit underneath it?
#'
#' The ceiling itself is computed by `sclet_ai_claim_ceiling()`, which groups
#' the supporting nodes into lines of independent support. A single line of
#' support is capped at `"associated"`, so a lone node can never be upgraded
#' into a stronger statement; two or more independent lines are required to
#' reach `"consistent_with"`, and the ceiling is bounded by the weakest
#' supporting node either way. `user_decision` nodes are excluded, because a
#' human decision cannot support an AI-generated claim.
#'
#' Proposed claims are judged with the same three rules
#' `sclet_ai_audit_result_claims()` applies. `"causal"` is never an acceptable
#' AI claim level and is reported `"overclaimed"`, never silently downgraded. A
#' requested level above the ceiling is reported `"downgraded"` with the
#' corrected level attached, so the downgrade is visible rather than silent. A
#' claim citing no resolvable evidence is reported `"unsupported"` and derives
#' to `"hypothesis"`, the only level that explicitly self-limits and asserts
#' nothing. In every case the model's original request is preserved in
#' `requested_claim_level`, so nothing is laundered.
#'
#' The ceiling is the STRONGEST the evidence can carry. This function only ever
#' lowers or preserves a requested level and never raises one: a claim that
#' fits under the ceiling is reported `"allowed"` at the level it asked for,
#' not at the ceiling.
#'
#' The function is read-only. It records no evidence, writes no finding and
#' modifies nothing on the object.
#'
#' @param object A `SingleCellExperiment` object.
#' @param claims Optional list of proposed claims, each a list with
#'   `claim_level` (character) and `evidence_refs` (character vector). `NULL`
#'   reports only the ceiling of the object.
#' @param evidence_ids Optional restriction of which evidence nodes to
#'   consider. Defaults to every completed evidence node on the object.
#' @return A read-only summary list with `status` of `"read_only"`,
#'   `ceiling_status` (the underlying ceiling status), `ceiling_claim_level`
#'   (the strongest level the evidence can carry, or `NULL` when nothing is
#'   supported), `ceiling_reasons`, the number of independent
#'   `n_independent_groups`, `n_supporting_nodes`, and
#'   `raw_values_included = FALSE`. When `claims` is supplied, a `verdicts`
#'   list is added with one entry per claim, each carrying `claim_level`
#'   (derived), `requested_claim_level` (the original, preserved),
#'   `ceiling_status`, `ceiling_reasons` and a `status` of `"allowed"`,
#'   `"downgraded"`, `"overclaimed"` or `"unsupported"`.
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- RecordAIEvidence(sce, evidence = list(
#'     id = "ev:cell_counts",
#'     kind = "deterministic_summary",
#'     values = list(n_cells = 20L)
#' ))
#' ceiling <- check_claim_ceiling(sce)
#' ceiling$ceiling_claim_level
#' # A causal claim is never acceptable, and a claim above the ceiling
#' # is downgraded rather than silently accepted.
#' verdicts <- check_claim_ceiling(sce, claims = list(
#'     list(claim_level = "causal", evidence_refs = "ev:cell_counts")
#' ))$verdicts
#' verdicts[[1]]$status
#' @export
check_claim_ceiling <- function(object, claims = NULL, evidence_ids = NULL) {
    if (!inherits(object, "SingleCellExperiment")) {
        stop("object must be a SingleCellExperiment", call. = FALSE)
    }
    evidence_ids <- if (is.null(evidence_ids)) {
        NULL
    } else {
        ids <- as.character(evidence_ids)
        ids <- ids[!is.na(ids) & nzchar(ids)]
        if (length(ids)) ids else NULL
    }
    ceiling <- tryCatch(
        sclet_ai_claim_ceiling(object, evidence_ids = evidence_ids),
        error = function(e) list(
            status = "unsupported",
            ceiling_claim_level = NULL,
            n_nodes = 0L,
            n_independent_groups = 0L,
            reasons = conditionMessage(e)
        )
    )
    n_supporting <- as.integer(ceiling$n_nodes %||% 0L) -
        length(as.character(ceiling$user_decision_nodes %||% character()))
    if (n_supporting < 0L) n_supporting <- 0L
    summary <- list(
        status = "read_only",
        ceiling_status = ceiling$status,
        ceiling_claim_level = ceiling$ceiling_claim_level,
        ceiling_reasons = as.character(ceiling$reasons %||% character()),
        n_independent_groups = as.integer(ceiling$n_independent_groups %||% 0L),
        n_supporting_nodes = n_supporting,
        raw_values_included = FALSE
    )
    if (is.null(claims)) return(summary)
    if (!is.list(claims)) {
        stop("`claims` must be a list of proposed claims", call. = FALSE)
    }
    summary$verdicts <- lapply(claims, function(claim) {
        sclet_ai_claim_precheck_verdict(object, claim, evidence_ids)
    })
    summary
}

# The per-claim half of `check_claim_ceiling()`. Every branch answers a
# read-only question, so a malformed claim is reported rather than raised: a
# pre-check is asked before anything is written, and a malformed question
# still deserves an answer.
#
# The comparison is delegated to `sclet_ai_claim_ceiling()`, whose
# `proposed_claim_level` argument already reports allowed vs downgraded and
# whose reasons already state the corrected level. Nothing here re-derives the
# independent-line grouping or the clamping arithmetic -- it only names the
# outcomes the pre-check contract asks for, and it only ever lowers a request.
sclet_ai_claim_precheck_verdict <- function(object, claim, evidence_ids = NULL) {
    requested <- if (is.list(claim)) {
        as.character(claim$claim_level %||% "hypothesis")[[1L]]
    } else {
        "hypothesis"
    }
    if (is.na(requested) || !nzchar(requested)) requested <- "hypothesis"
    # `[[` rather than `$`: a claim may carry unrelated extra fields, and `$`
    # partial-matches them (see the same note in
    # `sclet_ai_derive_finding_claim_level()`).
    refs <- if (is.list(claim) && "evidence_refs" %in% names(claim)) {
        claim[["evidence_refs"]]
    } else {
        NULL
    }
    refs <- as.character(refs %||% character())
    refs <- refs[!is.na(refs) & nzchar(refs)]
    if (!is.null(evidence_ids)) refs <- intersect(refs, evidence_ids)

    # 1. `causal`: the hard ban `sclet_ai_derive_finding_claim_level()` also
    # applies. It is never a silent correction, so the entry is reported
    # `overclaimed` with the request kept visible, and the derived level is the
    # floor a banned claim can only land at.
    if (identical(requested, "causal")) {
        return(list(
            claim_level = "hypothesis",
            requested_claim_level = "causal",
            ceiling_status = "banned",
            ceiling_reasons = "causal is not a claim level the AI may assert",
            status = "overclaimed"
        ))
    }

    # 2. `estimated` is a statement about how a value was produced, not a
    # strength statement. It is orthogonal to the ceiling and passes through
    # untouched, exactly as the derivation treats it.
    if (identical(requested, "estimated")) {
        return(list(
            claim_level = "estimated",
            requested_claim_level = "estimated",
            ceiling_status = "provenance",
            ceiling_reasons = character(),
            status = "allowed"
        ))
    }

    # 3. Nothing resolvable was cited: the claim asserts nothing without
    # evidence, so it derives to the floor and is reported as such.
    if (!length(refs)) {
        return(list(
            claim_level = "hypothesis",
            requested_claim_level = requested,
            ceiling_status = "no_refs",
            ceiling_reasons = "no evidence_refs supplied",
            status = "unsupported"
        ))
    }

    # A level outside the evidence ladder (e.g. `hypothesis`) asserts nothing
    # and ranks below every real level, so it is not a proposal the ceiling can
    # measure; passing NULL asks only what the evidence can carry.
    proposed <- sclet_ai_finding_allowed_level(requested)
    if (is.na(sclet_ai_claim_rank(proposed))) proposed <- NULL
    ceiling <- tryCatch(
        sclet_ai_claim_ceiling(object, evidence_ids = refs, proposed_claim_level = proposed),
        error = function(e) list(
            status = "unsupported",
            ceiling_claim_level = NULL,
            reasons = conditionMessage(e)
        )
    )

    # 4. The evidence cannot carry it: unknown, incomplete or
    # only-`user_decision` references. The floor is reported rather than a
    # guessed level, and the reason is the ceiling's own message.
    if (identical(ceiling$status, "unsupported")) {
        return(list(
            claim_level = "hypothesis",
            requested_claim_level = requested,
            ceiling_status = "unsupported",
            ceiling_reasons = as.character(ceiling$reasons %||% "no independent support"),
            status = "unsupported"
        ))
    }

    # 5. The request exceeds the ceiling. The corrected level comes from the
    # ceiling itself, so the downgrade is visible rather than silent.
    if (identical(ceiling$status, "downgraded")) {
        return(list(
            claim_level = ceiling$ceiling_claim_level,
            requested_claim_level = requested,
            ceiling_status = ceiling$status,
            ceiling_reasons = as.character(ceiling$reasons %||% character()),
            status = "downgraded"
        ))
    }

    # 6. The request fits. It is preserved exactly as asked: a pre-check
    # answers whether the evidence can carry the claim, and the request is
    # never raised to the ceiling on the way through.
    list(
        claim_level = if (is.null(proposed)) requested else proposed,
        requested_claim_level = requested,
        ceiling_status = ceiling$status,
        ceiling_reasons = as.character(ceiling$reasons %||% character()),
        status = "allowed"
    )
}

#' Annotate the findings of a read-only result with the evidence ceiling
#'
#' `RecordAIResult(audit_claims = TRUE)` derives and applies the claim level of
#' every finding at the write gate. The read-only entry points
#' (`AIInvestigate()`, `AIExplainAnalysis()`, `AIRecommendNextStep()`,
#' `AskAI()`, `AIStatus()`, `AIReviewQC()`) record nothing, so their findings
#' would otherwise never be checked against the evidence at all. This is the
#' shared post-processor that closes that gap: it runs the same audit over a
#' result's findings and attaches the ceiling verdict to each one.
#'
#' The result is returned unchanged except for the annotation. No field of the
#' model's own is dropped, reordered or rewritten, apart from `claim_level`,
#' which follows the same derived/requested convention as the write path. A
#' finding that is not a list, or that names no claim level, is treated as
#' `"hypothesis"` -- the only level that self-limits and asserts nothing -- and
#' is never an error: a malformed finding is left un-annotated rather than
#' allowed to break a read-only entry point.
#'
#' The function never records evidence and never modifies the object.
#'
#' @param object A `SingleCellExperiment` object.
#' @param result A list with a `findings` element, or anything else.
#' @return `result`, with each list-shaped finding carrying the derived
#'   `claim_level`, `requested_claim_level` (the original, preserved),
#'   `derived_from_ceiling`, `ceiling_status`, `ceiling_reasons`,
#'   `evidence_refs_attached` and `attachment_rule`. Results with empty,
#'   missing or non-list `findings` are returned untouched.
#' @noRd
sclet_ai_annotate_findings_ceiling <- function(object, result) {
    findings <- if (is.list(result)) result$findings else NULL
    if (!is.list(findings) || !length(findings)) {
        return(result)
    }
    # The audit derives every finding's level from the recorded evidence with
    # exactly the rules the write gate applies, so the annotation cannot drift
    # from what `RecordAIResult()` would record. It is read-only, records
    # nothing, and already guards its own per-finding derivation errors.
    audit <- tryCatch(sclet_ai_audit_result_claims(object, result), error = function(e) NULL)
    if (is.null(audit) || !length(audit$findings)) {
        return(result)
    }
    annotated <- findings
    for (i in seq_along(findings)) {
        entry <- audit$findings[[i]]
        finding <- findings[[i]]
        if (is.null(entry) || !is.list(finding)) next
        annotated[[i]] <- tryCatch({
            finding$claim_level <- entry$claim_level %||% "hypothesis"
            finding$requested_claim_level <- entry$requested_claim_level %||% "hypothesis"
            finding$derived_from_ceiling <- isTRUE(entry$derived_from_ceiling)
            finding$ceiling_status <- entry$ceiling_status %||% "no_finding"
            finding$ceiling_reasons <- as.character(entry$ceiling_reasons %||% character())
            finding$evidence_refs_attached <- isTRUE(entry$evidence_refs_attached)
            finding$attachment_rule <- as.character(entry$attachment_rule %||% "none")
            finding
        }, error = function(e) finding)
    }
    result$findings <- annotated
    result
}
# Drop evidence ids that do not resolve, and label what that leaves behind.
#
# A model explanation that cites a non-evidence id (an execution id, an AI
# result id) used to have the WHOLE interpretation refused: RecordAIResult saw
# an unresolvable reference and errored, and RunAIAnalysis kept the analysis but
# lost its report (Kang contrast run, 2026-10-18: 13 findings, then
# `interpretation_error` and n_findings 0). The citation was wrong; dropping the
# report is a worse answer than dropping the citation and saying the finding has
# no support.
#
# This strips only ids that do not resolve on the object. A finding left with no
# reference is downgraded to `hypothesis` (the same floor the claim ceiling
# applies when support disappears) and the dropped ids travel in metadata for
# audit. Valid references and the recorded claim level of supported findings are
# untouched.
sclet_ai_sanitize_finding_refs <- function(object, result) {
    findings <- result$findings %||% list()
    if (!length(findings)) return(result)
    valid_ids <- names(sclet_ai_evidence_get_all(object))
    dropped <- character()
    findings <- lapply(findings, function(finding) {
        refs <- as.character(finding$evidence_refs %||% character())
        if (!length(refs)) return(finding)
        keep <- refs %in% valid_ids
        if (any(!keep)) dropped <<- c(dropped, refs[!keep])
        finding$evidence_refs <- refs[keep]
        if (!any(keep)) {
            finding$claim_level <- "hypothesis"
            finding$refs_dropped <- TRUE
        }
        finding
    })
    result$findings <- findings
    metadata <- result$metadata %||% list()
    if (length(dropped)) {
        metadata$dropped_evidence_refs <- unique(dropped)
    }
    result$metadata <- metadata
    result
}
